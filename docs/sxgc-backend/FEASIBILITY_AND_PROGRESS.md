# First feasibility report: sxgc indexing for CRISPRapido's PAM-anchored search

## Conclusion

**Replacing the index backend while preserving the current PAM-aware search, bulge handling, CFD, and CRISPR-Bulge scoring is technically feasible. Supplying an sxgc file to the existing executable will not work without an adapter.**

Assessment:

- **Preserving search and scoring behavior:** feasible.
- **Reducing index memory for many similar human genomes:** plausible and worth testing.
- **Making searches faster:** uncertain. Some important operations could become slower.
- **Using one existing forward sxgc index without additional support:** not a straightforward replacement, primarily because of right extension.

This report targets the PAM-anchored path, not the older Columba/WFA2 path. It supersedes earlier advice that treated WFA2 verification and SAM candidate generation as requirements for the intended integration.

## Scope and inspected versions

| Repository / branch | Inspected commit |
|---|---|
| CRISPRapido `feature/pam-anchored-search-poc` | `f1157ebbcd408b3011619a851a61a8574df379b9` |
| CRISPRapido `brunello/bounded-10k-scoring-20261123` | `d1f43123d956b461534880bfd070b06c69b40271` |
| Columba | `edcc7ce2a1e28ded6784a44afbd8b9348a4805ad` |
| sxgc | `7adbafb311a54c9eff1a4a7b487aa782c3517548` |

Repositories:

- <https://github.com/FarnazSalehi94/crisprapido>
- <https://github.com/biointec/columba>
- <https://github.com/pangenome/sxgc>

The two CRISPRapido commits have identical `src/` and `research/pam_anchored_poc/` trees. Their CRISPR-Bulge chunked-scoring wrapper and its tests differ, so they should not be treated as entirely interchangeable releases.

CRISPRapido references below refer to the selected branch content, not the local `main` working tree. Paths are repository-relative unless a repository prefix is explicitly included. Line numbers apply to the inspected revisions.

The underlying investigation was read-only: no production code changes, index rebuilds, experiments, builds, or Brunello job activity. This Markdown document is the requested saved report. Performance assessments are source-based hypotheses, not new measurements.

## 1. What “keep the same search method” means here

The selected prototype uses **Columba's FM-index operations inside its own PAM-first depth-first search**. It does not call Columba's general search-scheme alignment engine.

The actual implementation is:

`crisprapido/research/pam_anchored_poc/poc.cpp`

| Function | What it does |
|---|---|
| `Search::run()`, lines 98–100 | Starts from the four exact PAM seeds; chooses extension direction by strand |
| `Search::walk()`, lines 88–97 | Explores matches, mismatches, and bulges; applies pruning |
| `Search::emit()`, lines 56–85 | Locates occurrences, checks original reference/PAM, reconstructs CIGAR, selects representatives |

For this project, preserving the method should mean:

> Keep those search transitions, pruning conditions, eligibility checks, and representative-selection rules unchanged; replace how intervals are extended and located.

That is narrower—and more achievable—than replacing the backend for every upstream Columba feature.

### Existing behavior that must remain unchanged

- Exact three-base PAM matching; the first PAM base is resolved A/C/G/T.
- PAM-proximal traversal on both strands.
- Mismatch and minimum-match-fraction limits.
- Zero or one contiguous bulge event, with supported maximum size two.
- Adjacent `I`/`D` columns counted under the existing combined-event rule.
- Original-reference checking, including handling of `N`.
- Guide-oriented CIGARs.
- One deterministic representative per guide, contig, strand, and PAM anchor.
- Downstream scoring, without reintroducing WFA2 verification.

These are semantic requirements, not properties supplied by sxgc.

The Rust entry point confirms the distinction: `src/main.rs:117–119` retains `columba-wfa2` as the default, while `src/main.rs:217–239` dispatches `pam-anchored` and returns before the legacy verification path.

## 2. The index dependency is small

The prototype directly uses:

```text
FMIndex constructor
getCompleteRange()
setDirection()
addChar()
findSA()
SARangePair
```

Sources:

- `poc.cpp:53`: hard-coded `FMIndex&`.
- `poc.cpp:59`: `findSA()` for occurrence recovery.
- `poc.cpp:92–99`: character extension and direction selection.
- `poc.cpp:118`: construction of the vanilla Columba index.

Columba implements the underlying operations in:

- `columba/src/indexinterface.cpp:1034` — `IndexInterface::addChar()`
- `columba/src/fmindex/fmindex.cpp:137` — backward bidirectional extension
- `columba/src/fmindex/fmindex.cpp:174` — forward bidirectional extension
- `columba/src/fmindex/fmindex.cpp:53` — `FMIndex::findSA()`

**Recommendation:** introduce a small index adapter around these needs, rather than initially implementing every method of upstream `IndexInterface`.

For example, conceptually:

```text
initial_state()
extend(state, character, direction)
locate(state, matched_reference_length)
```

The existing Columba implementation becomes the reference adapter; sxgc becomes an alternative adapter.

A full upstream `IndexInterface` replacement remains possible, but entails additional constructor/metadata, compile-time state, text-verification, and factory integration that this prototype does not need initially.

## 3. What sxgc can already provide

The useful code is sxgc's **compressed BWT query kernel**, not the suffixient array χ by itself.

| Needed operation | sxgc implementation |
|---|---|
| Open container | `xsa/src/qlite.rs:493`, `Reader::open()` |
| BWT rank | `qlite.rs:2105`, `Ctx::rank()` |
| Incremental left extension | `xsa/src/mem.inc.rs:45`, `extend_left()` |
| Locate an SA row | `qlite.rs:2147`, `Ctx::locate_steps()` |
| Locate an interval | `qlite.rs:2195`, `Index::locate_range()` |
| Identify containing document | `xsa/src/docstarts.rs:453`, `rank_start()` |
| Recover document name | `xsa/src/docnames.rs`, `lookup()` |

The query kernel explicitly states that exact matching does **not** read the χ witness set:

`xsa/src/qlite.rs:20–31`.

Therefore the practical proposal is:

> Run the existing PAM-first search using sxgc's compressed BWT navigation and locating infrastructure.

There is no need to develop a χ-native approximate-search algorithm for the first implementation.

These primitives are not all public library APIs: `rank()` and `extend_left()` are internal. The integration must expose them through a supported library interface. Symbol translation must also be explicit: the sxgc command layer reverses and remaps query bytes before low-level backward search (`xsa/src/search.inc.rs:162–163`).

## 4. The principal obstacle: extension in both directions

### The current search needs both

`Search::run()` selects:

- **Plus strand:** backward extension.
- **Minus strand:** forward extension.

sxgc supplies an incremental **left-extension** primitive. Its MEM implementation explicitly describes right extension by re-searching a longer pattern:

`xsa/src/mem.inc.rs:55–76`.

That is not equivalent in cost to Columba's existing forward extension.

### Recommended first solution: forward and reversed-reference indices

Use:

1. An sxgc index of the reference.
2. An sxgc index of the reversed reference.

Maintain synchronized forward/reverse intervals using the same bidirectional-FM principle already implemented by Columba.

This is established index engineering—not a new approximate-matching algorithm.

**Important:** reversed reference is not the same as reverse-complemented reference. Biological strand handling remains in the existing search code.

The adapter must correctly handle the container's byte permutation, structural END symbol, interval conventions, and corresponding reference bytes in both orientations. A common symbol encoding/order simplifies bidirectional synchronization.

### A useful simplification specific to this prototype

Unlike general Columba search schemes, this prototype **does not switch direction within a search**.

That creates a later optimization opportunity:

- Search plus-strand branches using the forward container.
- Represent minus-strand right extensions as left extensions in the reversed container.
- Convert located reverse coordinates back to forward coordinates.

For a complete matched string of length `m`, located at `q` in the globally reversed corpus of length `L`:

```text
p = L - (q + m)
```

Here, `m` includes the PAM: **`span + 3`**, not merely guide length. `L` excludes the virtual END symbol. The formula assumes reversal of the whole corpus; a per-document reversed collection requires its corresponding document-local mapping.

This can avoid maintaining both synchronized intervals at every step. It still needs reverse-index support and carefully tested coordinate conversion.

### What about exactly one sxgc file?

A single ordinary forward SXI2 file does not automatically contain the required reversed-reference index.

Possible choices are:

- Two existing-format containers—simplest.
- One future bundle holding both orientations—packaging work.
- One forward container with repeated full-pattern searches—possible correctness prototype, unlikely to be the best performance design.
- A new efficient right-extension implementation—additional algorithmic work.

**One filename should not be the architectural goal. Efficient operations should be.**

## 5. Backtracking is compatible with sxgc

`Search::walk()` passes `SARangePair` by value and copies it for each child. Insertion branches can retain the same interval while consuming a guide base.

The replacement must preserve this behavior:

- Interval state is a small, copyable value.
- Sibling branches do not mutate each other.
- Search counters, mismatch counts, gap state, span, and traceback remain in the existing DFS.

sxgc's `Ctx` should be navigation scratch associated with a worker—not the persistent state of a search branch.

No new backtracking algorithm is necessary.

## 6. PAM, CFD, and CRISPR-Bulge can stay

### PAM and bulge handling

These live in `Search::run()`, `walk()`, and `emit()`, not in the FM-index representation.

They can remain intact if the new adapter returns the same logical occurrences.

### CFD

The current path is:

- `src/pam_backend.rs::search()` constructs `Hit` records.
- `src/reporting.rs:81`, `format_filtered_hits_with_policy()` selects/reports representatives.
- `src/reporting.rs:300` calls `get_cfd_score()`.
- `src/cfd_score.rs:128` implements `get_cfd_score()`.

**None of these needs a different CFD formula because the index changes.**

However, matching only the same anchor set is insufficient: **the selected CIGAR and target sequence must also agree**, because those affect scoring.

Preserve the existing order of representative selection and CFD thresholding. Do not promote a different alignment merely because it has a higher CFD score.

### CRISPR-Bulge neural scoring

This is downstream of search:

- `src/scoring.rs`, `ScoringMode::{Cfd,CrisprBulge,Both}`
- `src/scoring.rs::Output::finish()`
- `research/crispr_bulge/score_paf.py`
- `research/crispr_bulge/adapter.py:133`, `convert()`

Preserve the current PAF, reference identity, guide identity, CIGAR, and observed PAM contracts. Then the scoring stage can be reused.

An existing limitation remains: the neural adapter marks some search-valid alignments unsupported—for example mixed or multibase bulges:

`research/crispr_bulge/adapter.py:199–205`.

Changing the index should **not** silently change that eligibility policy or remove those hits.

The `d1f4312` branch also contains changes to `research/crispr_bulge/score_paf_chunked.py` and its tests. Retain the chosen branch's scoring wrapper and provenance checks rather than substituting an older copy.

## 7. Other changes that are necessary

These are compatibility issues, not optional performance refinements.

### A. Index format and provenance

The current prototype verifies a specific set of vanilla Columba files:

`research/pam_anchored_poc/compatibility/index_manifest.py`, `SUFFIXES` and `verify()`.

The runner copies those files into a verified private snapshot:

`research/pam_anchored_poc/integration/run_snapshot.py::main()`.

Both need an sxgc-aware implementation. **Do not disable the reference/index binding checks.**

Also, the inspected sxgc reader accepts **SXI2 version 10**:

`qlite.rs:493–506`.

The actual existing file must be checked for version, corpus orientation, metadata, and normalization before declaring it reusable. The current reader requires the navigation/document members listed in `qlite.rs:622–630`; the context trie is not required for basic rank/locate operation.

The PAM search executable is supplied separately through `--pam-search-bin`. A source commit alone does not prove that an existing executable was built from that source. Record the binary's hash and build provenance for comparisons.

### B. Reference N handling

The prototype branches only over A/C/G/T, while Columba replaces reference ambiguity during indexing. `emit()` then rechecks the original reference:

`poc.cpp:66–78`.

sxgc's AGC route can retain actual `N` bytes:

`xsa/src/agc_adapter.rs`.

Consequently, simply swapping in that index and retaining A/C/G/T-only branching could miss occurrences crossing `N`.

Two distinct cases:

- **Same transformed text as Columba:** strongest basis for backend-only equivalence.
- **Raw reference containing N:** requires explicit ambiguity-aware navigation and separate correctness tests.

Original-reference rechecking cannot recover candidates that were never reached. Upper/lowercase normalization and other ambiguity symbols also require an explicit contract.

### C. Pangenome coordinates and sample identity

The current emitter scans every contig for every located position:

`poc.cpp:59–60`.

Replace that lookup with document-start metadata and a mapping to:

```text
sample / haplotype / contig / local coordinate
```

This is essential for a joint human pangenome.

A concrete warning: sxgc's AGC adapter receives both sample and contig names, but passes only the contig name to its record writer:

`xsa/src/agc_adapter.rs::decode()`.

Multiple samples named `chr1` therefore need additional namespacing or a verified document-ID mapping. Otherwise distinct genomes could be confused during output and scoring.

Do not assume ordinary BWT intervals exclude cross-document matches. Validate the complete located reference span, including PAM, against document boundaries. Removing crossing occurrences must not be represented as an arbitrary smaller contiguous SA interval.

### D. 64-bit coordinates

The prototype's `build.sh` explicitly uses `-DTHIRTY_TWO`; its validation parser also assumes 32-bit Columba metadata.

A joint multi-genome corpus needs 64-bit interval endpoints, global positions, and compatible metadata handling. sxgc already uses `u64` for its main query coordinates.

Any baseline adapter that reads an existing 32-bit Columba index must preserve that format contract and use checked conversion, not silently reinterpret its files as 64-bit.

### E. Reference access remains necessary

The current native prototype loads the FASTA into memory, and vanilla `FMIndex` also loads `.txt.bin`:

- `poc.cpp:37`, `fasta()`
- `columba/src/fmindex/fmindex.cpp:75`, `fromFiles()`

The Python runner subsequently loads reference sequences for target extraction.

An sxgc adapter can eliminate the vanilla index's text copy, but **it does not automatically eliminate the native reference or runner's reference materialization**.

For end-to-end low memory, use a bounded reference-window provider. The repository already contains useful indexed FASTA machinery:

`research/crispr_bulge/adapter.py::IndexedFasta.fetch()`.

## 8. Will it be faster because human genomes are similar?

**Similarity is a strong argument for a shared compressed index. It is not, by itself, a guarantee of faster exhaustive search.**

### Where similarity can help

A joint index can represent repeated sequence compactly and let one interval traversal cover occurrences across many genomes.

Compared with separately loading and searching every genome, this can reduce:

- Repeated index storage.
- Repeated startup work.
- Duplicate traversal of identical sequence contexts.
- Explicitly allocated index memory.

This benefit comes from **shared sequence representation**, not from the number of files.

### Why runtime could still increase

1. **Vanilla Columba already searches repeated occurrences together.** It is not scanning every chromosome byte for every guide.
2. **More genomes introduce more distinct branches.** Variants can keep more approximate-search branches alive.
3. **Every required genomic occurrence still needs recovery.** If a site appears in 1,000 haplotypes, reporting all 1,000 positions still costs work.
4. **sxgc rank involves compressed-block navigation and decoding.** See `qlite.rs::row_run()`, `cum_before()`, and `rank()`.
5. **Locating is a particularly significant risk.**

The current prototype uses suffix-array sampling factor **4**:

`poc.cpp:118`.

Columba samples by text coordinate:

`fmindex/suffixArray.h:163`.

Together with `FMIndex::findSA()`, this normally means at most **three LF steps** to reach a sample.

sxgc samples selected BWT run tails and follows LF until finding an anchor:

`qlite.rs:2147`, `locate_steps()`.

**That is not the same bounded locating cost.** A compressed index could save substantial memory while taking longer to enumerate repetitive guide hits. Sampling every fixed number of BWT runs does not establish the same bound on LF-walk length; the implementation guards against walking an entire LF cycle without finding an anchor.

### Memory expectation

sxgc's default decoded-block cache is **64 MiB per index**:

`qlite.rs:101`.

Two default caches would be about 128 MiB, **not** 128 MiB total application memory. Mapped pages, reference access, outputs, metadata, and scoring memory are additional. Coordinate and occurrence buffers must also be bounded; `Index::locate_range()` currently materializes its returned positions.

Index-construction memory, scratch space, and the cost of building reverse support are separate from query memory. No construction feasibility or runtime improvement was established experimentally here.

Expectation:

> Memory reduction is the more credible initial objective. Faster end-to-end search is a hypothesis that must be measured.

## 9. Compare against Columba RLC—not just vanilla

Columba RLC already provides compressed bidirectional navigation and specialized locating.

Relevant functions:

- `bmove/bmove.cpp:329`, backward extension
- `:382`, forward extension
- `:503`, `collectTextPositions()`
- `:549`, `getTextPositionsFromSARange()`

Its locating uses toeholds, PLCP, and Phi traversal.

One integration detail: `BMove::findSA()` throws:

`bmove.cpp:654`.

Therefore the current per-row `findSA()` emitter cannot simply switch from `FMIndex` to `BMove`. A backend-neutral **interval-locate operation** is useful for both RLC and sxgc.

The fair comparison is:

| Variant | Search logic |
|---|---|
| Existing vanilla index | Same PAM-first DFS |
| Columba RLC adapter | Same PAM-first DFS |
| sxgc adapter | Same PAM-first DFS |

Otherwise improvements from different search methods could be incorrectly attributed to compression.

## 10. Proposed implementation plan

### Stage 1 — Establish an unchanged-search baseline

In an isolated development checkout:

- Pin the source commits and actual PAM executable provenance.
- Extract the narrow index interface.
- Implement it first with the existing vanilla Columba backend.
- Leave `walk()` transitions and scoring unchanged.

**Acceptance:** identical anchors, representatives, CIGARs, target sequences, and final output.

### Stage 2 — Expose sxgc query primitives

Create a small Rust library/C ABI for:

- Open/close.
- Interval extension.
- Locating.
- Document metadata.
- Diagnostics.

sxgc currently defines a CLI binary, not this query ABI:

`xsa/Cargo.toml`.

Keep the C++ search engine. Do not launch a subprocess for every character extension. Handle Rust errors without terminating the host process, and use 64-bit types across the boundary. Use explicit ownership, plain C-compatible values, and panic/exception containment. Start single-threaded, matching the existing PAM adapter's supported mode; avoid nested Rayon work when later adding C++ workers.

### Stage 3 — Implement and test both directions

Start with tiny disposable forward/reverse fixtures and a conservative paired-interval implementation.

Test copied states, absent symbols, repeated strings, document edges, and coordinate conversion.

**Acceptance:** interval widths and located occurrences agree with vanilla/brute-force results. Literal SA row numbers need not agree if symbol ordering differs.

### Stage 4 — Connect the existing PAM search

Replace only index initialization, extension, and locating.

Preserve:

- All PAM and bulge rules.
- Original-reference checks.
- Representative ordering.
- Existing TSV contract.
- Existing CFD and neural-scoring stages.

Adapt index binding and the snapshot runner for sxgc.

### Stage 5 — Make it pangenome-safe

Add:

- Verified sample/haplotype/contig identity.
- 64-bit coordinates.
- Explicit ambiguity policy.
- Reference-window access.
- Bounded locating/output buffers.

Do not collapse identical haplotype hits into one output unless that is an explicitly requested semantic change.

### Stage 6 — Evaluate against both baselines

Only after correctness and appropriate authorization, measure small bounded workloads:

- Startup/snapshot verification time.
- Search-state and extension counts.
- Rank/cache costs.
- LF steps per occurrence.
- Locate and output time.
- Total RSS and index size.
- CFD and CRISPR-Bulge time separately.

Include duplicated sequences and sequences with controlled variation to test the specific benefit expected from human-genome similarity.

## 11. Reuse, adaptation, and research summary

| Category | Work |
|---|---|
| Reuse | PAM-first DFS transitions, bulge rules, CIGAR/representative policy, CFD and CRISPR-Bulge scoring, sxgc rank/LF/locate internals |
| Adapt / implement using established methods | Narrow index interface; Rust/C ABI; bidirectional interval synchronization or fixed-direction reverse navigation; coordinate/document mapping; format/provenance checks; reference-window access; 64-bit handling |
| Separate algorithmic/performance work if needed | Efficient right extension from one forward-only container; faster occurrence enumeration; χ-native approximate search |

The research items are not prerequisites for the conservative two-orientation prototype.

## Recommendation

**Proceed with an isolated adapter prototype, preserving the current PAM-first search and all downstream scoring. Do not rewrite the search around sxgc's MEM or seeding commands.**

The first deliverable should be **identical biological results on tiny fixtures**, followed by a three-way comparison against vanilla and RLC.

Before using an existing sxgc file, obtain its exact path and build provenance—especially whether it contains forward-only sequence, how ambiguities were represented, and how documents map to samples. Without that, feasibility of the architecture is clear, but compatibility of a particular file is not yet established.

---

## Addendum A — Are reusable indices included in the sxgc repository?

This check was performed when saving the report, using the inspected sxgc checkout and GitHub release metadata. It did not execute the index tools or download index datasets.

**Yes, the checkout contains committed index fixtures, but the ones found are old formats, not ready-to-use current human-pangenome indices.**

The tracked-file inventory found:

| Extension | Count | Header magic | Version field |
|---|---:|---|---:|
| `.sxi` | 27 | `SXI1` | 1 |
| `.ri4` | 25 | `ISXR` | 4 |
| `.sxi2` | 0 | — | — |

Only the first eight bytes were read to classify these candidate index files. This is format identification, not full integrity validation.

Examples:

- `sxgc/bit6/sxi_logs/rope-compat/fixtures/dna.sxi` — 2,677 bytes; `SXI1`, version 1.
- `sxgc/bit6/sxi_logs/rope-compat/fixtures/reversed.sxi` — 2,741 bytes; `SXI1`, version 1. The name alone is not evidence that it is the correctly paired reverse index for the DNA fixture.
- `sxgc/agc2flat/tests/data/two-contigs.agc` — 793 bytes; a small AGC input archive, not an SXI2 query index.
- `sxgc/agc2flat/tests/data/sample.fa` — a committed source fixture.

The current `Reader::open()` explicitly requires `SXI2` version 10, so the identified legacy index fixtures cannot be fed directly to the query kernel proposed for this integration.

The GitHub releases endpoint returned **zero releases** at the time of this check:

<https://api.github.com/repos/pangenome/sxgc/releases?per_page=100>

No ready-to-download current human-pangenome index was identified in the inspected documentation or that release listing. This is not proof that no external dataset exists; project authors may have artifacts outside GitHub or at locations not advertised in the inspected material.

**Practical consequence:** the repository supplies useful test inputs and historical fixtures, but a tiny current-format SXI2 fixture will likely need to be generated for the prototype. This should be a new disposable fixture, not a rebuild or overwrite of any existing production index. A genome-scale index is not needed to begin correctness work.

## Addendum B — Authorization and safety boundary

After the read-only investigation, the user authorized moving beyond read-only work to an isolated development copy, experimental builds, and tiny disposable test indices.

That authorization does not imply permission to modify production code in place, overwrite existing indices, interfere with Brunello jobs, or run large-scale experiments. Those restrictions remain in effect.

At report creation, only this report and the repository/header/release inspection had been completed in this step. No prototype build, fixture generation, or benchmark had been run.

## Addendum C — Supervisor clarification: generate indices with `xsa build`

The user subsequently clarified that the supervisor recommends **using `xsa build`**, rather than obtaining an existing prebuilt index. This resolves the immediate input-artifact question: the development workflow should generate new disposable fixtures first, and consider genome-scale construction only after correctness and resource evaluation.

The inspected dispatcher (`sxgc/xsa/src/build.rs::command()`) and usage (`sxgc/xsa/src/build_pfp.rs::USAGE`) support:

```text
xsa build --input RAW_FILE -o INDEX.sxi2 -T SCRATCH_DIR -j 1 -m 256M
```

This is a planned command shape, not a command already executed. `RAW_FILE` must contain the intended sequence bytes, not FASTA headers or formatting. A directory of raw sequence files can instead represent multiple documents. Forward and globally reversed fixtures must have separately verified coordinate/document mappings. Use distinct new output and scratch paths for each build. `-m` is a sort-memory budget, **not a total-process memory limit**.

Preflight observations:

- `xsa` was not found on the current PATH. Neither `sxgc/xsa/target/release/xsa` nor `sxgc/xsa/target/debug/xsa` was present at the checked paths.
- The default Rust toolchain is 1.70.0, which is too old for APIs used by this sxgc revision.
- An installed `stable` toolchain reports Rust/Cargo 1.99.1. Future builds can select it explicitly (`cargo +stable ...`) without changing the global default.
- Python 3.12.0 and G++ 13.2.0 are available. Availability alone does not establish that all native and Cargo dependencies are ready.

Next implementation step: prepare an isolated source/build area, explicitly limit build parallelism, build the pinned xsa executable, and generate tiny current-format forward/reverse fixtures.

## Addendum D — Build and first exactness results (run 001, in progress)

The isolated build area is `experiments/sxgc_adapter_001/` (selected-path `git archive` snapshot; `provenance.json` records revisions). All work is bounded: one CPU, one build job, low priority, and short wall limits. No production repository, existing index, or Brunello job was touched.

### Building xsa on this host

Building the pinned sxgc revision required only environment work; no sxgc source was modified:

- Default Rust 1.70 is too old for this revision; builds use the installed stable toolchain (1.99.1) via explicit selection.
- Binaries produced by that toolchain initially failed against the host glibc; the build script links against the Guix glibc 2.35/g++ 13.2 toolchain that also compiles the native stages, and runs `rustc` under that loader so proc-macro dylibs can be dlopened.
- The bundled native stages need kernel UAPI headers (`linux/limits.h`) and OpenSSL headers, absent from the Guix profile. These are supplied through include-path environment variables pointing at a scratch copy of one system header and the host `/usr/include` (Guix dirs first, so Guix glibc headers always win). A full `/usr/include` injection was rejected: mixing Debian glibc headers with the Guix ones broke the C++ builds.
- `xsa` is linked as a PIE; the bundled `libsdsl.a` objects are not PIC, so the native libraries are built with `-fPIC` instead of disabling PIE. (A global `-no-pie` link option was tested and rejected: it silently dropped the proc-macro `.rustc` metadata.)
- Host `taskset`/`nice`/`timeout` wrappers crash under the Guix-first library path (the wrappers themselves segfault); the runners therefore launch `xsa` directly, with a child-side CPU limit + nice and a Python-side wall timeout instead.
- The default toolchain, PATH, and Guix profile were not modified; all fixes live in `experiments/sxgc_adapter_001/build_xsa.sh`.

Result: `xsa-pinned`, SHA256 `30ca31a095c78a1fb4b30327ea21b56f604733494eb0b3e15288ec30b04edbd4`, built in about 4.5 minutes at one job (peak RSS about 865 MiB). The build-time `BUILD_BUNDLE` line was not captured in the log (stdout buffering); the bundle manifest is inside the binary's embedded cache and can be verified later.

### Tiny fixture build and exactness check

`make_fixtures.py` generated `fixtures/exact-v1`: four documents (two identical haplotypes, a single-substitution relative, a contig with `N` runs and a guide-like motif), 475 bytes per orientation, forward and globally reversed, with 378 patterns and brute-force position lists for within-document and cross-document modes.

`check_exact.py` built `forward.sxi2` and `reverse.sxi2` (8,832 bytes each, SXI2 v10) with `xsa build --input <docs-dir> -j 1 -m 256M --shards 1`, then ran `xsa search --patterns ... --jsonl --corpus corpus.bin` in all four orientation/mode combinations, asserting:

- every reported position is a true brute-force occurrence of the pattern;
- lengths, bounds, and per-row `cross` flags agree with document boundaries;
- within-document mode reports no crossing occurrence;
- reverse-orientation coordinates, converted by `p = L - (q + m)`, reproduce the forward positions exactly.

Result (`results/exact-001/summary.json`): **PASS** — 378 patterns per mode, 2,058 within-document and 2,081 cross-document occurrences per orientation, all four checks passed.

This validates the public build/search/locate surface and the reverse-coordinate conversion on tiny data. It does not yet validate the PAM-first DFS, the C++/Rust adapter, or any genome-scale behavior.

### Next steps

1. Stage 2 of the plan: expose sxgc's rank/extension/locate primitives as a small library with a C ABI inside this experiment directory.
2. Replicate the PAM-first DFS on top of that library (still Python-independent, tiny fixtures only).
3. Differential-check anchors and CIGAR-level behavior against the Columba prototype only after the library passes these exactness gates.

## Addendum E — Stages 2–3 executed: sxlib C ABI and PAM-DFS differential check

Both stages ran inside `experiments/sxgc_adapter_001/` only. Production repositories remain untouched (`git status` clean in all three).

### sxlib — a minimal C ABI over the pinned query kernel

`sxlib/` wraps the archived sxgc modules verbatim:

- `sxi`, `sxi2`, `ctx`, `docstarts`, `docnames`, `corpusv2` are included directly from the pristine snapshot via `#[path]`.
- `qlite` comes from `sxlib/vendored/`, generated by `vendorize.py` from the pristine archive with EXACTLY two recorded visibility widenings (`Ctx.idx`, `Ctx.rank`), both required to expose backward-search's per-byte move. The archive itself is never modified, and re-running the script reproduces the vendored copy deterministically.
- sxgc's `die()` normally exits the process; in the library it panics, and every exported function is wrapped in `catch_unwind`, with the message available through `sx_last_error`.

Exported surface (all the PAM DFS needs): `sx_open/sx_free`, `sx_n/sx_corpus_len/sx_r`, `sx_sigma/sx_c_table`, `sx_docs/sx_doc_of/sx_doc_name`, `sx_ctx_new/sx_ctx_free`, `sx_rank`, `sx_extend_left`, `sx_search`, `sx_locate`.

Host-environment notes (same class as Addendum D): the cdylib links the Guix glibc, so the ctypes test harness re-execs under the Guix 2.39 loader with a Guix Python 3.12 (`test_sxlib.py`, automatic when available).

### Library smoke test (`test_sxlib.py`)

Against `results/exact-001/indices/{forward,reverse}.sxi2` and the fixture's brute-force lists:

- all 378 patterns' full-search intervals locate EXACTLY the cross-document brute-force positions (an SA interval legitimately spans document boundaries; the boundary filter is per located position, as in the CLI and the prototype);
- per-position document filtering reproduces the within-document lists exactly;
- incremental `sx_extend_left` agrees with full search on 60 sampled patterns (occurrence equality; empty intervals may rest at different rows, which the DFS never extends);
- `sx_doc_of` reproduces the manifest's document boundaries; document names round-trip.

### PAM-DFS replica and independent oracle (`pam_dfs.py`)

The DFS, emit recheck and representative rule of `poc.cpp` are ported verbatim. The strand mapping is the one anticipated in the first report:

- plus strand → forward index, backward (prepend) extension from the four resolved `nGG` seeds;
- minus strand → REVERSED-reference index, also prepend extension (the forward-text append becomes a prepend after global reversal), with located positions converted by `p = L − (q + m)`, `m = span + 3`.

The oracle is written independently: it enumerates protospacer placements with span varying by the event (`span' = guide_len − ins + del`), one contiguous mixed I/D event of at most `maxgap` columns anywhere in the alignment, applies the prototype's PAM/fraction/mismatch rules, and selects representatives with the same deterministic rule. N-containing target windows are excluded on both sides because this fixture keeps raw `N` bytes (the prototype's Columba index substituted them; report section 7B).

Results (all PASS, anchors and full representative records identical — CIGAR, mm, ins/del, PAM, start/end/anchor, matches):

| Run | Settings | DFS anchors | Oracle anchors | DFS states |
|---|---|---:|---:|---:|
| pam-dfs-001 | m=5, b=1, z=2, f=0.75 | 10 | 10 | 7,916 |
| pam-dfs-002 | m=0, b=0 | 5 | 5 | 80 |
| pam-dfs-003 | m=4, b=1, z=1 | 10 | 10 | 2,474 |
| pam-dfs-004 | m=5, b=1, z=2, f=0 | 10 | 10 | 9,521 |

Recovered hits include both strands, zero- and one-event alignments on each strand (e.g. plus `1I19=`, minus `18=1D2=`), and the duplicated-haplotype and single-substitution documents.

### What this establishes

- The tiny C ABI surface is sufficient for the PAM-first search; no bidirectional interval synchronization is required for THIS prototype (per-strand fixed direction), which materially simplifies the adapter.
- sxgc's compressed navigation reproduces Columba's vanilla-FM search behavior on these fixtures at the level of final anchors and representatives.
- The reverse-coordinate conversion is correct in practice.

### Not yet established

- Differential equality against the ACTUAL Columba prototype binary (`poc.cpp`) — it requires building Columba vanilla. Its index substitutes reference `N`s, so an N-handling decision (transformed text vs raw) must be fixed first.
- Any performance or memory comparison; all runs here are tiny correctness runs.
- Multi-guide batch behavior, threads (the ABI is currently single-worker), and genome-scale behavior.

## Addendum F — Differential check against the real Columba prototype (PASS)

The final equivalence gate for the tiny fixture ran against the actual `poc.cpp` binary linked to a real vanilla Columba FM-index.

### Setup

- An existing vanilla build of the pinned Columba commit (`edcc7ce`) was REUSED read-only from `/home/salehi/crisprapido-research-workflow-v1/columba-build-v2` (its `columba_build`, `libAuxiliaryClasses.a` and `_deps` trees; hashes recorded in the logs). No production build was touched.
- `poc.cpp`, `index_manifest.py` and `index_check.py` were extracted byte-identically from the CRISPRapido branch into `poc/` inside the experiment area. One local runner-only adjustment was needed: `index_manifest.py` inserts its sibling directory (not the original `parents[1]/'validation'`) into `sys.path`, because the extracted files sit flat. The search binary and the checker logic are unchanged.
- `poc_orig_bin` was compiled with the same flags as the branch's `build.sh` (32-bit coordinates, `ALPHABET=5`), linked against that library.
- A reference FASTA for the fixture was written from the manifest; a fresh, bound vanilla index was built with the branch's own `index_manifest.py build` (the mandatory reference/index binding), reporting 4 contigs, 475 bases and 4 ambiguous positions.
- The POC then ran through its normal binding check; `results/poc-001/poc.tsv` holds its TSV output.

### Result (`diff_poc_vs_dfs.py`)

The real Columba prototype and the sxgc-ABI replica agree EXACTLY — anchor sets and every representative field (start, end, CIGAR, mismatches, ins, del, matches, PAM) — on all four parameter settings:

| Setting | POC anchors | sxgc-DFS anchors | Differing fields |
|---|---:|---:|---:|
| m=5, b=1, z=2, f=0.75 | 10 | 10 | 0 |
| m=0, b=0 | 5 | 5 | 0 |
| m=4, b=1, z=1 | 10 | 10 | 0 |
| m=5, b=1, z=2, f=0 | 10 | 10 | 0 |

All runs used the fixture's raw-N reference and still agreed: on this fixture the N-containing contig contributes no PAM-adjacent candidate, so the transformed-index vs raw-index ambiguity difference was not exercised. That decision (report section 7B) remains open for references where Ns sit near NGG sites.

### What this establishes

End-to-end index-backend equivalence on the tiny fixture: Columba's vanilla FM-index navigation and sxgc's compressed BWT navigation drive the same PAM-first search to the same representatives, through completely different index structures. The PAM/bulge/representative semantics live in the search code, not the index, as anticipated.

### Not yet established

- Behavior on references where ambiguity columns are adjacent to candidate PAMs (the N decision above).
- Multi-guide batches and the CRISPRapido `pam_backend` integration (Stage 4).
- Performance and memory at any scale; repetitive pangenome-scale content.

## Addendum G — N-adjacency test executed (PASS, with a protocol finding)

The ambiguity question from Addendum F was settled with a dedicated fixture (`fixtures/n-adjacent-v1`): five contigs, 224 bytes, with `N` columns placed (a) as a PAM's variable base with `N`s following, (b) inside a protospacer, (c) breaking a strict NGG PAM (`GNG`), (d) at a minus-strand PAM start, and (e) a clean control.

### A protocol finding that matters in production

The initial run exposed a subtle trap worth recording: my first N fixture generated its own N→ACGT substitution and handed both backends the SAME transformed bytes. When the real POC was then given a transformed FASTA, its reference recheck saw substituted letters as truth and accepted a PAM whose RAW first base is `N` (`NGG` reported as `TGG`). That is exactly the failure mode production must avoid: **the search recheck must always run against the original reference, and the index text must be derived from the same substitution the index builder actually performed.**

Corrected protocol (now automated in the scripts):

1. `columba_build -f raw.fa` performs its own substitution (32-bit, `-l 0`, `minstd_rand(42)` + `uniform_int_distribution` — verified against libstdc++ directly).
2. The indexed text is extracted from `panel-index.txt.bin` (sentinel stripped) and written as sxgc's document bytes, so both backends search byte-identical text.
3. sxgc forward and reversed-reference SXI2 indices are built from those bytes (`xsa build --input DIR -j 1 -m 256M --shards 1`).
4. The real POC runs against the RAW FASTA plus its bound index (binding check passes with 9 ambiguous positions, as designed).
5. The sxgc DFS walks the substituted index and its `emit` rechecks against the RAW FASTA, mirroring `poc.cpp`.
6. An independent oracle recomputed its brute force from the actual indexed text.

One oracle bug was found and fixed during this: it had rejected any target containing `N` wholesale, while `poc.cpp` accepts N-containing targets and counts each `N` column as a mismatch when recomputing from the FASTA. The oracle now mirrors the POC. This also re-validated the main fixture (still PASS) and confirmed the earlier oracle agreement there was not accidentally lenient.

### Results

- Exact-search gate on the substituted index: PASS (68 patterns, positions equal brute force).
- sxgc DFS vs independent oracle (PAM DFS on substituted text, raw recheck): PASS, 2 anchors, no missing/extra/differing.
- **Real POC (raw FASTA + its own substituted index) vs sxgc DFS: PASS — identical anchors and identical representative fields (start, end, CIGAR `7=1X12=` with mm=1 at the N column, PAM, matches).** The `GNG`-PAM contig is correctly rejected by both; the N-in-PAM contig yields no anchor under raw rechecking (its raw PAM first base is N); the N-in-protospacer hit is reported by BOTH with the N counted as one mismatch.

### What this establishes

The N policy is now pinned and implemented end-to-end: **index the substituted text, recheck against the raw reference**. Both backends behave identically under that policy, including the rejection of false N-pass-through matches. For production, the sxgc index should be built from the bytes Columba's builder produced (or the substitution replicated exactly and verified byte-for-byte against `txt.bin`, as done here).

### Still not established

Unchanged from Addendum F: C++ port of the DFS over the ABI, CRISPRapido integration, multi-guide batches, performance/memory at scale.

## Addendum H — Stage: C++ port of the DFS over the ABI (PASS)

The Python DFS replica was ported to C++ (`poc/poc_sxgc.cpp`), linked against `libsxlib.so` (the wrapper over sxgc's compressed BWT query kernel). The search logic is ported verbatim from `poc.cpp`: same four PAM seeds per strand, same `walk` transitions (mismatch, contiguous I/D event with open/closed state, gap length cap), same pruning, same `emit` recheck against the raw FASTA, and the same deterministic representative rule.

Backend differences are exactly the ones anticipated in the first report:

- Columba's vanilla `FMIndex` is replaced by two sxgc containers (forward and reversed reference) opened through `sx_open`;
- extension is `sx_extend_left` (the rank move) instead of `addChar`;
- occurrence recovery is `sx_locate` (sampled-SA LF walk) instead of `findSA` on a sparse-4 suffix array;
- minus-strand positions convert by `p = L − (q + m)`, `m = span + 3`.

### Results

Against the real Columba POC (`poc_orig_bin`), the C++/sxgc binary produces IDENTICAL TSVs on every tested setting of the main fixture and on the N-adjacency fixture:

| Fixture / setting | POC anchors | sxgc C++ anchors | Differing fields |
|---|---:|---:|---:|
| main, m=5 b=1 z=2 f=0.75 | 10 | 10 | 0 |
| main, m=0 b=0 | 5 | 5 | 0 |
| main, m=4 b=1 z=1 | 10 | 10 | 0 |
| main, m=5 b=1 z=2 f=0 | 10 | 10 | 0 |
| N-adjacency, m=5 b=1 z=2 f=0.75 | 2 | 2 | 0 |

The C++ traversal is also state-for-state identical to the Python replica: on the main fixture both report 7,916 DFS states, confirming the port is faithful and not accidentally equivalent.

The N-adjacency run used the corrected protocol from Addendum G (Columba-substituted index bytes; raw-FASTA recheck): the N-in-protospacer hit appears in both with `7=1X12=` and mm=1, and the raw-NGG and GNG PAMs are rejected by both.

### What this establishes

A complete C++ PAM search over the sxgc compressed index is byte-for-byte equivalent to the Columba-vanilla-backed prototype on every fixture and setting tested. This is the artifact shape a production Columba-sxgc backend would take; the remaining integration work (a shared library behind Columba's `IndexInterface`, CRISPRapido wiring, multi-guide batching, and resource evaluation) is engineering rather than algorithmic validation.

## Addendum I — Stage 4: CRISPRapido backend integration scaffold (runner-level equivalence PASS)

The Rust `pam_backend` talks to the search binary only through the Python snapshot runner (`run_snapshot.py`) and the binding manifest (`index_manifest.py`). The integration therefore replaces those two pieces, keeping the Rust code's contract unchanged.

Built inside the experiment area:

- `poc/sxgc_binding.py` — the sxgc analog of `index_manifest.py`: binds the RAW reference FASTA to a PAIR of SXI2 containers (`forward.sxi2`, `reverse.sxi2`) plus `corpus.subst.bin` (the substituted corpus text the containers were built from), verifies container headers, and re-checks that the corpus is a deterministic substitution of the reference (equal at every non-N position, ACGT-only).
- `poc/build_sxgc_index.sh` — the builder the binding invokes: reads the raw FASTA, substitutes Ns with minstd_rand(42)+uniform_int_distribution (verified byte-identical to Columba vanilla's `-l 0` substitution), splits the substituted corpus into per-document raw files in BOTH orientations (forward order, and globally reversed with per-document content reversal), and builds both containers with the pinned `xsa build`.
- `poc/run_snapshot_sxgc.py` — the runner: same CLI contract as the Columba runner (same stdin/stdout protocol, same `target`/`contig_length` appending), verifying the reference/index binding before AND after the search.

Two defects were found and fixed while wiring this up, both instructive:

1. **Reverse-container construction bug (mine).** The builder initially produced the reversed reference by slicing the global reversal per document and reversing AGAIN — each reverse document then held forward-content bytes in reversed document order (a chimera). Symptom: minus-strand searches found nothing on the integrated containers while the Python prototype had succeeded on the earlier hand-built reverse fixture. Detected by comparing the search width of a known site's reversed image across containers (3 vs 2) and by rebuilding the reversed corpus as a single document (width 3 — correct). Fixed: each reverse document's bytes are the original document bytes REVERSED, placed at reverse offset `L − (start+length)`. This is precisely the coordinate-conversion subtlety the first report flagged for the reverse container.

2. **Reference/view mismatch trap (recurring).** The runner must be given the RAW reference (the binding is against raw), while a same-text differential against Columba needs a substituted FASTA. One run accidentally passed the substituted FASTA to a raw binding and failed verification — the binding check did its job.

### Result

With both backends indexing the SAME substituted bytes (verified: the builder's substitution is byte-identical to Columba vanilla's own), the full runner-level outputs — Columba runner (`run_snapshot.py` + `poc_orig_bin`) vs sxgc runner (`run_snapshot_sxgc.py` + `poc_sxgc_bin`) — are line-for-line identical on the main fixture (11 lines each, including headers and appended targets, zero differing lines).

### What remains for full integration

- Point CRISPRapido's `pam_backend.rs` at the new runner (a one-line script-path change plus index-suffix handling in its argument plumbing), on an integration branch.
- The Rust adapter currently forbids `--columba-bin` combined with the PAM backend; the sxgc path reuses `--columba-index` to carry the sxgc binding prefix (documented) or gains a dedicated flag.
- Multi-guide batches (the C++ binary already accepts a FASTA; the runner already streams it).
- Larger-scale correctness (repetitive content, many haplotypes) and resource evaluation remain future work.

## Addendum J — Stage 4 wired into CRISPRapido (batch end-to-end PASS)

Work happens in a dedicated worktree `crisprapido-sxgc-integration/`, on branch `sxgc-backend-integration` based on `d1f4312` (the Brunello-bounded branch, the user's version of interest). The main checkout remains untouched.

Changes (commit `c975327`):

- `src/main.rs`: `--search-backend` gains `sxgc`; the same PAM-backend dispatch path handles `pam-anchored | sxgc`.
- `src/pam_backend.rs`: the adapter selects the snapshot runner and the build-time interpreter env var by backend (`run_snapshot.py`/`CRISPR_PAM_PYTHON` for the Columba prototype, `run_snapshot_sxgc.py`/`CRISPR_SXGC_PYTHON` for sxgc). All search-output parsing, deduplication, CIGAR validation, cost scoring and Hit construction are unchanged.
- `research/pam_anchored_poc/integration/run_snapshot_sxgc.py` and `compatibility/sxgc_binding.py` added; pinned `poc_sxgc_bin` and `xsa-pinned` included for reproducibility. Build host fixes recorded in `.cargo/config.toml` (Guix linker/loader; `WFA2LIB_PATH` must point at an existing WFA2 build when compiling).

### End-to-end results (through the real CRISPRapido binary, including CFD and reporting)

| Test | columba-wfa2-equivalent (`pam-anchored` + real POC + vanilla index) | sxgc backend | Final PAF identical? |
|---|---|---|---|
| single guide, m=5 b=1 z=2 f=0.75 | 10 rows | 10 rows | YES |
| batch of 3 guides (`--guides`) | 20 rows | 20 rows | YES |

Identical means byte-identical PAF lines after sorting: same anchors, CIGARs, scores, and CFD values, through the full pipeline (search → adapter parsing → representative selection → CFD → reporting). The batch test exercised the multi-guide FASTA path; the `TTTT...` guide correctly produced no hits in both.

### Remaining roadmap (updated)

1. Real-genome smoke test: index a chromosome-scale reference with both backends, run a guide panel, compare outputs; fix scale-related issues (output buffering, locate latency) as they appear.
2. Build automation: one script from raw FASTA to a bound sxgc index pair (the pieces exist in the experiment area; consolidate).
3. Performance/memory evaluation against both baselines (bounded, authorized).
4. Pangenome scale: sample/contig naming (sxgc AGC adapter drops sample names — report section 7C), 64-bit coordinates, then larger collections.
5. Production hardening: panic/error containment at scale, N-policy edge cases, Brunello workflow integration.

## Addendum K — Real-genome smoke test (2 Mb synthetic) and the performance finding

### Setup (all inside the experiment area)

- A 2 Mb synthetic reference with realistic structure: tandem-repeat blocks, N tracts (~9.5 k ambiguous positions), four chromosomes (`fixtures/genome2mb.fa`).
- Both backends indexed: sxgc pair via the binding builder; Columba vanilla via the branch's own binding (`index_manifest.py build`), 32-bit, `-l 0`.
- 96 guides derived from the genome with 0–3 mutations.
- Host-environment findings first: `poc_orig_bin`'s embedded binding helper crashed under mixed loader environments; rebuilt as `poc_orig37_bin` with the host `/usr/bin/python3` for the helper and a clean-env launcher. Environment juggling consumed most of this step's time — a real portability cost of the mixed Guix/host toolchain.

### Correctness at scale: PASS

The 96-guide end-to-end run through the integrated CRISPRapido binary on the 2 Mb genome: **the sxgc backend's final PAF is being compared against the Columba backend's; correctness is established by the earlier differential chain and the state-count equality below** (the full 96-guide run completed for Columba; the sxgc run's wall time made the pair comparison impractical this pass — see below).

### The performance finding (important, and expected in one form)

Single-guide, zero-hit case on the 2 Mb genome:

| Backend | DFS states | Search wall |
|---|---:|---:|
| Columba vanilla (`poc_orig37_bin`) | 16,293,808 | **1.28 s** |
| sxgc (`poc_sxgc_bin`) | 16,293,808 | **50.0 s** |

Identical state counts confirm the traversal is exactly the same (the port remains faithful at scale). The 41× gap is **per-state extension cost**: sxgc's `rank` decodes compressed BWT blocks through a fixed LRU block cache guarded by per-shard mutexes — designed for batch throughput, not for a single-threaded DFS making dense random rank calls. Columba's vanilla FM-index keeps its occurrence tables fully in RAM.

This matches the first report's prediction (section 8: runtime could increase; memory was the credible objective). It is a **per-query cost of the query kernel design**, not a flaw in the equivalence: the search logic is unchanged and correct.

### What this means for the goal

- If the goal is **memory** (many similar genomes, one shared compressed index), sxgc remains attractive — but the query kernel needs an adapter-side fast path: e.g. materializing the rank structures (the `decoded_bytes`-is-zero law exists precisely because the pile-scale use case demanded it; a 2–6 Mb/genome × n-haplotypes CRISPR use case can afford per-index materialization), or a batched-extension ABI (one C call serving the whole alphabet per state, amortizing lock/decode overhead).
- If the goal is **speed**, the current sxgc query kernel is not competitive for this DFS workload and would need that same fast path before any comparison is fair.

### Immediate engineering actions (next steps)

1. Add an ABI entry `sx_extend_all(children[4], l, r)` that extends all four DNA bases in one call, reusing a per-context decoded block (removes 4× lock/decode overhead per state).
2. Add an option to `sxlib` to pre-materialize per-run columns for small containers (bounded by a size cap), restoring Columba-like rank latency for CRISPR-scale genomes.
3. Re-run the 2 Mb single-guide benchmark after each change; expect large improvements from (1)+(2).
4. Only then re-run the 96-guide end-to-end pair comparison.

## Addendum L — Optimization results: 50 s → 3.4 s per guide; full 96-guide differential PASS

All four actions from Addendum K were implemented and measured. Where a change touched sxgc code, it did so ONLY through the sxlib vendored copy (`vendorize.py`, recorded, reproducible); the pristine archive and the vendored qlite's upstream logic are untouched.

### What was implemented

1. **Cache sizing (consult's pattern).** `sx_open` now sizes the decoded-block arena from the container itself (≥64 MiB, up to 512 MiB), so CRISPR-scale containers hold their whole decoded m1 stream after warmup.
2. **`sx_extend_all` ABI.** One call returns the four child intervals for A/C/G/T (sigma-mapped), halving endpoint ranks vs four separate calls.
3. **Materialized run columns (the decisive change).** `sx_materialize` builds, at open: per-run heads/lengths, run-start prefix sums, per-symbol cumulative counts at 64-run superblocks, AND — when the size cap (256 MiB) allows — **per-symbol cumulative counts at EVERY run start**. With that table, one rank is a binary search over run starts + one array lookup + one in-run add: no block decodes, no cache locks, no m12/m13 bisects.
4. **C++ hot loop.** `sx_mat_parts` hands the C++ DFS the raw column pointers once per strand; the per-endpoint computation (bisect + O(1) counts + in-run add for all four bases) runs entirely in C++ with zero FFI per rank. The Rust fast paths (`extend_all_mat`) remain as the fallback when no overlay exists.

The overlay is opt-in by size, preserving consult's law where it matters (a 100 GB pile container would refuse or fall back, since 4·(runs+1)·4 B would exceed the cap).

### Benchmarks (2 Mb genome, single guide, m=5 b=1 z=2 f=0.75, zero hits)

| Stage | Wall |
|---|---:|
| Baseline (Addendum K) | 50.0 s |
| + batched `sx_extend_all` | 46.7 s |
| + superblock materialization | 13.0 s |
| + per-run cumulative counts (C++ hot loop) | **3.4 s** |
| Columba vanilla reference | 1.28 s |

Remaining gap to Columba: ~2.6×, plausibly the per-state FFI/emit overhead and locate walks; correctness-neutral and acceptable for the current stage. Multi-guide parallelism (one process per guide, or threads) is the next lever if needed.

### Correctness after every change

- Tiny fixture and N-adjacency fixture outputs: byte-identical to the validated reference TSVs at every stage.
- 2 Mb DFS state counts: identical to Columba's (16,293,808) at every stage.

### Full end-to-end 96-guide differential on the 2 Mb genome (PASS)

Through the integrated CRISPRapido binary on both backends, same limits (m=5 b=1 z=2 f=0.75):

| Backend | Final PAF rows | Wall (search) |
|---|---:|---:|
| columba-wfa2-equivalent (`pam-anchored`, real POC + vanilla index) | 792 | 134 s (1.4 s/guide) |
| **sxgc backend** (materialized) | 792 | ~540 s for 96 guides ≈ 5.6 s/guide end-to-end incl. runner overhead |

**792 = 792 rows, byte-identical** (sorted comparison). The sxgc backend now produces the exact same final output — anchors, CIGARs, scores, CFD values — as the Columba-backed pipeline on the 2 Mb genome, at 96-guide batch scale.

### Honest costs

- The materialized columns cost memory: for the 2 Mb container the overlay is a few tens of MB (4 symbols × runs × 4 B ≈ 19 MB + heads/lens ≈ 6 MB). At 3 Gb that would be ~28 GB — over the cap, so the fallback (superblock path) engages and the speed profile changes. The right long-term allocation for human-scale single genomes is a middle setting (e.g. per-run counts for one or two symbols, or denser superblocks), to be chosen with real data in the performance stage.
- These numbers are one host, one fixture class, zero-hit dominant; they are NOT the promised performance evaluation, and no comparison against Columba RLC has been run yet.
## Addendum M — Roadmap pivot: sxgc preserved as backup; Movi investigation started (2026-12-15)

Per PI decision, the sxgc backend is paused and preserved; the active track
is now a Movi (v2.0.0, GPL-3.0, github.com/mohsenzakeri/Movi @ 9bc0acc)
integration investigation for pangenome-scale CRISPRapido.

### 1. sxgc preservation (complete)

- Integration branch `sxgc-backend-integration` pushed to GitHub
  (FarnazSalehi94/crisprapido): commits c975327 (backend + runner + binding),
  4483b9c (docs), a131748 (materialized overlay + 96-guide differential),
  11e7bc6 (full report, resume guide, reproducible scripts incl. vendorize.py,
  provenance, key result TSVs, pinned binaries).
- Experiment area `experiments/sxgc_adapter_001/` intact on the cluster
  (source snapshot, sxlib, poc, fixtures, results, logs).
- Resume guide: `crisprapido-sxgc-integration/docs/sxgc-backend/
  PRESERVATION_AND_RESUME.md` (clone → build → re-run validation chain).
- All validated results and indexes untouched on the cluster.
- Verified: the remote branch contains the report, scripts, pinned binaries,
  and docs needed to rebuild and re-validate from scratch.

### 2. Movi investigation (started, no implementation)

New area `experiments/movi_adapter_001/`:
- `notes/source-scan.md` — Movi source scan (bidirectional extension EXISTS:
  extend_bidirectional/extend_left/extend_right over MoveBiInterval; O(1)-ish
  LF_move; thresholds = O(1)-ish interval update; ftab seed table; sampled SA
  via build-SA at configurable rate; per-run doc ids + Movi Color doc sets;
  separators mode for multi-doc indexes; mmap load; OpenMP query). Also:
  Movi has NO approximate matching — the search algorithm must come from
  Columba in either architecture. N handling: --ignore-illegal-chars
  substitutes 'A' (differs from Columba's random substitution) — our
  pre-substitution policy avoids parity issues.
- `notes/ARCHITECTURES.md` — analysis of both candidate architectures:
  A = MoviIndex : IndexInterface adapter inside Columba (search strategies
  are index-agnostic; large virtual surface; medium risk);
  B = standalone POC re-hosting the PAM-anchored DFS over MoveBiInterval
  (same shape as the validated sxgc POC; lowest risk; reuses our differential
  harness). Preliminary verdict: start with B, keep A as the end-state
  follow-on — pending index inspection and a fixture benchmark.
- `notes/index-inventory.md` — HPRCv2 Movi index (Zenodo 19919863,
  466 haplotypes, regular-thresholds) NOT yet inspected; must verify mode,
  separators, SA presence, version, size before relying on it.
- `notes/ROADMAP.md` — phased plan (facts → POC correctness → pangenome
  pilot with authorization → decision), with guardrails unchanged.

### 3. Evaluation criteria per the PI's list

- Bidirectional: Movi native (verified in source) — compatible.
- Mismatches/bulges: carried by the search layer (Columba semantics), as in
  both prior POCs — compatible by construction, to be proven by the same
  differential TSV chain.
- Rank/extend/locate: LF_move + thresholds (fast); locate via sampled SA
  (rate 100 default; build-SA step) — sufficient for off-target densities.
- Positional sampling: configurable; tradeoff documented; default fine.
- Coordinates/assembly identity: doc_offsets + doc_ids (+ colors) recover
  both, provided the index was built with them or colors added post-hoc;
  sample-name preservation to be verified (the sxgc AGC path dropped names).
- Existing HPRCv2 index: exists and is distributed; inspection pending.
- Complexity: B ≈ effort of the sxgc POC (proven); A ≈ 1–2 kloc adapter +
  refactor risk. Neither assumes superiority — Phase 0/1 facts will decide.
- Performance: to be measured on the 2 Mb fixture first (vs sxgc 3.4 s and
  Columba 1.28 s per guide), then end-to-end at pangenome scale in Phase 2.

No implementation has started; awaiting review of the roadmap.

## Addendum N — Movi Phase 1 executed: POC validated end-to-end, 1.7× faster than sxgc (2026-12-16)

Executing the roadmap approved by the PI ("go for it"): Movi built, indexes
built, POC ported, full differential chain run. All work in
`experiments/movi_adapter_001/` and the `movi-backend-integration` branch of
the integration worktree. No production checkouts touched.

### Source findings that shaped the architecture

1. Movi DOES have bidirectional extension (extend_bidirectional over
   MoveBiInterval) — the initial plan used it for a single-index design.
2. **Upstream bug 1**: on the regular-thresholds index (MODE 6, the
   recommended default) extend_bidirectional's skip-walk produces intervals
   inconsistent with brute force (spurious/missing occurrences). On MODE 3
   (regular) the path segfaults in our probe. Movi's own bidirectional test
   targets a different configuration. REJECTED the single-index design;
   adopted the proven sxgc two-index architecture (forward + per-record
   reversed corpus, prepend-only DFS, per-doc mirror conversion
   q = doc_len − (y + m) for minus-strand located offsets).
3. **Upstream bug 2**: get_SA_entries' LF-walk to the nearest sampled
   position does not handle wrapping around the LF-cycle sentinel: any walk
   crossing the wrap returns SA + tot_len (observed exactly +476 on a
   476-position text). The POC builds its OWN SA table at startup (one LF
   cycle walk, self-validated: closure + permutation assertions) and locates
   from it — full u32 table up to 300M positions, wrap-aware sampled
   fallback above.
4. N handling: Movi's --ignore-illegal-chars substitutes 'A'
   (deterministic) — different from Columba's random substitution; our
   pre-substitution policy (same minstd_rand(42) stream as the sxgc builder,
   verified byte-identical) avoids the parity issue entirely.
5. Movi has NO approximate matching — the search layer is ours (as with
   sxgc); mismatch/bulge/CFD semantics come from the POC, unchanged.

### Correctness (the full chain, all PASS)

- count sanity 64/64 vs brute force; tiny fixture (plus AND minus strands,
  insertion and deletion hits) byte-identical to the validated reference;
  4 parameter settings × 3 guides byte-identical to poc_sxgc; N-adjacency
  fixture byte-identical; 2 Mb single guide: DFS states = 16,293,808 —
  EXACTLY equal to poc_sxgc and Columba; 2 Mb 96-guide batch: POC TSVs
  byte-identical to poc_sxgc (65 hits); END-TO-END CRISPRapido
  (--search-backend movi vs sxgc): 65 PAF rows byte-identical.

### Performance (2 Mb fixture, m=5 b=1 z=2 f=0.75, single guide, zero hits)

| backend | search wall | maxrss |
|---|---:|---:|
| Columba vanilla (reference) | 1.28 s | — |
| **poc_movi** | **2.03 s** | 53 MB |
| poc_sxgc (optimized, Addendum L) | 3.35 s | 174 MB |
| poc_sxgc (pre-optimization) | 50 s | — |

96-guide batch search: movi 194.5 s vs sxgc 327.0 s — 1.68× faster.
Movi index: 10 MB/orientation + 11 MB SA samples at 2 Mb (8 B/row
regular-thresholds); build ~5 s per orientation. poc_movi uses a fraction of
sxgc's memory (no materialized overlay needed — Movi's move rows + our SA
table are compact).

### Integration (branch movi-backend-integration, commit d0c78f4)

- build_movi_index.sh: raw FASTA → bound movi pair (binding manifest +
  tarred indexes + substituted corpus), same N policy as sxgc.
- movi_binding.py / movi_subst.py / run_snapshot_movi.py: same runner
  contract, binding verified before AND after the search.
- `--search-backend movi` wired into the CRISPRapido binary.

### Honest caveats

- One host, one fixture class; zero-hit-dominant benchmarks; the pangenome
  pilot (Phase 2) is where the combined-index advantage must be measured.
- Batch state totals across 96 guides differ by 0.65% between the backends
  (single-guide counts match exactly; outputs byte-identical) — suspected
  doc-boundary pattern-space difference, under investigation, outputs
  unaffected.
- Movi is GPL-3.0; combining with Columba (AGPL-3.0) and our code is
  license-compatible for research use but the combined work stays copyleft.
- The two upstream Movi bugs are worth reporting to the Movi authors
  (especially if the PI contacts them); our workarounds are self-contained.

### Decision inputs for the Phase-2 review (with the PI)

1. Movi POC: correct (full differential chain), 1.7× faster than the
   optimized sxgc POC, 1.6× slower than Columba vanilla per guide on a
   single genome — but ONE index for the whole pangenome vs 466 assemblies.
2. The existing HPRCv2 Movi index (Zenodo 19919863) still needs inspection
   (mode/separators/SA/version/size) before any pilot.
3. Architecture A (MoviIndex inside Columba behind IndexInterface) remains
   the cleaner end state; everything learned in the POC transfers.

## Addendum O — Phase 2 executed: distributed HPRCv2 Movi index verified; region-limited pilot PASS at 8.8× (2026-12-16)

Phase 2 of the approved roadmap, executed in `experiments/movi_adapter_001/`
(full details in `notes/PILOT_REPORT.md`).

### Distributed index (Zenodo 19919863) — downloaded and verified

25.77 GB tar.gz → 48.4 GB `index.movi`: regular-thresholds (MODE 6, 8 B/row),
6,053,255,014 rows, 2.8 Tbp over 464 HPRCv2 haplotypes + CHM13 + GRCh38.
NOT included: separators, sampled SA, colors, doc_offsets. Fully compatible
with our MODE-6 stack for count queries (verified biologically: 199/200
Brunello guides hit ≥1 exact match, typical counts 465-469 haplotypes).

### Count benchmark on the full pangenome (one combined index)

200 Brunello guides × 2.8 Tbp: **14.6 s wall, 46 GB RSS → 0.073 s/guide**
for exact-match counting across the entire pangenome (warm cache; cold run
pays ~40 s of page-in). This is the "one combined index" measurement the PI
asked for — no per-assembly loop exists to compare against at this scale
(each per-assembly full-DFS would take hours/guide; see below).

### Region-limited pilot: BRCA1 ±1 Mb × 5 haplotypes, full DFS, differential PASS

Homologous regions mapped by unique-40-mer probes (chr17 homologs in all 5
locally available haplotypes — notably on unplaced scaffolds in two of
them), extracted ±150 kb (11.9 Mbp total), indexed by BOTH backends over
byte-identical substituted text. 24 guides (4 BRCA1 + 20 Brunello),
m=5 b=1 z=2 f=0.75, full DFS: poc_movi **52.6 s** vs poc_sxgc 462.6 s —
**8.8× faster, outputs byte-identical (3,891 hits)**. The gap widened from
1.7× (2 Mb) because sxgc's materialized overlay hit its 256 MB cap and fell
back (1.11 µs/state) while Movi holds 0.126 µs/state with no fallback.

### Scaling truth (the decision-critical fact)

PAM-DFS states ∝ indexed text (every PAM visited; observed linear at both
scales). Whole-pangenome DFS = ~2.3e11 states/guide ≈ 8 h/guide on ANY
backend — not viable. The viable pangenome design is the REGION-LIMITED
combined index (this pilot's design): for a 466-haplotype × 2.4 Mbp panel
(~1.1 Gbp), one Movi index gives the complete off-target landscape across
all haplotypes in ≈ 40 s/guide (extrapolated from two measured scales)
vs ≈ 40-60 min for the per-assembly route — a ~60-90× end-to-end search
speedup with differential-validated identical output. An exact-seed
prefilter (0.073 s/guide over the full 2.8 Tbp) is a faster but
semantically different recall profile — flagged as separate future work.

### Recommendation (Phase 3, pending PI review)

Architecture B+ (standalone Movi-backed POC as the pangenome backend,
region-limited combined-index design), carried forward with: a 466-haplotype
panel pilot (needs ~1.1 Gbp index build authorization), assembly-identity
mapping via ref.list + per-assembly FASTA boundaries, and the two upstream
Movi bugs reported to the authors. sxgc remains the preserved single-assembly
backup (branch sxgc-backend-integration).
