# Addendum P — runtime-arithmetic correction, scheme/scheme-prototype
# investigation, two-phase exact pipeline, shared-memory parallelism
# (2026-12-18)

Scope: the PI's post-Phase-2 questions (the "8 h/guide" check, threading,
schemes) and the follow-up directive: prototype pigeonhole anchoring and
Columba-style search schemes on top of Movi, benchmark 4/1/1 and 5/1/1
(mismatches / bulge events / bulge size), compare against Columba and the
Movi DFS, test regional then complete single-genome indexes, and implement
shared-memory parallelism without per-worker index duplication. Phase 3
remains ON HOLD. All work in experiments/movi_adapter_001/ + this branch;
nothing upstream touched.

## 1. The runtime arithmetic — corrected (this was a real error)

The Q-ANSWERS note's "~1-2 h/guide" whole-pangenome estimate applied the
1.05-1.3x states multiplier to the 24-GUIDE BATCH state total
(23.0e9 -> 24-30e9) and mislabeled it per-guide — an off-by-24 factor.
Correct chain (all measured):

  23,022,009,210 states / 24 guides = 959.25M states/guide   (3.09 Gbp, m5 b1)
  x 1.05-1.3 (pangenome multiplier) = 1.01-1.25e9 states/guide
  x 150.2 ns/state (measured at genome scale)       = 151-187 s/guide

New measurement replacing the 1.05-1.3x ASSUMPTION: five single-haplotype
copies of the pilot regions (real HPRCv2 haplotype diversity) were built
(hprc-index/p1-*) and searched: 397.8M-411.9M states per haplotype vs the
5-haplotype joint index's 417.1M -> the haplotype-diversity multiplier is
**1.041x for 4 additional haplotypes** (0.0101x/hap linearized). Honest
bracket for 466 haplotypes: 1.05x (mild assumption) to ~5.7x (naive linear
extrapolation of the measured increment; real increments shrink as shared
variants saturate). Whole-pangenome full-DFS: **2.5-3.1 min/guide**,
up to ~14 min/guide at the pessimistic bracket. The Addendum-O 8 h/guide
figure was wrong by ~5x from a bad state count; my own 1-2 h correction was
wrong by 24x from the batch/per-guide conflation. Brunello library
(77,441 guides, single thread): 3,250-4,030 core-hours (up to ~31k at the
pessimistic bracket) — 5.6-7 days on one 24-core node at 24-thread
parallelism (measured below), i.e. the original Phase-3 design is viable
without any algorithmic replacement.

## 2. Search-scheme prototyping (composition family + split-budget pigeon)

Ground truth for semantics: CRISPRapido's parameters are
(max_mismatches, max_bulge_events, max_bulge_size) — so the requested
"4/1/1" and "5/1/1" map exactly onto the POC CLI
(poc_movi ... 4 1 0.75 GG 1 / 5 1 0.75 GG 1). The validated bulge machine
(poc.cpp) admits ONE contiguous bulge event of length <= maxgap.

Probes (pilot, 5/2/1, 24 guides, PAM-rooted DFS with an exact constraint on
guide chars [b,e) — POC_MOVI_PART_EXACT):

| exact range | DFS states | wall |
|---|---:|---:|
| none            | 417.1M | 39.6 s |
| [0,4)  distal   | 416.9M | 40.7 s  (never binds: paths die before) |
| [8,12)          | 248.9M | 22.7 s |
| [10,14)         |  69.8M |  6.0 s |
| [12,16)         |   6.0M |  0.49 s  (70x) |
| [14,18)         |   4.5M |  0.49 s  (93x) |
| [16,20) proximal|  28.5M |  2.98 s  (14.6x) |
| [18,22)         | 178.0M | 17.4 s |

Implemented and differential-gated:

a) **Composition-family scheme** (poc_movi_scheme, POC_SCHEME_MODE=comp):
   one search per ops distribution over p = K+1 parts with exact cumulative
   windows (complete by construction for the unidirectional PAM-rooted
   search; ops attributed at application time; trailing 'D' ops = a virtual
   extra part). Byte-identical on all fixtures. BUT 668-20,930 searches per
   guide-strand re-exploring root neighborhoods: **3.2x SLOWER** than the
   DFS (pilot: 53.5 s vs 8.3 s at 4/1/1; 230 s vs 14.8 s at 5/1/1),
   byte-identical output.

b) **Split-budget two-sided pigeon** (POC_SCHEME_MODE=split, the
   Columba-style architecture): search (j, e_l, e_r) = part j exact + <= e_l
   ops left + <= e_r ops right (e_l+e_r <= K), complete by pigeonhole
   (K < #parts guarantees an op-free part). Requires BIDIRECTIONAL search:
   implemented on the two-index setup with validated primitives only — the
   anchor interval is materialized in both corpora (they correspond 1:1 via
   the per-record byte reversal); the left phase prepends on the primary;
   at the single direction switch the secondary interval is REBUILT per
   surviving state by re-matching the byte-reversed matched string
   (O(|w|)); the right phase prepends in the mirrored corpus = appends on
   the original. One non-obvious correctness discovery: a matched string
   occurring only ACROSS a document boundary in the concatenated primary
   text has no mirror occurrence in the per-record-reversed corpus — such
   states can never yield a valid single-document hit and are dropped at
   the switch (byte-identical output confirmed). Byte-identical on tiny +
   N-adjacency + the 4-config matrix. BUT the unbalanced searches
   (e_l=0/e_r=K, e.g. distal anchor + full budget on 17 chars) each cost
   ~a full DFS: **2-21x SLOWER** (4/1/1: 30.7 s vs 8.3; 5/1/1: 126.9 s vs
   14.8; 5/2/1: 899.9 s vs 40.1) and, before the pattern-constraint fix
   below, lost 1-5% of representatives.

c) **Why schemes lose at 20-mer scale (the decisive finding)**: with
   20-char guides and K = 5-7 total ops, every complete scheme family must
   include searches whose weakly-anchored side carries the full budget over
   ~17 chars — each such search costs ~the full DFS, and the family
   multiplies that. Columba's schemes pay off for 100-150 char reads with
   12-20 char pieces; at our pattern length the pieces are 3-4 chars and
   the anchoring advantage collapses. Additionally, two structural facts
   protect the DFS: (i) the ~50x bulge cost is SEMANTIC — bulges at
   different positions are different candidates (different CIGARs) that all
   compete in the representative rule, so the D/I branching cannot be
   merged or pruned without changing output; (ii) state-merging across
   different alignment paths is UNSAFE for candidate preservation (proven:
   "I=" vs "=I" prefixes over equal guides reach identical (interval, i,
   mm, ins, del, gs, gl) states with different bulge positions — merging
   drops a candidate that can win the representative; this is exactly the
   43%-hit-loss the earlier naive dedup experiment showed).

## 3. The two-phase exact pipeline (poc_movi_win) — semantics-exact by
## construction

Phase 1 (window discovery): the DFS walk stripped of per-path ops strings,
recording terminal (interval, span, ins, del) and the located
(contig, wstart) windows. Phase 2 (path enumeration): per window
(contig, wstart, span, ins, del) enumerate ALL I/D placements the machine
admits (<= 1 contiguous run of length <= maxgap; the '='/'X' labels are
irrelevant because the recheck re-derives them from the raw FASTA) and pass
each through the UNCHANGED recheck + representative rule. The candidate set
equals the plain DFS's candidate set exactly (windows: merged states are
completion-equivalent; paths: locally re-enumerated), so byte-identical
output is structural, not incidental.

Results (pilot, single thread, byte-identical on every fixture and config):

| config | Columba (poc_orig37) | Movi DFS | two-phase | two-phase+exact-state dedup |
|---|---:|---:|---:|---:|
| 4/1/1 | 11.3 s | 8.32 s (86.4M) | **7.07 s** | 25.7 s |
| 5/1/1 | 14.5 s | 14.75 s (150.9M) | **12.60 s** | 48.2 s |
| 5/2/1 | 40.2 s | 40.14 s (417.1M) | **34.5 s** | 66.4 s |

**Triple convergence**: for every config the anchor sets AND all rows
(CIGARs, scores, positions) are byte-identical across real Columba, the
Movi DFS, and the two-phase pipeline.

The exact-state dedup (visited (interval, i, mm, ins, del, gs, gl)
table; span/matches derivable; gl canonicalized to 0 for closed events)
cuts expansions 1.7-2.1x but its probe cost (~180-250 ns vs ~60-96 ns per
step) makes it a net wall-time LOSS at every scale tried (also measured at
genome scale: 10.6e9 expansions but 7,108 CPU-s vs the DFS's 3,458, with a
492 GB table footprint at 24 threads). Kept behind POC_WIN_DEDUP_MAXI /
POC_WIN_NODEDUP for the record; default OFF. A 128-bit-fingerprint variant
would trade the exactness guarantee for speed and was not adopted.

## 4. Shared-memory parallelism (no per-worker index duplication)

Both POCs (poc_movi, poc_movi_win) now take POC_*_THREADS=T: the
(guide x strand) work items are distributed over T std::threads sharing the
deserialized read-only index (verified: LF_move/backward_search_step mutate
only their arguments); per-item results are aggregated in the serial order,
so threaded output is byte-identical to serial output (gated).

| benchmark | 1 thread | 8 | 16 | 24 |
|---|---:|---:|---:|---:|
| pilot DFS 5/2/1 | 40.1 s | — | — | **3.16 s** (12.7x) |
| pilot two-phase 5/2/1 | 34.5 s | 4.67 s | — | **1.66 s** (20.8x) |
| genome DFS 5/2/1 (3.09 Gbp) | 3457.8 s | — | — | **155.5 s** |
| genome two-phase 5/2/1 | ~3430 s | — | — | **142.8 s** |

Genome-scale correctness: all three 24-thread genome runs reproduce the
single-thread genome output byte-identically (762,012 rows); the two-phase
run's expansion count is exactly the DFS's 23,022,009,210. Peak RSS
97.5 GB — ONE shared copy of the two indexes + SA tables for all 24
workers (the explicit requirement: no per-worker duplication).

Combined with the corrected arithmetic: whole-pangenome exhaustive search
at 5/2/1 ≈ 151-187 s/guide single-thread ÷ 24 threads ≈ **6.3-7.8 s/guide**
wall ⇒ the full Brunello library ≈ 5.6-7 days on ONE 24-core node, or
hours on a small cluster — the exhaustive whole-pangenome design is
VIABLE as originally planned, with byte-identical semantics, without the
risky scheme machinery.

## 5. What was NOT adopted (and why — for the record)

- Columba's bit-parallel ED matrix machinery: its cluster/min-ED merging
  collapses alignment paths and cannot preserve the representative-over-
  all-paths rule without a per-window path re-enumeration (which the
  two-phase pipeline already provides more simply).
- Movi upstream extend_bidirectional (MODE 6 bug, Addendum N): still
  unpatched; our bidirectional capability uses only validated primitives
  plus the mirror rebuild.
- USE_NEXT_POINTERS (O(1) interval updates) is MODE-1-only in Movi 2.0.0;
  enabling it for MODE 6 grows rows by ~2x — future work if per-state cost
  must drop further.
- Exact-seed prefilter (0.073 s/guide whole pangenome): different recall
  profile (exact seeds only), still flagged as future work, NOT part of
  the parity guarantee.

## 6. Files

- poc/poc_movi_scheme.cpp (+ build_poc_movi_scheme.sh): composition +
  split-budget scheme executors (both differential-gated).
- poc/poc_movi_win.cpp (+ build_poc_movi_win.sh): the two-phase exact
  pipeline with optional exact-state dedup and shared-memory threading.
- poc/poc_movi.cpp: threaded (POC_MOVI_THREADS), plus the probe hooks
  (POC_MOVI_PROX_EXACT / POC_MOVI_PART_EXACT).
- run_gm_build.sh, run_pilot1_build.sh: reproducible index builds.
- results referenced: /tmp/{dfs,scheme,split,win,col}-*.tsv (regenerated
  on demand), logs/gm24-*.log, notes/Q-ANSWERS.md (arithmetic correction).

## 7. Recommendation for the Phase-3 decision

Adopt: (1) the corrected runtime model; (2) the two-phase pipeline as the
search layer (it is the platform for any future pruning and is
output-identical by construction); (3) shared-memory threading with one
read-only index copy; (4) the original region-limited combined-index
design for panels. Skip: search-scheme restructuring at 20-mer scale
(measured net loss), cross-path state merging (semantically unsafe),
exact-seed prefilters (recall profile change).
