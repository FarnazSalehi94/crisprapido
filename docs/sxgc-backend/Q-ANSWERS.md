# Investigation: whole-pangenome runtime questions (pre-Phase-3)

Date: 2026-12-17. All measurements on moosefs node, AMD EPYC 7402P 24-core,
503 GB RAM. Pilot corpus = 5 haplotypes × BRCA1/8-gene regions, 11.9 Mbp;
dup corpus = same ×2 (23.8 Mbp); rand corpus = 24 Mbp i.i.d. ACGT.

## Q1 — The 8 h/guide estimate was wrong

Addendum O recorded: `2.3e11 states × 126 ns ≈ 8.0 h`. Check:
`2.3e11 / 2.8e12 nt = 0.082 states/nt` — matches no measurement. Measured:

| corpus | guide-strand states | states/nt |
|---|---|---|
| 2 Mb (single guide) | 16,293,808 | 8.14 |
| 11.9 Mbp pilot (avg/24 guides) | 8.71M (per strand ~17.4M both) | ~1.46/nt |
| 23.8 Mbp dup (SAME guide) | 17.381M (+0.007%) | 0.73/nt |
| 24 Mbp random (i.i.d.) | ~54.4M/guide-strand | 2.27/nt |

**State count saturates with corpus size** (dup test: +0.007% states when
text doubled) and is **diversity-bound, not length-bound**. The states/nt
ratio falls as the corpus grows (repeats/prefixes shared). A correct
whole-pangenome estimate is therefore NOT linear in 2.8 Tbp: it is bounded
by the *reachable pattern diversity* of one guide + PAM + edit budget.
Rough upper bound from the random-corpus datum (maximal diversity, 24 Mbp):
54.4M states per guide-strand; the pangenome at 2.8 Tbp has far more
haplotype diversity than 24 Mbp, but states grow sublinearly (log-like in
unique k-mers). The honest answer: the 8 h figure is unsupported; the true
number must be measured on the real index (in progress: HG00097_hap1
3.09 Gbp, then the 48.4 GB pangenome index).

## Q2 — CPUs/threads in each benchmark

- poc_sxgc / poc_movi POC runs: **1 thread each** (no OpenMP in the POC).
- Columba poc_orig37: 1 thread.
- `movi query --count`: movi uses --threads for batch parallelism; measured
  1 / 8 / 32 threads on the 48.4 GB index over 200 and 2000 guides:
  **13.5 s in all cases** (thread count irrelevant — see Q6).
- All wall times quoted are single-process unless stated otherwise (the
  4-way/16-way concurrent-process test in Q9 is the exception).

## Q3 — Runtime breakdown (24 guides, 11.9 Mbp, post-hoisting)

| phase | time | share |
|---|---|---|
| index deserialize (once, both strands) | ~0.014 s | — |
| OwnSA build (once per strand) | ~2.0 s | one-time |
| DFS walk | ~37 s | **99.6% of search** |
| emit-enum + SA locate | ~0.5 ms/guide | ~0.03% |
| verify/recheck | 913 ns/cell × 13,149 cells | ~0.3% |
| hit store/output | negligible | — |

94.4 ns/state warm. DFS is the only phase that matters.

## Q4 — "Linear in text length" is refuted

Doubling the corpus 11.9→23.8 Mbp: states 17,380,858 → 17,382,072
(+0.007%); cells/rechecks/hits exactly double (they are per-occurrence).
The state space = nodes of the reverse-suffix trie reachable within the
edit budget — bounded by unique sequence diversity, not corpus length.
Random 24 Mbp (max diversity) gives 3.1× the states of the same length of
real repeat-rich sequence.

## Q5/Q6 — Index loaded once; thousands of guides per load

- poc_movi v2 deserializes each strand's MoveStructure **once per process**
  and shares it read-only across all guides (LF_move/backward_search_step
  mutate only their arguments; Movi's per-run log counters disabled).
- Hoisting alone: 52.6 s → 39.4 s for 24 guides (−25%).
- Marginal per-guide cost measured by guide replication: 240 guides
  (24 × 10 identical reps) take 392.7 s = exactly 10 × 24-guide states
  (4,171,342,360 = 10 × 417,134,236; zero amortization because the DFS is
  per-guide, but also zero re-load cost).
- Movi's own `query --count` on the 48.4 GB pangenome index: 200 guides
  13.5 s, 2000 guides 13.5 s ⇒ the 13.5 s is fixed load/deserialize cost;
  marginal exact-seed query ≈ ≤0.2 ms/guide warm.
- Yes: one resident index serves thousands of guides; load ~13.5 s
  (pangenome) / ~0.6 s (pilot).

## Q7 — Multi-guide sharing: measured upper bound, but semantics trap

With `POC_MOVI_DEDUP=1` (visited-state hash set, within one search):
8 guides: total visits 33,816,268 with dup_visits 6,552,345; unique states
27.26M vs ~137.6M visits unpruned ⇒ **~5× state redundancy** (same
(interval,i,mm,ins,del,matches,span,gap_state,gaplen) reached via different
ops paths).

**BUT naive dedup-pruning is NOT semantics-preserving**: different ops
paths reaching the same state carry different CIGARs/alignments, and the
representative rule + recheck depend on the exact ops string. Measured:
dedup run lost 43% of hits (833 → 471 rows) and changed CIGARs. A correct
version must keep all (or Pareto-optimal) alignment labels per state — a
real redesign (DP over states rather than path enumeration). Potential net
gain after hashing overhead: ~2–3×. Flagged as future work; the pilot's
cross-guide sharing is negligible (distinct guides diverge immediately).

## Q8 — Columba-style pruning

Current DFS = PAM-anchored prefix DFS with early termination on
`matches + i + 1 < fraction` and gap budget. Columba production uses
search schemes / flexible seeding over a *bijective* FM-index. Applicable
ideas, in order of expected value:
1. State memoization with alignment-label retention (Q7) — ~2–3×.
2. Gap-state merge keys are already tight; adding (last-op class) to the
   key would OVER-merge (unsafe).
3. True Columba search schemes do not transfer directly: they assume
   uniform edit distance semantics, while the PAM-anchored prototype has
   asymmetric bulge/gap states. Any scheme adoption must re-pass the
   byte-identical gates.

## Q9 — Parallelism with a shared read-only index: measured

Concurrent independent processes, each with its own deserialized copy of
the (37 MB ×2) index, 24 guides each, 4-core … 16-way:

| concurrency | wall (24-guide batch) | throughput gain |
|---|---|---|
| 1 | 43.9 s | 1× |
| 4 | 43.8 s | 4.0× (perfect) |
| 16 | 49.2 s | 13.6× (85% eff.) |

No contention: DFS is read-only over the index; each process ~180 MB RSS.
Caveat: this is a small index (cache-resident). At 48.4 GB the DFS becomes
RAM-latency bound; per-thread state working set ~1–2 GB ⇒ the 466-guide
whole-pangenome run should be re-measured (in progress at 3.09 Gbp).
For the real backend: one process per thread with `movi`'s mmap-backed
deserialize (or fork-after-load COW sharing) avoids N × index copies.

## Q10 (added) — Genome-scale measurement (HG00097_hap1, 3.09 Gbp)

Indexes: hprc-index/gm-{fwd,rev} (regular-thresholds; 38 GB per strand incl.
ssa.movi rate-100 sampled SA); substituted text identical policy as pilot.
24 pilot guides, m=5 b=1 f=0.75, single thread:

| metric | value |
|---|---:|
| DFS states (24 guides, both strands) | 23,022,009,210 |
| states per guide-strand (avg) | 479.6M (range ~399-488M) |
| search wall | 3457.8 s → **144.1 s/guide** |
| ns/state | **150.2** (vs 94.4 warm-pilot — 1.6× RAM-resident penalty) |
| hits | 762,012 (min 9,677 / max 66,881 per guide) |
| recheck cells | 2,208,844 (states/cells ≈ 10,400:1) |
| load: deserialize 21.2 s/strand; OwnSA build 465-553 s/strand (cached → ownsa.bin, 12.1 GB/strand) |
| max RSS | ~100 GB (both indexes + both full SA tables) |
| correctness | 1,000 sampled hits re-verified against raw FASTA: alignment span, per-column mismatch count, PAM context — all exact (both strands) |

### Revised scaling picture (supersedes the PILOT_REPORT §4 arithmetic)

- States/nt on a SINGLE haplotype: 2 Mb → 8.14; 3.09 Gbp → **7.45**. The
  ratio is stable — per-haplotype state count ≈ 7.5 × text length. The
  pilot's 1.46/nt was 5-haplotype redundancy dilution (same loci ×5 share
  most states), NOT a saturation law. Q4's earlier "saturation" claim is
  refined: saturation holds when the added text is redundant copies of
  already-seen sequence (dup test) — NEW diverse sequence adds states
  proportionally.
- Whole-pangenome full-DFS projection (CORRECTED 2026-12-18 — see below):
  **~151-187 s/guide** at the 1.05-1.3× states multiplier, up to ~14 min/guide
  at the naive measured-increment extrapolation (5.7×). The earlier
  "~1-2 h/guide" line was arithmetic error: it applied the 1.05-1.3×
  multiplier to the 24-GUIDE BATCH total (24-30e9 states) and mislabeled it
  per-guide — an off-by-24 factor. The correct per-guide chain:
  959.25M states/guide (measured) × 1.05-1.3 = 1.01-1.25e9 states ×
  150.2 ns = 151-187 s. Brunello library (77,441 guides): 3,250-4,030
  core-hours (single-thread), not 77k-154k.

### Measured vs assumed (2026-12-18, new measurements)

| quantity | status | value |
|---|---|---|
| states/nt, single haplotype | MEASURED (2 Mb, 3.09 Gbp) | 8.14, 7.45 |
| redundant-copy saturation | MEASURED (2× dup corpus) | +0.007% states |
| haplotype-diversity multiplier, 5 real HPRCv2 haps | **MEASURED** (new) | joint/avg = **1.041×** |
| increment per added haplotype (linearized from 5 points) | MEASURED, extrapolation UNRELIABLE | 0.0101×/hap → 5.7× at 466 (upper bound; increments shrink as shared variants saturate) |
| ns/state at genome scale | MEASURED | 150.2 (vs 94.4 pilot-warm) |
| ns/state at pangenome scale (48 GB index) | ASSUMED unchanged-2× worse | 150-300 |
| pangenome states multiplier (466 haps) | ASSUMPTION bracketed by measurement | 1.05×-5.7× |

Pangenome full-DFS honest estimate: **2.5-3.1 min/guide** (optimistic
assumption) to **~14 min/guide** (naive increment extrapolation),
3,250-31,000 core-hours for Brunello — uncertain but FAR below the old
8 h/guide figure. The pigeonhole/anchoring work (below) attacks this
directly and is now the priority.
- Region-panel (5-copy pilot analogue): state dilution persists at 466
  copies; a Brunello-scale targeted panel stays viable only if the panel
  region set is small (tens of loci). Full-library off-target discovery
  cannot be panel-limited.
- The DFS visits ~10,400 states per recheck (and ~600 states per hit at
  genome scale) — i.e. >99.99% of DFS work produces no terminal. This is
  the dominant inefficiency and the real target for Q8.

## Q8 (final answer) — pruning potential, measured

1. State memoization (dedup): ~5× state redundancy measured, BUT naive
   pruning is NOT semantics-preserving (loses 43% of pilot hits — different
   ops paths carry different CIGARs/alignments). A correct version needs
   per-state alignment-label retention (DP redesign): net ~2-3×.
2. The structural win is anchor pruning (Columba-style search schemes /
   pigeonhole): with mm budget 5 over the ~23-mer (PAM-adjacent) window,
   partitioning into ≥6 parts and anchoring at the exact part would skip
   the mismatch-neighborhood explosion (99.99% of states never reach a
   recheck). Expected 10-100× state reduction; requires either Movi
   bidirectional extension (upstream-buggy on MODE 6) or a paired
   fw/rev-index bidirectional DFS (our two-index design supports it) plus
   hit-dedup across anchors. This is the decisive Phase-3 design question,
   NOT the backend choice.
3. Budget dominance (pilot, 24 guides, measured):

| setting | states | hits | wall |
|---|---:|---:|---:|
| mm≤5 b≤1 | 417,134,236 | 3,891 | 39.2 s |
| mm≤4 b≤1 | 279,995,946 | 1,314 | 25.8 s |
| mm≤3 b≤1 | 112,047,619 | 400 | 10.1 s |
| mm≤5 b≤0 | 8,283,607 | 169 | 1.04 s |

**One bulge event costs ~50× the DFS state count** (the gap-state machine
branches per text char); the mismatch budget costs ~1.4× per extra mm.
Productions settings with bulges disabled (common for Cas9 off-target
search) would make whole-genome per-guide cost ≈ 144 s × (8.3/417) ≈
~3 s/guide on the 3.09 Gbp haplotype — a different viability regime.

4. Load cost, genome scale (HG00097 3.09 Gbp): cold 21 s deserialize +
465-553 s OwnSA build per strand; warm (ownsa.bin cache, 12.1 GB/strand):
deserialize 8.4 s + SA-cache load 17-20 s per strand ⇒ **54 s fixed warm
load** for both strands, then 144 s/guide. Cache-warm rerun reproduced
23,022,009,210 states and byte-identical output (logs/gm24-warm.log).

## Q9 (final answer) — parallelism at scale

- Process-level: measured 4.0× at 4 workers, 13.6× at 16 (small index).
  At genome scale each worker holds ~100 GB ⇒ naive per-process copies
  cap at ~5 workers/503 GB RAM. FIX: fork-after-load (deserialize into
  heap, then fork — search never writes index pages ⇒ COW shares the
  100 GB across all workers) or mmap-backed deserialization.
- Thread-level within one DFS: not profitable (irregular pointer chasing,
  inherently sequential interval walks); parallelize across guides.
- The exact-seed count kernel (Movi native) is load-bound, not
  per-guide-bound: 13.5 s fixed + ≤0.2 ms/guide marginal regardless of
  --threads (1/8/32 identical).

## Status

- Genome-scale indexes BUILT (logs/gm-{fwd,rev}.done; 38 GB/strand incl.
  ssa.movi). OwnSA cache (ownsa.bin, 12.1 GB/strand) created 2026-12-17.
- First genome-scale DFS measurement done (see Q10). Warm-cache pass
  (logs/gm24-warm.log) measuring fixed-cost floor in background.
- RECOMMENDATION before Phase 3 build-out: prototype pigeonhole anchoring
  on the pilot (measure the actual state reduction) — it changes the
  Phase-3 viability math by orders of magnitude. Backend choice (Movi vs
  sxgc) is secondary: Movi won at every scale (94→150 ns/state flat; sxgc
  overlay falls back above 256 MB).

## Appendix — tooling changes made during this investigation

- poc/poc_movi.cpp v3:
  - OwnSA full-table threshold raised 300M → 4.2e9 positions (genome-scale
    locate is O(1) with a 12.1 GB u32 table; the sampled fallback remains
    for >4.2e9, its walk bound raised to 2,000,000 LF steps — the old
    5×rate+16 bound was empirically wrong: gaps between sampled positions
    along the LF orbit are geometric with mean ~rate, max observed >516).
  - OwnSA disk cache: <idxdir>/ownsa.bin ("OSA1" header: tot_len, rate,
    zero_row, zero_pos, full flag) written after the LF-cycle build and
    loaded on subsequent runs (genome build 465-553 s → 17-20 s load).
  - Gates re-run after the change: TINY-GATE-PASS, N-GATE-PASS,
    PILOT-GATE-PASS (byte-identical vs stored references).
- run_gm_build.sh: reproducible genome-scale index build (prepare → build
  → build-SA → done marker).
- Guide-name caveat: poc parse truncates FASTA names at the first
  whitespace (prototype behavior); "Non-Targeting Control" guides collide
  under replication — sanitize names for synthetic batches.
