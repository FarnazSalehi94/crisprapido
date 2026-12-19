# Addendum Q — Phase 3 (scaling, distributed-index augmentation, end-to-end)
# (2026-12-18, interim — two background jobs still running)

Phase 3 launched per the PI directive: two-phase Movi backend as primary,
pigeonhole/scheme restructuring discontinued (preserved in
poc/poc_movi_scheme.cpp + Addendum P for the manuscript). All work in
experiments/movi_adapter_001; production checkouts untouched; branches
preserved.

## 1. Region mapping at scale (new)

The 5-assembly pilot mapping was probe-based; scaling to 466 required a
proper mapper. minimap2 (asm5, -c) maps the GRCh38 BRCA1 window
(chr17:42,044,295-44,125,482, 2,081,188 bp) into each HPRCv2 assembly:

- 464/466 assemblies mapped and extracted (2 are MT-only pseudo-assemblies,
  hg002v1.1.{mat,pat}_MT.PanSN — no chr17, excluded).
- Union-of-alignments coverage >= 80% for 450 assemblies; 14 needed special
  handling (documented in pilot/mapall/summary.tsv):
  - 11 have the region SPLIT ACROSS TWO CONTIGS (real contig breaks in the
    BRCA1 window — a known hard-to-assemble locus); extracted from the best
    contig (partial window, 1.24-1.37 Mbp).
  - 1 (HG03834_mat) starts inside the region (window clipped at the contig
    start).
- Validation: 463/464 extracted windows contain all 4 BRCA1 guides (exact
  match, either strand); the single exception (HG03583_hap2) has 3/4 — a
  real variant at one guide site.
- Panels composed (pilot/panel-N.fa): N=5,10,25,50,100,464 (sorted
  assembly order; deterministic).

## 2. Diversity scaling — MEASURED, sublinear (the PI's directive)

Combined region-panel indexes (fw+rev, regular-thresholds), DFS 5/1/1,
24 guides, single thread, three-way differential:

| N haplotypes | text (Mbp) | DFS states | wall | rows |
|---:|---:|---:|---:|---:|
| 5   | 10.4  | 137,493,956 | 13.7 s | 2,185 |
| 10  | 20.8  | 138,012,203 | 13.7 s | 4,369 |
| 25  | 52.0  | 145,803,662 | 14.5 s | 10,937 |
| 50  | 104.1 | 163,271,653 | 16.3 s | 21,873* |
| 100 | 208.1 | 209,692,880 | 21.1 s | 42,971 |
| 464 | 965.6 | 242,721,482 | 26.8 s | 201,742 |

*row counts grow ~linearly (hits per haplotype), states grow SUBLINEARLY:
+0.4% (N=10), +6.0% (25), +18.8% (50), +52.5% (100), +76.5% (464) over N=5.
The increment per added haplotype shrinks (0.53%/hap at 50->100, 0.18%/hap
at 100->464) — shared sequence dominates; only private variants add states.
**The pessimistic 5.7x bracket is refuted experimentally: the measured
464-haplotype multiplier is 1.77x** (vs the 1.05-1.3x mild assumption).
Runtime: **1.12 s/guide** (26.8 s / 24) for the complete 464-haplotype
BRCA1-region landscape at 5/1/1, single thread.

Correctness at every scale: **Columba (poc_orig37, vanilla indexes built
over the SAME combined FASTA) = Movi DFS = two-phase — byte-identical row
sets at 4/1/1 AND 5/1/1 for all six panels** (results/phase3/).

One real bug found and fixed by the N=464 run: with shortened windows
(contig-break extractions), a minus-strand match can extend past its
record boundary; the mirror conversion underflowed and crashed recheck.
Fixed in both POCs (skip boundary-crossing windows — invalid
single-document hits); all gates re-passed.

## 3. End-to-end comparison (panel scale)

24 guides, 5-haplotype BRCA1 panel, 5/1/1:

| workflow | wall | output |
|---|---:|---|
| per-assembly (5 separate Columba-indexed searches, sequential) | 50.6 s | 2,185 rows |
| combined two-phase, 1 thread (incl. load) | 22.1 s | 2,185 rows |
| combined two-phase, 24 threads (incl. load) | **1.92 s** | 2,185 rows |

Outputs IDENTICAL (run_e2e_compare.sh; results/phase3/e2e/). The combined
24-thread pipeline is **26x faster end-to-end** than the per-assembly
workflow at this scale, with zero output difference.

## 4. Distributed-index augmentation (Q6) — in progress, key facts

The distributed HPRCv2 index (Zenodo 19919863, 48.4 GB, 2.806 Tbp) can be
augmented in place — no rebuild:

- It loads with our vendored Movi accessors (6,053,256,014 rows verified).
- LF-walk rate 122.3 ns/step -> a full SA pass costs ~9.5 h (running now;
  pid in logs/dist-ownsa.pid).
- OUR full u32 SA table is impossible at this scale (11.2 TB) — the
  pangenome path collects rate-1024 samples DURING the single LF-cycle walk
  (21.9 GB, wrap-correct; Movi's own sampler is not needed).
- Two scale-safety bugs found and fixed en route: (a) all_p (row -> BWT
  position) is populated ONLY by deserialize_sampled_SA — an index without
  ssa.movi must compute row starts from run lengths (48 GB transient);
  (b) the old permutation-audit seen-array would need 2.8 TB.
- **Record structure discovered**: sum(local assembly lengths) = 1.403e12
  = EXACTLY HALF the index's 2.806e12 — the index contains each record AND
  its reverse complement (movi-prepare-ref default, verified: per input
  record it emits [record, record_rev_comp], doc_offsets per record).
  doc_offsets therefore = cumulative sums over ref.list order with each
  entry counted twice; reconstruction + content-based verification once
  the SA table is ready.
- **Search-semantics consequence (important)**: with fw/rc records
  interleaved in ONE index, a '-' strand search on the rc records reduces
  to the '+' search logic with UNCOMPLEMENTED seeds (rc text = comp applied
  to the byte-reversed text, so the two complementions cancel). Our
  two-index design stays optimal for dedicated builds (1x states); the
  distributed index serves both strands from one structure at ~2x DFS
  states (both orientations explored; cross-orientation candidates are
  rejected by the raw-FASTA recheck — same arbiter argument as the N
  substitution). No rebuild required either way.

## 5. Full-genome combined N=5 index (running)

15.4 Gbp fw+rev combined build (5 local haplotypes, whole genomes) in
progress (PFP phase); will give the genome-scale diversity multiplier and
RAM profile. Thread-scaling and final clean benchmark tables will be
re-measured on an idle machine after the background jobs finish (the
N=464 thread walls above are contention-inflated and superseded).

## 6. Files

- run_map_all.sh + extract_mapall.py: 466-assembly region mapping/extraction.
- run_phase3_scaling.sh: panel composition + index builds + three-way
  differential + thread scaling.
- run_e2e_compare.sh: per-assembly vs combined end-to-end.
- run_gN_build.sh: full-genome combined index builds (N=5 running).
- results/phase3/: all TSVs; logs/: all run logs.

## 7. Full-genome combined N=5 — complete (2026-12-19)

The 15.4 Gbp fw+rev combined index (5 whole haplotypes) finished (build
2.46 h/strand; index.movi 15.7 GB/strand — sublinear in text, repeats share
runs). 24 guides, 5/2/1:

| run | states | wall | rows |
|---|---:|---:|---:|
| DFS (poc_movi, no dedup), 24 threads | 23,614,148,490 | 230.9 s | 3,803,555 |
| two-phase (dedup), 1 thread | 10,910,711,009 (1.50e9 skips) | 6,212 s | 3,803,555 |

**Byte-identical outputs.** Two decisive observations:

1. **The DFS state count barely grows with haplotypes at genome scale**:
   23.0e9 states (1 haplotype, 3.09 Gbp) -> 23.6e9 (5 haplotypes,
   15.4 Gbp) = **1.026x**.  The FM-index interval ALREADY merges identical
   contexts across haplotypes, so DFS states track pattern DIVERSITY, not
   corpus size (states/nt: 7.45 at 3.09 Gbp -> 1.55 at 15.4 Gbp).  The
   region-panel growth (1.77x at N=464) is an upper-bound-flavored
   measurement; genome-scale merging is far stronger.  The whole-pangenome
   projection improves accordingly: ~24-40e9 states/guide for 466
   haplotypes -> 1-1.7 h/guide single thread -> **4-7 min/guide wall at 24
   threads** -> the full Brunello library in ~5-9 node-days, exhaustive,
   byte-identical semantics.
2. The g5 search crashed repeatedly under MEMORY PRESSURE only (zombie
   processes from earlier launches; ASAN run clean, EXIT=0, deterministic
   state counts across runs).  Operational rule: one big search at a time;
   ~117 GB RSS for the g5 pair (indexes + ssa + SA samples + 15.4 GB raw
   reference string).
