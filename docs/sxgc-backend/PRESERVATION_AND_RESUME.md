# sxgc CRISPRapido backend — preservation and resume guide

Date: 2026-12-15. Author: Farnaz Salehi, with a coding agent.

## Status

The sxgc-backed PAM-anchored search backend for CRISPRapido is
**implemented and validated at prototype scale**, and is **paused** in
favor of a Movi investigation. This document explains where everything
lives and how to resume.

## Where the work lives

### 1. CRISPRapido integration branch (push to GitHub)

- Repository: `github.com/FarnazSalehi94/crisprapido`
- **Branch: `sxgc-backend-integration`**, based on
  `d1f4312` (`brunello/bounded-10k-scoring-20261123`).
- Commits:
  - `c975327` — adds `--search-backend sxgc`, the sxgc runner
    (`research/pam_anchored_poc/integration/run_snapshot_sxgc.py`), the
    binding verifier (`research/pam_anchored_poc/compatibility/sxgc_binding.py`),
    the index builder (`experiments` copy — see below), pinned binaries
    (`research/pam_anchored_poc/poc_sxgc_bin`, `xsa-pinned`), and host
    build config (`.cargo/config.toml`).
  - `4483b9c` — `INTEGRATION.md`: usage + host build notes.
  - `a131748` — materialized run-columns optimization (50 s → 3.4 s per
    guide on a 2 Mb genome) and the 96-guide end-to-end differential
    (792 PAF rows, byte-identical to the Columba backend).
  - Later commits (this date) — `docs/sxgc-backend/FEASIBILITY_AND_PROGRESS.md`
    (full report: feasibility, all Addenda A–L, benchmarks) and this guide.

Everything needed to REBUILD the binary is in the branch except the
sxgc sources themselves (they are pinned by revision and fetched from
the sxgc repository — see step 3).

### 2. Experiment area (local, large; preserved on the cluster)

`/moosefs/salehi/CRISPRapido_sxgc/experiments/sxgc_adapter_001/` contains:

- `source/` — git-archive snapshot of sxgc at `7adbafb3` (pristine).
- `sxlib/` — the Rust C-ABI wrapper. **All sxgc-side changes live in
  `vendorize.py`** (recorded, reproducible): it copies `qlite.rs` +
  `.inc.rs` files into `sxlib/vendored/` and applies exactly 2 visibility
  widenings plus appends the adapter extensions (`extend_all`,
  `Materialized` overlay with per-run cumulative counts, `rank_mat`,
  `extend_all_mat`). The pristine archive is never modified.
- `poc/` — `poc_sxgc.cpp` (C++ PAM DFS over the ABI), `poc_orig.cpp` /
  `poc_orig37_bin` (the Columba prototype reference), `build_sxgc_index.sh`
  (N-substitution exactly matching Columba vanilla `-l 0`, verified
  byte-identical), `sxgc_binding.py`, `run_snapshot_sxgc.py`.
- `fixtures/` — exact-v1 (4 docs, 378 patterns, brute-force oracles),
  n-adjacent-v1 (N-handling), genome2mb.fa (2 Mb synthetic: tandem
  repeats, N tracts, 4 chromosomes).
- `results/` — all validated outputs and indexes:
  - `exact-001/` — first exactness gate (PASS) + the pair of 8.8 KB SXI2
    fixtures.
  - `pam-dfs-00{1..5}` — Python DFS vs independent oracle, 5 parameter
    settings (PASS).
  - `poc-001..004`, `poc-diff-*` — differential vs the REAL Columba
    `poc.cpp` binary (PASS, identical anchors and representatives).
  - `pam-dfs-n001/n002` — N-adjacency results.
  - `poc-nraw*` — N fixture differential (PASS).
  - `nsearch-001/`, `nraw-001/` — N fixture indices (raw and
    Columba-substituted views).
  - `integ-001/002` — binding-builder outputs (002 has the FIXED reverse
    construction — use this one).
  - `genome2mb/` — 2 Mb indexes both backends (sxgc-index pair,
    col/bound-index vanilla).
  - `pocsxgc-*.tsv`, `2mb-*` etc. — benchmark TSVs.
- `xsa-pinned` — built sxgc CLI at the pinned revision (also committed to
  the CRISPRapido branch).
- `libtarget/release/libsxlib.so` — the built wrapper.

The `target/` directories (7.6 GB) are Cargo caches and can be rebuilt;
do NOT delete `source/`, `sxlib/`, `poc/`, `fixtures/`, `results/`,
`vendorize.py`, `xsa-pinned`, `provenance.json`, or the logs.

### 3. To resume development later

1. `git clone -b sxgc-backend-integration https://github.com/FarnazSalehi94/crisprapido` (or fetch the branch into an existing checkout).
2. Read `INTEGRATION.md` (usage + build notes) and
   `docs/sxgc-backend/FEASIBILITY_AND_PROGRESS.md` (what was validated and why).
3. Fetch sxgc at `7adbafb3` (or the then-current revision; if it moved,
   update `provenance.json` and re-run the correctness chain below).
4. Rebuild the toolchain: `cargo +stable` (≥1.85 needed), Guix GCC 13
   loader recipe in `.cargo/config.toml`; build `xsa` per the experiment
   area's `build_xsa.sh`, `sxlib` per `build_sxlib.sh`, `poc_sxgc_bin` per
   `poc/build_poc_sxgc.sh`.
5. Re-run the validation chain (each is fast at fixture scale):
   - `python3 check_exact.py --xsa xsa-pinned --fixture fixtures/exact-v1 --result results/<new> --build` (builds tiny indices + brute-force gate)
   - `python3 test_sxlib.py` (ABI gates)
   - `python3 pam_dfs.py` (DFS vs oracle, all parameter settings via env)
   - `python3 diff_poc_vs_dfs.py results/poc-001/poc.tsv 001` (differential vs real Columba poc.cpp; needs a vanilla Columba build)
   - N fixture: `python3 n_check.py` (+ `n_check_columba_view.py` with the
     substituted view)
   - End-to-end: run CRISPRapido with `--search-backend sxgc` and the
     `pam-anchored` backend on the same reference/guides; outputs must be
     byte-identical.

## Key design facts (for the future implementer)

- Search logic is UNCHANGED from the prototype `poc.cpp`; only the index
  backend differs (Columba FM-index → two sxgc SXI2 containers).
- Strand mapping: plus → forward container; minus → REVERSED-reference
  container; located positions convert via `p = L − (q + span + 3)`.
- N policy: index the SUBSTITUTED text (Columba-compatible), recheck
  against the RAW reference in emit.
- The per-run materialized overlay (256 MiB cap) is what made sxgc fast
  for CRISPR-scale containers; the fallback (superblocks) engages above
  the cap.
- Known limits: ~2.6× slower than Columba vanilla per guide (FFI/emit
  overhead); no Columba RLC comparison yet; no multi-haplotype (pangenome)
  index built or tested; AGC adapter drops sample names (report §7C).

## Why paused

Movi is more mature, has an existing HPRCv2 index, and the pangenome
scale is where sxgc's advantage would have to prove itself anyway.
sxgc remains the backup: this branch and the experiment area preserve
everything needed to resume, including the correctness harness that any
future backend must pass (the differential chain is reusable for Movi).
