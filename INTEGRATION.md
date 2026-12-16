# sxgc backend integration (branch sxgc-backend-integration)

## What this adds

`--search-backend sxgc` — the PAM-anchored search driven by an sxgc
compressed index (SXI2 pair: forward + reversed reference) instead of a
Columba vanilla index. Search logic, bulge/PAM rules, representative
selection, CFD scoring and reporting are UNCHANGED.

## Usage

1. Build the index once per reference (any directory; PREFIX is chosen by you):

   SXGC_INDEX_PREFIX=/path/to/myindex \
   python3 experiments/sxgc_adapter_001/poc/sxgc_binding.py build \
     --builder experiments/sxgc_adapter_001/poc/build_sxgc_index.sh \
     --reference reference.fa \
     --index /path/to/myindex

   This produces myindex.forward.sxi2, myindex.reverse.sxi2,
   myindex.corpus.subst.bin and myindex.crispr-sxgc-binding.json.
   The substitution of reference Ns matches Columba vanilla -l 0 exactly.

2. Run the tool (note: --columba-index carries the sxgc prefix):

   CRISPR_SXGC_PYTHON=/abs/path/to/python3 \
   ./target/release/crisprapido \
     --reference reference.fa \
     --guides guides.fa \
     --search-backend sxgc \
     --pam-search-bin research/pam_anchored_poc/poc_sxgc_bin \
     --columba-index /path/to/myindex \
     -f 0.75 -b 1 -z 2

3. Differential check against the current backend (same limits):

   CRISPR_PAM_PYTHON=/abs/path/to/python3 \
   ./target/release/crisprapido --search-backend pam-anchored \
     --pam-search-bin <poc_orig_bin> --columba-index <vanilla-prefix> ...

## Host build notes (this machine)

- Rust default 1.70 is too old; use `cargo +stable` with RUSTC pointing at
  the Guix-loader wrapper (/tmp/rustc-guix recipe in the experiment area).
- `.cargo/config.toml` pins the Guix linker/loader for this tree.
- WFA2LIB_PATH must point at an existing WFA2 build
  (e.g. /home/salehi/crisprapido-research-workflow-v1/wfa).
- poc_sxgc_bin needs LD_LIBRARY_PATH with the Guix libstdc++/libc dirs when
  run directly; the runner inherits it.

## Validation on this branch

- Single guide end-to-end: PAF identical to the pam-anchored backend.
- 3-guide batch: PAF identical (20 rows each).
- Search core: differential vs the real Columba poc.cpp binary PASS on
  4 parameter settings + N-adjacency fixture (see first_report.md).

## Movi backend (--search-backend movi)

Third experimental backend (branch movi-backend-integration): the PAM-anchored
DFS over a pair of Movi 2.0.0 move-structure indexes (forward + per-record
reversed substituted corpus), built by
`research/pam_anchored_poc/integration/build_movi_index.sh`:

    bash research/pam_anchored_poc/integration/build_movi_index.sh REF.fa PREFIX [MOVI_BUILD_DIR]

produces `PREFIX.movi-subst.bin`, `PREFIX.movifw.tar`, `PREFIX.movirev.tar`,
`PREFIX.crispr-movi-binding.json`. The N-substitution policy is identical to
the sxgc backend (minstd_rand(42); verified byte-identical). The runner
(`run_snapshot_movi.py`) verifies the binding before AND after the search,
unpacks the two indexes read-only into a private snapshot, and appends
target/length columns exactly like the other runners.

The search binary is `poc_movi_bin` (experiments/movi_adapter_001 build; copy
committed as research/pam_anchored_poc/poc_movi_bin). Runtime env:
CRISPR_MOVI_PYTHON must point to the runner interpreter (build-time).

Validated: tiny fixture, N-adjacency fixture, 2 Mb single guide (DFS states
exactly equal to the sxgc and Columba paths), 2 Mb 96-guide batch (POC TSVs
byte-identical to poc_sxgc; end-to-end PAF byte-identical between the sxgc
and movi backends). See experiments/movi_adapter_001/README.md.
