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
