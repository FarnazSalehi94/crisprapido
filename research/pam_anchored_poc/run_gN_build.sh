#!/bin/bash
# Full-genome combined index for N haplotype FASTAs (cat'ed raw FASTA given).
# Usage: run_gN_build.sh RAW_FASTA TAG
#   builds hprc-index/g{TAG}-fwd and -rev (regular-thresholds + ssa rate 100)
set -e
MB=/moosefs/salehi/CRISPRapido_sxgc/movi/build
EXP=/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001
raw=$1
tag=$2
cd $EXP
python3 make_movi_ref.py "$raw" tmp-g$tag/subst.fa >> logs/g$tag-subst.log 2>&1
python3 make_movi_ref.py --reverse "$raw" tmp-g$tag/subst.rev.fa >> logs/g$tag-subst.log 2>&1
for orient in fwd rev; do
  idx=hprc-index/g$tag-$orient
  mkdir -p "$idx"
  if [ "$orient" = fwd ]; then src=tmp-g$tag/subst.fa; else src=tmp-g$tag/subst.rev.fa; fi
  $MB/bin/movi-prepare-ref "$src" "$idx/ref.fa" fw fw > "$idx/prepare.log" 2>&1
  $MB/movi build --fasta "$idx/ref.fa" --index "$idx" \
      --skip-prepare --type regular-thresholds > "$idx/build.log" 2>&1
  $MB/movi build-SA --index "$idx" >> "$idx/build.log" 2>&1
  touch "logs/g$tag-$orient.done"
done
touch "logs/g$tag.done"
