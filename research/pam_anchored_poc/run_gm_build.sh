#!/bin/bash
# Genome-scale Movi index build (HG00097_hap1, 3.09 Gbp substituted text).
# Usage: run_gm_build.sh fwd|rev
set -e
MB=/moosefs/salehi/CRISPRapido_sxgc/movi/build
EXP=/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001
orient=$1
case $orient in
  fwd) src=$EXP/tmp-gm/subst.fa ;;
  rev) src=$EXP/tmp-gm/subst.rev.fa ;;
  *) echo "orient must be fwd or rev"; exit 1 ;;
esac
idx=$EXP/hprc-index/gm-$orient
mkdir -p "$idx"
# 'fw fw' = forward-only records (no reverse complements), no separators
"$MB/bin/movi-prepare-ref" "$src" "$idx/ref.fa" fw fw > "$idx/prepare.log" 2>&1
"$MB/movi" build --fasta "$idx/ref.fa" --index "$idx" \
    --skip-prepare --type regular-thresholds > "$idx/build.log" 2>&1
"$MB/movi" build-SA --index "$idx" >> "$idx/build.log" 2>&1
touch "$EXP/logs/gm-$orient.done"
