#!/bin/bash
# Map the GRCh38 BRCA1 region into HPRCv2 assemblies with minimap2 and
# extract the region windows (2.38 Mb) as plain FASTA records.
# Phase 1: minimap2 -> <assembly>.paf (cached; alignments >= 100 kb block)
# Phase 2: extract_mapall.py (union coverage >= 80%, offset from the longest
#          alignment, samtools faidx extraction from the bgzip assembly)
# Usage: run_map_all.sh [N_ASSEMBLIES]   (0 = all 466)
set -u
EXP=/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001
PAN=/moosefs/pangenomes/HPRCv2
REGION=$EXP/tmp-ref/grch38-brca1-2mb.fa
OUT=$EXP/pilot/mapall
mkdir -p "$OUT"
N=${1:-0}
cd "$PAN"
ls *.fa.gz | head -n $(( N == 0 ? 999999 : N )) > "$OUT/list.txt"
map_one() {
  a=$1
  base=$(basename "$a" .fa.gz)
  paf=$OUT/$base.paf
  [ -s "$paf" ] && return 0
  minimap2 -t 2 -x asm5 -c --secondary=no "$a" "$REGION" 2>"$OUT/$base.mm2.log" \
    | awk -F'\t' '$1!~/^@/ && $10 >= 100000' > "$paf.tmp" && mv "$paf.tmp" "$paf"
}
export -f map_one
export OUT REGION
touch "$OUT/summary.tsv"
cat "$OUT/list.txt" | xargs -P 12 -I{} bash -c 'map_one "$@"' _ {}
python3 "$EXP/extract_mapall.py" "$OUT" >> "$OUT/summary.tsv"
echo "MAPALL-DONE $(grep -c OK "$OUT/summary.tsv") ok, $(grep -cv OK "$OUT/summary.tsv") not-ok" > "$OUT/DONE.txt"
