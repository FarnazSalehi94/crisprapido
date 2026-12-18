#!/bin/bash
# End-to-end comparison at panel scale: the per-assembly CRISPRapido
# workflow (5 separate Columba-indexed searches, one per haplotype window)
# vs the combined two-phase Movi search over all 5 windows.
# Outputs of both paths are compared for equality (merged per-assembly rows
# vs combined rows).
set -euo pipefail
EXP=/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001
SX=/moosefs/salehi/CRISPRapido_sxgc/experiments/sxgc_adapter_001
OUT=$EXP/results/phase3/e2e
LOG=$EXP/logs
mkdir -p "$OUT"
cd "$EXP"

MM=5; GAP=1; BUL=1; FRAC=0.75; PAM=GG
PANEL=pilot/panel-5.fa

# ---- per-assembly baseline: 5 single-record Columba indexes + searches
for i in 1 2 3 4 5; do
  rec=$OUT/rec$i.fa
  python3 - "$PANEL" "$rec" "$i" <<'PY'
import sys
from pathlib import Path
lines = Path(sys.argv[1]).read_text().splitlines()
recs = []
name = None
for line in lines:
    if line.startswith('>'):
        if name is not None: recs.append((name, buf))
        name = line; buf = []
    elif line.strip(): buf.append(line)
recs.append((name, buf))
i = int(sys.argv[3])
Path(sys.argv[2]).write_text('\n'.join([recs[i-1][0]] + recs[i-1][1]) + '\n')
PY
  idx=$SX/results/phase3-e2e/asm$i
  [ -f "$idx.crispr-binding.json" ] || {
    mkdir -p "$SX/results/phase3-e2e"
    python3 "$SX/poc/index_manifest.py" build \
      --builder /home/salehi/crisprapido-research-workflow-v1/columba-build-v2/columba_build \
      --reference "$rec" --index "$idx" >> "$LOG/e2e-col-build.log" 2>&1
  }
done

# per-assembly searches (sequential, as the workflow would run)
: > "$OUT/perasm-raw.tsv"
t0=$(date +%s.%N)
for i in 1 2 3 4 5; do
  /tmp/run_poc_orig37.sh "$SX/results/phase3-e2e/asm$i" "$OUT/rec$i.fa" \
      /tmp/pilot-guides.fa $MM $GAP $FRAC $PAM $BUL 2>>"$LOG/e2e-perasm.log" \
      | grep -v '^\[' >> "$OUT/perasm-raw.tsv"
done
t1=$(date +%s.%N)
echo "per-assembly wall: $(echo "$t1 - $t0" | bc) s" | tee "$OUT/perasm.wall"

# ---- combined: two-phase Movi over the combined panel (single record set)
t0=$(date +%s.%N)
./poc/poc_movi_win_bin hprc-index/pn5-fwd hprc-index/pn5-rev "$PANEL" \
    /tmp/pilot-guides.fa $MM $GAP $FRAC $PAM $BUL \
    > "$OUT/combined.tsv" 2> "$LOG/e2e-combined.log"
t1=$(date +%s.%N)
echo "combined wall: $(echo "$t1 - $t0" | bc) s (incl load)" | tee "$OUT/combined.wall"
t0=$(date +%s.%N)
POC_WIN_THREADS=24 ./poc/poc_movi_win_bin hprc-index/pn5-fwd hprc-index/pn5-rev \
    "$PANEL" /tmp/pilot-guides.fa $MM $GAP $FRAC $PAM $BUL \
    > "$OUT/combined-t24.tsv" 2> "$LOG/e2e-combined-t24.log"
t1=$(date +%s.%N)
echo "combined 24-thread wall: $(echo "$t1 - $t0" | bc) s (incl load)" | tee "$OUT/combined-t24.wall"

# ---- compare: per-assembly rows merged vs combined rows
python3 - "$OUT" <<'PY'
import sys
from pathlib import Path
out = Path(sys.argv[1])
per = set()
for line in (out / 'perasm-raw.tsv').read_text().splitlines():
    if line.startswith('guide\t') or not line.strip():
        continue
    per.add(line)
comb = {l for l in (out / 'combined.tsv').read_text().splitlines()[1:] if l.strip()}
print('per-assembly rows:', len(per), ' combined rows:', len(comb))
print('IDENTICAL' if per == comb else 'DIFFER: only-per=' + str(len(per - comb)) +
      ' only-comb=' + str(len(comb - per)))
PY
