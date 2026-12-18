#!/bin/bash
# Phase 3 scaling driver: combined region-panel indexes for N haplotypes.
# For each N: build fw+rev Movi indexes + a vanilla Columba index over the
# SAME combined FASTA; run the three-way comparison (Columba poc_orig37 /
# Movi DFS poc_movi / two-phase poc_movi_win) at 4/1/1 and 5/1/1, plus
# thread scaling (1/4/8/16/24) for the two-phase backend.
# Usage: run_phase3_scaling.sh N [N ...]
set -u
EXP=/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001
SX=/moosefs/salehi/CRISPRapido_sxgc/experiments/sxgc_adapter_001
MB=/moosefs/salehi/CRISPRapido_sxgc/movi/build
MAP=$EXP/pilot/mapall
OUT=$EXP/results/phase3
LOG=$EXP/logs
mkdir -p "$OUT" "$LOG"
cd "$EXP"

compose_panel() {   # N -> pilot/panel-N.fa
  local n=$1
  local dst=pilot/panel-$n.fa
  [ -s "$dst" ] && return 0
  python3 - "$n" "$dst" <<'PY'
import sys
from pathlib import Path
n = int(sys.argv[1]); dst = Path(sys.argv[2])
regdir = Path('pilot/mapall')
files = sorted(regdir.glob('*.region.fa'))
if len(files) < n:  # 464 available (2 MT-only pseudo-assemblies excluded)
    sys.exit(f'only {len(files)} mapped regions, need {n}')
with dst.open('w') as f:
    for p in files[:n]:
        for line in p.read_text().splitlines():
            f.write(line + '\n')
print(f'{dst}: {n} records')
PY
}

build_movi_panel() {  # N
  local n=$1
  mkdir -p "tmp-pn$n"
  for orient in fwd rev; do
    local idx=hprc-index/pn$n-$orient
    [ -f "$idx/index.movi" ] && [ -f "$idx/ssa.movi" ] && return 0
    rm -rf "$idx"; mkdir -p "$idx"
    local src
    if [ "$orient" = fwd ]; then
      [ -s tmp-pn$n/subst.fa ] || python3 make_movi_ref.py pilot/panel-$n.fa tmp-pn$n/subst.fa
      src=tmp-pn$n/subst.fa
    else
      [ -s tmp-pn$n/subst.rev.fa ] || python3 make_movi_ref.py --reverse pilot/panel-$n.fa tmp-pn$n/subst.rev.fa
      src=tmp-pn$n/subst.rev.fa
    fi
    $MB/bin/movi-prepare-ref "$src" "$idx/ref.fa" fw fw > "$idx/prepare.log" 2>&1
    $MB/movi build --fasta "$idx/ref.fa" --index "$idx" \
        --skip-prepare --type regular-thresholds > "$idx/build.log" 2>&1
    $MB/movi build-SA --index "$idx" >> "$idx/build.log" 2>&1
  done
}

build_col_panel() {   # N: vanilla Columba index over the same combined FASTA
  local n=$1
  local idx=$SX/results/phase3-col/panel-$n
  [ -f "$idx.crispr-binding.json" ] && return 0
  mkdir -p "$SX/results/phase3-col"
  python3 "$SX/poc/index_manifest.py" build \
    --builder /home/salehi/crisprapido-research-workflow-v1/columba-build-v2/columba_build \
    --reference "$EXP/pilot/panel-$n.fa" --index "$idx" >> "$LOG/col-pn$n.log" 2>&1
}

run_cfg() {  # N mm gap bulges
  local n=$1 mm=$2 gap=$3 bul=$4
  local tag=$n-$mm-$gap-$bul
  # Movi DFS (1 thread)
  [ -s "$OUT/dfs-$tag.tsv" ] || \
    POC_MOVI_QUIET=1 ./poc/poc_movi_bin hprc-index/pn$n-fwd hprc-index/pn$n-rev \
      pilot/panel-$n.fa /tmp/pilot-guides.fa $mm $gap 0.75 GG $bul \
      > "$OUT/dfs-$tag.tsv" 2> "$LOG/dfs-$tag.log"
  # two-phase (1 thread)
  [ -s "$OUT/win-$tag-t1.tsv" ] || \
    POC_WIN_QUIET=1 ./poc/poc_movi_win_bin hprc-index/pn$n-fwd hprc-index/pn$n-rev \
      pilot/panel-$n.fa /tmp/pilot-guides.fa $mm $gap 0.75 GG $bul \
      > "$OUT/win-$tag-t1.tsv" 2> "$LOG/win-$tag-t1.log"
  # two-phase thread scaling
  for t in 4 8 16 24; do
    [ -s "$OUT/win-$tag-t$t.tsv" ] || \
      POC_WIN_THREADS=$t POC_WIN_QUIET=1 ./poc/poc_movi_win_bin \
        hprc-index/pn$n-fwd hprc-index/pn$n-rev pilot/panel-$n.fa \
        /tmp/pilot-guides.fa $mm $gap 0.75 GG $bul \
        > "$OUT/win-$tag-t$t.tsv" 2> "$LOG/win-$tag-t$t.log"
  done
  # Columba
  [ -s "$OUT/col-$tag.tsv" ] || \
    { /tmp/run_poc_orig37.sh "$SX/results/phase3-col/panel-$n" \
      "$EXP/pilot/panel-$n.fa" /tmp/pilot-guides.fa $mm $gap 0.75 GG $bul \
      2> "$LOG/col-$tag.log" | grep -v '^\[' > "$OUT/col-$tag.tsv"; }
  # differential report
  python3 - "$tag" "$OUT" <<'PY'
import sys, re
from pathlib import Path
tag, out = sys.argv[1], Path(sys.argv[2])
def stats(p):
    if not Path(p).exists(): return None
    rows = Path(p).read_text().splitlines()
    body = [r for r in rows if r.count('\t') == 13 and not r.startswith('guide\t')
            and not r.startswith('[')]
    return len(body), body
def logstat(p, key):
    if not Path(p).exists(): return None
    m = re.search(key + r'=([0-9.]+)', Path(p).read_text())
    return float(m.group(1)) if m else None
res = {}
for name, pat in [('dfs','dfs'), ('win1','win'), ('col','col')]:
    if name == 'win1':
        s = stats(out / f'win-{tag}-t1.tsv')
    else:
        s = stats(out / f'{pat}-{tag}.tsv')
    res[name] = s
ok = (res['dfs'] and res['win1'] and res['col']
      and res['dfs'][1] == res['win1'][1] == res['col'][1])
import re as _re
def wall(name):
    pp = out / f'{name}-{tag}.log'
    if not pp.exists(): return None
    m = _re.findall(r'search_wall_seconds=([0-9.]+)', pp.read_text())
    return m[-1] if m else None
print(f'{tag}: rows dfs={res["dfs"][0] if res["dfs"] else "?"} '
      f'win={res["win1"][0] if res["win1"] else "?"} '
      f'col={res["col"][0] if res["col"] else "?"} '
      f'identical={"YES" if ok else "NO"} '
      f'walls: dfs={wall("dfs")} win1={wall("win")} col={wall("col")}',
      flush=True)
PY
}

for n in "$@"; do
  echo "=== panel N=$n ==="
  compose_panel "$n" || continue
  build_movi_panel "$n"
  build_col_panel "$n"
  run_cfg "$n" 4 1 1
  run_cfg "$n" 5 1 1
done
echo PHASE3-SCALING-DONE
