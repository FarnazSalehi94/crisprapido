#!/usr/bin/env python3
"""Scan HPRCv2 assembly FASTAs and record N-run lists per file.

Output: pilot/nruns/<stem>.nruns.tsv with lines 'start<TAB>length' (0-based,
in the file's concatenated-sequence coordinates).  Used to restore raw Ns
over the distributed index's substituted text at recheck time.
"""
import gzip, sys
from pathlib import Path

pan = Path('/moosefs/pangenomes/HPRCv2')
out = Path('/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001/pilot/nruns')
out.mkdir(parents=True, exist_ok=True)

def scan(path):
    stem = path.name[:-6]
    dst = out / f'{stem}.nruns.tsv'
    if dst.exists():
        return
    pos = 0
    runs = []
    run_start = None
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                if run_start is not None:
                    runs.append((run_start, pos - run_start))
                    run_start = None
                continue
            s = line.strip().upper()
            i = 0
            while i < len(s):
                if s[i] == 'N':
                    if run_start is None:
                        run_start = pos + i
                    j = i
                    while j < len(s) and s[j] == 'N':
                        j += 1
                    if j < len(s):
                        runs.append((run_start, j - i))
                        run_start = None
                    i = j
                else:
                    i += 1
            pos += len(s)
    if run_start is not None:
        runs.append((run_start, pos - run_start))
    with dst.open('w') as f:
        for s, l in runs:
            f.write(f'{s}\t{l}\n')
    print(f'{stem}: {len(runs)} N-runs of {pos} bases', flush=True)

if __name__ == '__main__':
    files = sorted(pan.glob('*.fa.gz'))
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    for p in files[lo:hi]:
        scan(p)
