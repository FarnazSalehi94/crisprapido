#!/usr/bin/env python3
"""Differential: poc_orig_bin (real Columba vanilla) vs pam_dfs.py (sxgc ABI).

Reads the POC TSV (ignoring Columba's INFO banner lines) and the DFS/oracle
JSON for one parameter setting, and asserts identical anchor sets and
identical representative records.
"""
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
FIELDS = ['start', 'end', 'cigar', 'mm', 'ins', 'del', 'matches', 'pam']


def main():
    poc_tsv = Path(sys.argv[1])
    dfs_tag = sys.argv[2] if len(sys.argv) > 2 else '001'
    lines = [l for l in poc_tsv.read_text().splitlines()
             if l and not l.startswith('[')]
    header, *rows = lines
    assert header.startswith('guide\tcontig'), header
    poc = {}
    for r in (l.split('\t') for l in rows):
        poc[(r[1], r[2], int(r[5]))] = dict(
            start=int(r[3]), end=int(r[4]), pam=r[6], cigar=r[7], mm=int(r[8]),
            ins=int(r[9]), dele=int(r[10]), bulge=int(r[11]), matches=int(r[12]))
    dfs = {tuple(json.loads(k)): v
           for k, v in json.load(open(ROOT / 'results' / f'pam-dfs-{dfs_tag}' / 'dfs_hits.json')).items()}
    missing = sorted(set(dfs) - set(poc))
    extra = sorted(set(poc) - set(dfs))
    diff = []
    for k, v in dfs.items():
        if k not in poc:
            continue
        pv = poc[k]
        for f in FIELDS:
            pvf = pv.get('dele') if f == 'del' else pv.get(f)
            if pvf != v[f]:
                diff.append((k, f, pvf, v[f]))
    report = {'status': 'FAIL' if (missing or extra or diff) else 'PASS',
              'poc_tsv': str(poc_tsv), 'dfs_tag': dfs_tag,
              'poc_anchors': len(poc), 'dfs_anchors': len(dfs),
              'missing': [list(m) for m in missing],
              'extra': [list(e) for e in extra],
              'differing': diff}
    print(json.dumps(report, indent=2))
    out = ROOT / 'results' / f'poc-diff-{dfs_tag}'
    out.mkdir(parents=True, exist_ok=True)
    (out / 'summary.json').write_text(json.dumps(report, indent=2) + '\n')
    return 1 if report['status'] == 'FAIL' else 0


if __name__ == '__main__':
    sys.exit(main())
