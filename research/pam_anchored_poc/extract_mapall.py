#!/usr/bin/env python3
"""Extract BRCA1 ±1 Mb windows from cached minimap2 PAFs.

For each <assembly>.paf in the mapall dir:
  - union of query-interval coverage per target contig (alignments >= 100 kb)
  - best contig = max union coverage; require >= 80% of the 2.38 Mb query
  - offset anchor = that contig's longest alignment: query [qs,qe) aligns to
    target [ts,te) with strand s.  The full query window [0,qlen) projects to
    target [off, off+qlen): '+' -> off = ts - qs; '-' -> off = ts + (qlen - qe)
  - extract with samtools faidx from the bgzip assembly (random access),
    write <assembly>.region.fa with the assembly name as record name.
Appends OK/UNMAPPED/LOWCOV/EDGE lines to summary.
"""
import subprocess, sys
from pathlib import Path

out = Path(sys.argv[1])
pan = Path('/moosefs/pangenomes/HPRCv2')
for paf in sorted(out.glob('*.paf')):
    base = paf.name[:-4]
    dst = out / f'{base}.region.fa'
    if dst.exists():
        continue
    per = {}
    for line in paf.read_text().splitlines():
        f = line.split('\t')
        if len(f) < 12:
            continue
        qlen = int(f[1]); qs, qe = int(f[2]), int(f[3])
        strand = f[4]; ctg = f[5]; tlen = int(f[6])
        ts, te = int(f[7]), int(f[8]); blen = int(f[10])
        per.setdefault(ctg, {'ivs': [], 'tlen': tlen, 'best': None})
        per[ctg]['ivs'].append((qs, qe))
        b = per[ctg]['best']
        if b is None or blen > b[0]:
            per[ctg]['best'] = (blen, qs, qe, strand, ts, te)
    if not per:
        print(f'{base}\tUNMAPPED', flush=True)
        continue
    best_ctg, best_cov = None, -1
    for ctg, d in per.items():
        ivs = sorted(d['ivs'])
        merged = []
        for s, e in ivs:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        tot = sum(e - s for s, e in merged)
        qlen = max(e for _, e in ivs)  # PAF col2; use per-alignment qlen
        qlen = int(paf.read_text().splitlines()[0].split('\t')[1])
        cov = tot * 100 // qlen
        if cov > best_cov:
            best_ctg, best_cov = ctg, cov
    d = per[best_ctg]
    if best_cov < 80:
        print(f'{base}\tLOWCOV\t{best_cov}', flush=True)
        continue
    blen, qs, qe, strand, ts, te = d['best']
    qlen = int(paf.read_text().splitlines()[0].split('\t')[1])
    off = (ts - qs) if strand == '+' else (ts + qlen - qe)
    tlen = d['tlen']
    if off < 0 or off + qlen > tlen:
        print(f'{base}\tEDGE', flush=True)
        continue
    region = f'{best_ctg}:{off + 1}-{off + qlen}'
    r = subprocess.run(['samtools', 'faidx', str(pan / f'{base}.fa.gz'), region],
                       capture_output=True, text=True)
    if r.returncode != 0:
        print(f'{base}\tFAIDX-FAIL\t{r.stderr[:80]}', flush=True)
        continue
    lines = r.stdout.splitlines()
    seq = ''.join(l.strip() for l in lines[1:]).upper()
    dst.write_text(f'>{base}\n{seq}\n')
    print(f'{base}\tOK\t{best_ctg}\t{off}\t{strand}\t{best_cov}', flush=True)
