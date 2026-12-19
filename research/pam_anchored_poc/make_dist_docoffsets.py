#!/usr/bin/env python3
"""Build the distributed-index doc_offsets hypothesis.

The distributed HPRCv2 Movi index contains, per ref.list entry, the record
AND its reverse complement (verified: sum of local lengths = tot_len / 2).
This script emits:
  hprc-index/extracted/ref.fa.doc_offsets  (932 cumulative ends)
  pilot/distmap.json  (entry -> {id, candidates: [local file stems], length})
Candidates are name-matched; content verification (after the SA table is
ready) resolves each entry to one file.
"""
import json, sys
from pathlib import Path

EXP = Path('/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001')
PAN = Path('/moosefs/pangenomes/HPRCv2')

def total_len(stem):
    tot = 0
    for line in (PAN / (stem + '.fa.gz.fai')).read_text().splitlines():
        f = line.split('\t')
        if len(f) >= 2:
            tot += int(f[1])
    return tot

import re
def candidates_for(entry_id):
    # 'hprc-v2/fastas/200001_HG002.pat.fa' -> sample 'HG002', phase 'pat'
    name = entry_id.split('/')[-1][:-3]
    if name.startswith('100000'):
        return ['chm13v2.0_maskedY_rCRS.fa.PanSN']
    if name.startswith('110000'):
        return ['GCA_000001405.15_GRCh38_no_alt_analysis_set.PanSN']
    rest = name.split('_', 1)[1]          # SAMPLE.phase
    sample, phase = rest.split('.')
    pat = re.compile(re.escape(sample) + r'[_./-]', re.IGNORECASE)
    cands = [g.name[:-6] for g in sorted(PAN.glob('*.fa.gz'))
             if pat.match(g.name[:-6])]
    if not cands:
        # sample token embedded differently (e.g. hg002v1.1)
        s = sample.lower()
        cands = [g.name[:-6] for g in sorted(PAN.glob('*.fa.gz'))
                 if g.name[:-6].lower().startswith(s)]
    return cands

def main():
    entries = [l.strip() for l in
               (EXP / 'hprc-index/extracted/ref.list').read_text().splitlines()
               if l.strip()]
    offsets = []
    mapping = []
    acc = 0
    for e in entries:
        cands = candidates_for(e)
        # unresolved length: pick the candidate with the modal length once
        # resolved; for the hypothesis use the FIRST candidate's length and
        # record all candidates for verification
        lens = [total_len(c) for c in cands]
        L = lens[0]
        offsets.append(acc + L)      # fw record
        offsets.append(acc + 2 * L)  # rc record
        acc += 2 * L
        mapping.append({'id': e, 'candidates': cands, 'length': L,
                        'lens': lens})
    (EXP / 'pilot/distmap.json').write_text(json.dumps(mapping, indent=1))
    print(f'entries={len(entries)} candidates total={sum(len(m["candidates"]) for m in mapping)}')
    print('wrote pilot/distmap.json (lengths tentative; boundary discovery finalizes)')

if __name__ == '__main__':
    main()
