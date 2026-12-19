#!/usr/bin/env python3
"""Discover/verify the distributed index's record boundaries and file mapping.

Reads the substituted-text dump (fw/rc interleaved per ref.list entry) and,
for each ref.list entry in order, identifies:
  - which local assembly file the entry is,
  - the entry's true length L (fw record length),
by matching the rc record's HEAD (revcomp of the fw record's TAIL) inside the
dump.  N positions in the file sequence are wildcards (the dump holds the
authors' substituted bytes there).

Outputs: pilot/distmap-resolved.json (entry -> file, length, rc_start),
plus a diagnostic report.  Run AFTER POC_WIN_SA_TEXT completes.
"""
import json, sys
from pathlib import Path

EXP = Path('/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001')
PAN = Path('/moosefs/pangenomes/HPRCv2')
DUMP = EXP / 'hprc-index/extracted/subst.dump'
COMP = bytes.maketrans('ACGTNacgtn', 'TGCANtgcan')

def rc(b):
    return b.translate(COMP)[::-1]

def file_seq_tail(stem, nbytes, up_to=None):
    """Last nbytes bases of the file's concatenated sequence, uppercased
    (via samtools faidx on the whole-contig range... instead: stream the
    bgzip and keep a rolling tail)."""
    import gzip
    keep = bytearray()
    with gzip.open(PAN / f'{stem}.fa.gz', 'rt') as f:
        for line in f:
            if line.startswith('>'):
                continue
            keep += line.strip().upper().encode()
            if len(keep) > nbytes + 65536:
                del keep[:len(keep) - (nbytes + 65536)]
    return bytes(keep[-nbytes:])

def needle_of(block, nlen=30):
    """First nlen consecutive non-N bases of block (as bytes)."""
    i = 0
    while i + nlen <= len(block):
        window = block[i:i + nlen]
        if b'N' not in window:
            return window
        i += 1
    return None

def main():
    mapping = json.loads((EXP / 'pilot/distmap.json').read_text())
    f = open(DUMP, 'rb')
    size = DUMP.stat().st_size

    base = 0            # cumulative fw+rc bytes consumed so far
    resolved = []
    report = []
    for k, m in enumerate(mapping):
        entry_id = m['id']
        cands = m['candidates']
        found = None
        for stem in cands:
            tail = file_seq_tail(stem, 4096)
            if not tail:
                continue
            rc_head = rc(tail)          # what the rc record starts with
            needle = needle_of(rc_head)
            if needle is None:
                continue
            # search around the hypothesized rc start
            guess = base + m['lens'][cands.index(stem)] if stem in cands else base
            # candidate index in lens
            ci = cands.index(stem)
            guess = base + m['lens'][ci]
            SLACK = 4_000_000
            lo = max(0, guess - SLACK)
            f.seek(lo)
            window = f.read(2 * SLACK + 8192)
            pos = window.find(needle)
            if pos < 0:
                continue
            # verify the full rc head with N-wildcards
            abs_pos = lo + pos
            blk = window[pos:pos + 4096]
            ok = all(c == ord('N') or blk[j] == c or blk[j] == ord('N')
                     for j, c in enumerate(rc_head))
            if not ok:
                continue
            L = abs_pos - base
            found = {'entry': k, 'id': entry_id, 'file': stem,
                     'length': L, 'rc_start': abs_pos}
            break
        if found is None:
            report.append(f'ENTRY {k} ({entry_id}): UNRESOLVED at base={base}')
            print(report[-1], flush=True)
            # cannot continue reliably without this length; stop
            break
        resolved.append(found)
        base = found['rc_start'] + found['length']
        if k % 20 == 0:
            print(f'entry {k}: {found["file"]} L={found["length"]} base={base}',
                  flush=True)
    (EXP / 'pilot/distmap-resolved.json').write_text(json.dumps(resolved, indent=1))
    print(f'resolved {len(resolved)}/{len(mapping)} entries; total={base}')

if __name__ == '__main__':
    main()
