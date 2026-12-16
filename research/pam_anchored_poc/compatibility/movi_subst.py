#!/usr/bin/env python3
"""Deterministic N-substitution for the Movi backend, identical to the
Columba-vanilla policy the sxgc backend pins: minstd_rand(42) +
uniform_int_distribution<size_t>(0,3) over 'ACGT', libstdc++ semantics
(verified byte-for-byte against a compiled probe in Addendum G of the sxgc
report). Substitutes the concatenated reference in record order.

Usage: movi_subst.py REFERENCE.fa OUT_SUBST.fa OUT_NAMES.txt
Writes the substituted multi-record FASTA (same record order/names) and the
contig-name list. Also prints the substituted corpus to OUT_SUBST.bin? No:
the caller derives the .bin from the FASTA (records without headers).
"""
import sys
from pathlib import Path


def draws(n):
    out = []
    x = 42
    for _ in range(n):
        while True:
            x = (48271 * x) % (2**31 - 1)
            v = x - 1
            if v < 2147483644:
                break
        out.append('ACGT'[v // 536870911])
    return out


def main():
    ref = Path(sys.argv[1])
    out_fa = Path(sys.argv[2])
    out_names = Path(sys.argv[3])
    recs = []
    name = None
    buf = []
    for line in ref.read_text().splitlines():
        if line.startswith('>'):
            if name is not None:
                recs.append((name, ''.join(buf)))
            name = line[1:].split()[0]
            buf = []
        elif line.strip():
            buf.append(''.join(line.split()).upper())
    if name is not None:
        recs.append((name, ''.join(buf)))
    for n, s in recs:
        bad = set(s) - set('ACGTN')
        if bad:
            sys.exit(f'reference must be ACGTN, found {bad!r} in {n}')
    pool = iter(draws(sum(c == 'N' for _, s in recs for c in s)))
    with out_fa.open('w') as f, out_names.open('w') as nf:
        for n, s in recs:
            sub = ''.join(next(pool) if c == 'N' else c for c in s)
            f.write(f'>{n}\n')
            for i in range(0, len(sub), 70):
                f.write(sub[i:i + 70] + '\n')
            nf.write(n + '\n')


if __name__ == '__main__':
    main()
