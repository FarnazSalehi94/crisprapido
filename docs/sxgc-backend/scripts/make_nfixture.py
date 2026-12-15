#!/usr/bin/env python3
"""Create the N-adjacency fixture: one contig where Ns sit at and next to
candidate PAM/protospacer positions, plus a clean control contig.

Two parallel views are produced from the SAME source sequences:
  raw/       the sequences exactly as written (N kept)
  transformed/  Columba-style replacement: every non-ACGT base becomes a
             random ACGT letter, generated with a fixed seed so both the
             Columba index build and the sxgc index build receive IDENTICAL
             bytes (random.Random(12345), chr picked with choice('ACGT')).

The brute-force oracle and the sxgc DFS both run on the ORIGINAL (raw)
sequences with N-aware eligibility (matching poc.cpp's emit), while both
indices are built from the transformed bytes. N-column handling is therefore
tested exactly as production would: index sees substituted letters, emit
rechecks the original.
"""
import argparse
import json
import random
from pathlib import Path


def rc(seq):
    return seq.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def positions(text, pattern):
    return [i for i in range(len(text) - len(pattern) + 1)
            if text.startswith(pattern, i)]


GUIDE = 'GAGTCCGAGCAGAAGAAGAA'


def build_contigs():
    """Contigs where N columns adjoin candidate PAMs / protospacers."""
    contigs = []
    # C1: guide + PAM where the PAM's N-base is N, and flanks around it too.
    #   positions:      0..19 guide(=target), 20 N  <- PAM position 0
    #                   21 G, 22 G                  <- strict NGG ok (N=N-base)
    #                   23..26 NNNN afterwards
    contigs.append(('NinPAM_first', 'T' * 8 + GUIDE + 'NGGNNNN' + 'ACGT' * 4))
    # C2: protospacer contains an N at alignment position 7; PAM clean.
    contigs.append(('NinProtospacer_mid', 'ACGT' * 2 + GUIDE[:7] + 'N' + GUIDE[8:] + 'AGG' + 'TTTT' * 3))
    # C3: PAM base 2 is N (breaks strict NGG): guide+ 'GNNG' — must be rejected.
    contigs.append(('NbreaksPAM', 'CC' * 3 + GUIDE + 'GNG' + 'ACGTA'))
    # C4: minus-strand N-in-PAM: reverse-complement of C1's pattern shape.
    plus = 'G' * 6 + 'ACGT' * 3 + 'CCA' + 'NN' + GUIDE + 'TTTT' * 2
    # On the minus strand, reading right-to-left: GUIDE..., then PAM region
    # 'CCA'+... with its first base N. Place Ns so minus PAM start hits them.
    contigs.append(('NinPAM_minus', plus))
    # C5: clean control — no N anywhere.
    contigs.append(('clean_control', 'AG' * 5 + GUIDE + 'TGG' + 'CC' * 6))
    return contigs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    contigs = build_contigs()
    rng = random.Random(12345)

    def transform(seq):
        return ''.join(c if c in 'ACGT' else rng.choice('ACGT') for c in seq)

    args.output.mkdir(parents=True, exist_ok=False)
    record = {'guide': GUIDE, 'seed': 12345,
              'description': 'N-adjacency: index sees transformed bytes, '
                             'oracle/emit use raw sequences',
              'orientations': {}}
    forward_raw = ''.join(seq for _, seq in contigs)
    transformed = [(name, transform(seq)) for name, seq in contigs]
    assert all(len(a) == len(b) for (a, _), (b, _) in zip(contigs, transformed))
    # transform never invents N and only replaces N
    for (name, raw), (_, tr) in zip(contigs, transformed):
        assert all(t in 'ACGT' for t in tr)
        assert all(t == r or r == 'N' for t, r in zip(tr, raw))
    for orientation in ['forward', 'reverse']:
        if orientation == 'forward':
            raw_docs, tr_docs = contigs, transformed
        else:
            raw_docs = [(n, s[::-1]) for n, s in contigs[::-1]]
            tr_docs = [(n, s[::-1]) for n, s in transformed[::-1]]
        root = args.output / orientation
        for view, docs in [('raw', raw_docs), ('transformed', tr_docs)]:
            droot = root / view
            (droot / 'docs').mkdir(parents=True)
            corpus = ''.join(s for _, s in docs)
            metas = []
            offset = 0
            for ordinal, (name, seq) in enumerate(docs):
                fn = f'{ordinal:03d}__{name}.dna'
                (droot / 'docs' / fn).write_bytes(seq.encode('ascii'))
                metas.append({'doc_id': ordinal, 'name': name, 'filename': fn,
                              'start': offset, 'length': len(seq)})
                offset += len(seq)
            (droot / 'corpus.bin').write_bytes(corpus.encode('ascii'))
            record['orientations'].setdefault(orientation, {})[view] = {
                'length': len(corpus),
                'sha256': __import__('hashlib').sha256(corpus.encode()).hexdigest(),
                'documents': metas}
    # patterns for the exact-search gate (transformed view is what both
    # indices contain; the search gate runs on transformed bytes)
    patterns = set()
    for _, seq in transformed:
        for size in (4, 8, 12, 20, 23):
            for start in (0, 5, max(0, len(seq) - size)):
                patterns.add(seq[start:start + size])
    patterns = sorted(patterns)
    record['patterns'] = patterns
    tr_forward = ''.join(s for _, s in transformed)
    raw_by_name = dict(contigs)
    bf = {}
    for mode in ('cross_document', 'within_document'):
        per = []
        for p in patterns:
            if mode == 'cross_document':
                hits = positions(tr_forward, p)
            else:
                hits = []
                for m in record['orientations']['forward']['transformed']['documents']:
                    seq = tr_forward[m['start']:m['start'] + m['length']]
                    hits.extend(m['start'] + i for i in positions(seq, p))
            per.append(sorted(hits))
        bf[mode] = per
    record['brute_force'] = bf
    # N facts for the report: where raw Ns are, and per contig
    record['raw_N_counts'] = {n: s.count('N') for n, s in contigs}
    (args.output / 'manifest.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps({'output': str(args.output), 'bytes': len(forward_raw),
                      'contigs': len(contigs),
                      'N_counts': record['raw_N_counts']}))


if __name__ == '__main__':
    main()
