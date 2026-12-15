#!/usr/bin/env python3
"""Create new, tiny raw-byte fixtures; never reads or changes production inputs."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path


def rc(seq):
    return seq.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def positions(text, pattern):
    return [i for i in range(len(text) - len(pattern) + 1)
            if text.startswith(pattern, i)]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    guide = 'GAGTCCGAGCAGAAGAAGAA'
    target = guide + 'AGG'
    # Both biological orientations, repeated haplotypes, a variant, an N,
    # terminal motifs, and deliberately possible cross-document matches.
    repeated = ('ACGT' * 8 + target + 'TTAC' * 5 + rc(target)
                + 'CGTA' * 5 + 'AAAACCCCGGGG')
    documents = [
        ('sampleA_hap1_chr1', repeated),
        ('sampleB_hap1_chr1', repeated),
        ('sampleC_hap1_chr1', 'TTTTAAAACCCC' + repeated.replace(guide, 'T' + guide[1:], 1)),
        ('sampleD_hap2_chr2', 'GGG' + 'ACGT' * 6 + 'NNACGTNN' + guide[:9]
         + guide[10:] + 'TGG' + 'TTTTCCCCAAAAGGGG'),
    ]
    assert sum(len(seq) for _, seq in documents) < 65536
    args.output.mkdir(parents=True, exist_ok=False)
    record = {'guide': guide, 'description': 'Exact-navigation fixtures, not an approximate-search benchmark',
              'orientations': {}}
    forward = ''.join(seq for _, seq in documents)
    for orientation, docs in [('forward', documents),
                              ('reverse', [(name, seq[::-1]) for name, seq in documents[::-1]])]:
        root = args.output / orientation
        (root / 'docs').mkdir(parents=True)
        corpus = ''.join(seq for _, seq in docs)
        if orientation == 'reverse':
            assert corpus == forward[::-1]
        metadata = []
        offset = 0
        for ordinal, (name, seq) in enumerate(docs):
            filename = f'{ordinal:03d}__{name}.dna'
            (root / 'docs' / filename).write_bytes(seq.encode('ascii'))
            metadata.append({'doc_id': ordinal, 'name': name, 'filename': filename,
                             'start': offset, 'length': len(seq)})
            offset += len(seq)
        (root / 'corpus.bin').write_bytes(corpus.encode('ascii'))
        record['orientations'][orientation] = {
            'length': len(corpus), 'sha256': hashlib.sha256(corpus.encode()).hexdigest(),
            'documents': metadata,
        }
    patterns = {''.join(p) for k in range(1, 5) for p in itertools.product('ACGT', repeat=k)}
    patterns.update([guide, target, rc(target), 'NN', 'NACGTN', 'GGGGTTTT',
                     'T' * 32, 'A' * 32, 'ACGT' * 10])
    for _, seq in documents:
        for size in [5, 11, 20, 23]:
            for start in [0, 7, max(0, len(seq) - size)]:
                patterns.add(seq[start:start + size])
    patterns = sorted(patterns)
    record['patterns'] = patterns
    for orientation in ['forward', 'reverse']:
        pats = patterns if orientation == 'forward' else [p[::-1] for p in patterns]
        (args.output / orientation / 'patterns.txt').write_text('\n'.join(pats) + '\n')
    record['brute_force'] = {}
    for mode in ['within_document', 'cross_document']:
        expected = []
        for pattern in patterns:
            if mode == 'cross_document':
                hits = positions(forward, pattern)
            else:
                hits = []
                for doc, (_, seq) in zip(record['orientations']['forward']['documents'], documents):
                    hits.extend(doc['start'] + i for i in positions(seq, pattern))
            expected.append(hits)
        record['brute_force'][mode] = expected
    (args.output / 'manifest.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps({'output': str(args.output), 'bytes_per_orientation': len(forward),
                      'documents': len(documents), 'patterns': len(patterns)}))


if __name__ == '__main__':
    main()
