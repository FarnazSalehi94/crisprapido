#!/usr/bin/env python3
"""Movi-backend index binding verifier.

A movi binding consists of (prefix = e.g. panel-index):
  <prefix>.crispr-movi-binding.json   manifest: format, reference sha256,
                                      corpus bytes, component sha256 map
  <prefix>.movifw.tar                 forward index directory, tarred
  <prefix>.movirev.tar                reversed-corpus index directory, tarred
  <prefix>.movi-subst.bin             the substituted corpus bytes the two
                                      indexes were built from

verify(reference, prefix) checks the manifest format, the reference digest,
every component digest, and that the substituted corpus is a deterministic
N-substitution of the reference (same length, ACGT-only, equal to the
reference at every non-N position) -- the same policy the sxgc backend pins.
"""
import hashlib
import json
from pathlib import Path

FORMAT = 'crispr-movi-index-binding-v1'
COMPONENTS = ('movifw.tar', 'movirev.tar', 'movi-subst.bin')


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def component_paths(prefix):
    return {name: Path(str(prefix) + '.' + name) for name in COMPONENTS}


def verify(reference, prefix):
    prefix = Path(prefix).resolve()
    reference = Path(reference).resolve()
    manifest = Path(str(prefix) + '.crispr-movi-binding.json')
    if not manifest.is_file():
        raise ValueError('movi index binding manifest missing; build a bound index first')
    data = json.loads(manifest.read_text())
    if data.get('format') != FORMAT:
        raise ValueError('unsupported movi binding manifest format')
    if digest(reference) != data['reference_sha256']:
        raise ValueError('reference FASTA does not match the movi index binding')
    paths = component_paths(prefix)
    for name, sha in data['components_sha256'].items():
        if digest(paths[name]) != sha:
            raise ValueError(f'movi index component does not match binding: {name}')
    # The substituted corpus must be a deterministic substitution of the
    # reference: same length, ACGT-only, equal at every non-N position.
    corpus = paths['movi-subst.bin'].read_bytes()
    if len(corpus) != data['corpus_bytes']:
        raise ValueError('corpus length changed since binding')
    seqs = []
    name = None
    buf = []
    with reference.open() as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    seqs.append(''.join(buf))
                name = line[1:].split()[0]
                buf = []
            elif line.strip():
                buf.append(''.join(line.split()).upper())
    if name is not None:
        seqs.append(''.join(buf))
    concat = ''.join(seqs).encode('ascii')
    if len(concat) != len(corpus):
        raise ValueError('corpus length != reference sequence length')
    for a, b in zip(concat, corpus):
        ba = a
        bb = chr(b)
        if ba in b'ACGT':
            if bb != chr(ba):
                raise ValueError('corpus differs from the reference at a non-N position')
        elif ba == ord('N'):
            if bb not in 'ACGT':
                raise ValueError('N substitution produced a non-ACGT base')
        else:
            raise ValueError('reference contains a character other than ACGTN')
    return data


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument('command', choices=['verify'])
    p.add_argument('--reference', required=True)
    p.add_argument('--index', required=True)
    a = p.parse_args()
    verify(a.reference, a.index)
    print('movi index binding verified')
