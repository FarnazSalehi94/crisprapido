#!/usr/bin/env python3
"""Create and verify a build-time reference/index binding for sxgc backend runs.

Mirrors research/pam_anchored_poc/compatibility/index_manifest.py, but for the
sxgc backend: the index is a PAIR of SXI2 containers (forward and reversed
reference) plus the substituted corpus text that both were built from.

  bind_build_raw --builder <make_columba_index.sh> --reference raw.fa --index PREFIX
      Runs the builder (which must produce PREFIX.forward.sxi2,
      PREFIX.reverse.sxi2 from the reference's SUBSTITUTED text), then records
      the binding: reference sha, both container shas, corpus sha.

  verify --reference raw.fa --index PREFIX
      Re-hashes everything and refuses any mismatch.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

COMPONENTS = ('forward.sxi2', 'reverse.sxi2', 'corpus.subst.bin')
FORMAT = 'crispr-sxgc-index-binding-v1'


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def component_paths(prefix):
    return {s: Path(str(prefix) + '.' + s) for s in COMPONENTS}


def check_container(path):
    """Minimal SXI2 v10 sanity: magic + version + declared length == file."""
    with open(path, 'rb') as f:
        head = f.read(64)
    if len(head) < 64 or head[:4] != b'SXI2':
        raise ValueError(f'{path}: not an SXI2 container')
    version = int.from_bytes(head[4:8], 'little')
    if version != 10:
        raise ValueError(f'{path}: unsupported SXI2 version {version}')
    declared = int.from_bytes(head[40:48], 'little')
    actual = os.path.getsize(path)
    if declared != actual:
        raise ValueError(f'{path}: header length {declared} != file length {actual}')


def verify(reference, prefix):
    prefix = Path(prefix).resolve()
    reference = Path(reference).resolve()
    manifest = Path(str(prefix) + '.crispr-sxgc-binding.json')
    if not manifest.is_file():
        raise ValueError('sxgc index binding manifest missing; build a bound index first')
    data = json.loads(manifest.read_text())
    if data.get('format') != FORMAT:
        raise ValueError('unsupported sxgc binding manifest format')
    if digest(reference) != data['reference_sha256']:
        raise ValueError('reference FASTA does not match the sxgc index binding')
    paths = component_paths(prefix)
    for name, sha in data['components_sha256'].items():
        if digest(paths[name]) != sha:
            raise ValueError(f'sxgc index component does not match binding: {name}')
    # The corpus bytes the containers were built from must be a deterministic
    # substitution of the reference: same length, ACGT-only, and equal to the
    # reference at every non-N position.
    corpus = paths['corpus.subst.bin'].read_bytes()
    if len(corpus) != data['corpus_bytes']:
        raise ValueError('corpus length changed since binding')
    ref_seq = {}
    name = None
    with reference.open() as source:
        for line in source:
            if line.startswith('>'):
                name = line[1:].split()[0]
                if name in ref_seq:
                    raise ValueError('duplicate reference record')
                ref_seq[name] = []
            elif name is not None:
                ref_seq[name].append(''.join(line.split()).upper())
    ref_concat = ''.join(''.join(v) for v in ref_seq.values())
    if len(ref_concat) != len(corpus):
        raise ValueError('corpus/reference length mismatch')
    for r, c in zip(ref_concat, corpus.decode('ascii')):
        if r != 'N' and r != c:
            raise ValueError('corpus differs from the reference at a resolved base')
        if c not in 'ACGT':
            raise ValueError('corpus contains a non-ACGT byte')
    return data


def bind_build(builder, reference, prefix):
    reference = Path(reference).resolve()
    prefix = Path(prefix).resolve()
    if Path(str(prefix) + '.crispr-sxgc-binding.json').exists() or any(
            p.exists() for p in component_paths(prefix).values()):
        raise ValueError('sxgc index prefix already exists; choose a fresh prefix')
    before = digest(reference)
    env = dict(os.environ, SXGC_INDEX_PREFIX=str(prefix))
    subprocess.run([builder, str(reference)], check=True, env=env)
    if digest(reference) != before:
        raise ValueError('reference changed while building the index')
    paths = component_paths(prefix)
    missing = [n for n, p in paths.items() if not p.exists()]
    if missing:
        raise ValueError(f'builder did not produce: {", ".join(missing)}')
    for name, p in paths.items():
        if name.endswith('.sxi2'):
            check_container(p)
    corpus = paths['corpus.subst.bin'].read_bytes()
    data = {'format': FORMAT,
            'reference_sha256': before,
            'components_sha256': {n: digest(p) for n, p in paths.items()},
            'corpus_bytes': len(corpus)}
    with Path(str(prefix) + '.crispr-sxgc-binding.json').open('x') as f:
        json.dump(data, f, indent=2, sort_keys=True)
        f.write('\n')
    return verify(reference, prefix)


if __name__ == '__main__':
    try:
        p = argparse.ArgumentParser()
        sub = p.add_subparsers(dest='command', required=True)
        b = sub.add_parser('build')
        b.add_argument('--builder', required=True)
        b.add_argument('--reference', required=True)
        b.add_argument('--index', required=True)
        v = sub.add_parser('verify')
        v.add_argument('--reference', required=True)
        v.add_argument('--index', required=True)
        a = p.parse_args()
        result = (bind_build(a.builder, a.reference, a.index)
                  if a.command == 'build' else verify(a.reference, a.index))
        print(json.dumps(result, sort_keys=True))
    except (ValueError, OSError, subprocess.CalledProcessError) as e:
        print('sxgc index binding error: ' + str(e), file=sys.stderr)
        sys.exit(1)
