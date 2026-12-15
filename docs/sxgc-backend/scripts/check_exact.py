#!/usr/bin/env python3
"""Bounded xsa build/search check against brute force on generated tiny fixtures.

This does NOT validate the PAM DFS or a C++/Rust adapter yet.
"""
import argparse
import hashlib
import json
import os
import resource
from pathlib import Path
import shutil
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command, log, env, seconds=120):
    # Launch the tool DIRECTLY: wrapper binaries (taskset/nice/timeout on this
    # host) themselves crash under the Guix-first library path needed here.
    # Safety comes from a child-side CPU limit + nice (preexec) and a
    # Python-side wall timeout that kills the child.
    cpu = min(os.sched_getaffinity(0))

    def child_limits():
        os.nice(19)
        resource.setrlimit(resource.RLIMIT_CPU, (seconds, seconds))

    bounded = [*map(str, command)]
    (log.with_suffix('.command.json')).write_text(json.dumps(bounded, indent=2) + '\n')
    started = time.monotonic()
    with log.with_suffix('.stdout').open('xb') as out, log.with_suffix('.stderr').open('xb') as err:
        result = subprocess.run(bounded, stdout=out, stderr=err, env=env,
                                preexec_fn=child_limits, timeout=seconds)
    info = {'returncode': result.returncode, 'wall_seconds': time.monotonic() - started}
    log.with_suffix('.result.json').write_text(json.dumps(info, indent=2) + '\n')
    if result.returncode:
        raise RuntimeError(f'command failed ({result.returncode}); inspect {log}.stderr')
    return log.with_suffix('.stdout')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--xsa', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--result', type=Path, required=True, help='new output directory')
    parser.add_argument('--build', action='store_true', help='build new tiny indices in result directory')
    parser.add_argument('--index-dir', type=Path, help='existing tiny forward.sxi2/reverse.sxi2 directory')
    args = parser.parse_args()
    binary = args.xsa.resolve(strict=True)
    fixture = args.fixture.resolve(strict=True)
    if args.build == bool(args.index_dir):
        parser.error('choose exactly one of --build or --index-dir')
    manifest = json.loads((fixture / 'manifest.json').read_text())
    if any(o['length'] > 65536 for o in manifest['orientations'].values()):
        parser.error('this runner refuses fixtures over 64 KiB per orientation')
    result = args.result.resolve()
    result.mkdir(parents=True, exist_ok=False)
    index_dir = result / 'indices' if args.build else args.index_dir.resolve(strict=True)
    if args.build:
        index_dir.mkdir()
    env = dict(os.environ)
    for name in list(env):
        if name.startswith(('XSA_', 'CROSS_', 'PFP_')):
            del env[name]
    env.update(OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               XDG_CACHE_HOME=str(result / 'cache'), TMPDIR=str(result / 'tmp'),
               LD_LIBRARY_PATH='/gnu/store/ln6hxqjvz6m9gdd9s97pivlqck7hzs99-glibc-2.35/lib:/gnu/store/m57d52krll9vlzmc0cqfg6dwn7n0p52j-gcc-13.2.0-lib/lib:/usr/lib/x86_64-linux-gnu')
    (result / 'tmp').mkdir()
    receipt = {'status': 'INCOMPLETE', 'binary': str(binary), 'binary_sha256': sha(binary),
               'fixture_sha256': sha(fixture / 'manifest.json'), 'checks': [],
               'scope': 'public exact search/locate and reversal; not approximate-search equivalence'}
    report = result / 'summary.json'
    report.write_text(json.dumps(receipt, indent=2) + '\n')
    try:
        for orientation in ['forward', 'reverse']:
            meta = manifest['orientations'][orientation]
            assert sha(fixture / orientation / 'corpus.bin') == meta['sha256']
            docs = meta['documents']
            assert b''.join((fixture / orientation / 'docs' / d['filename']).read_bytes()
                            for d in docs) == (fixture / orientation / 'corpus.bin').read_bytes()
            ix = index_dir / f'{orientation}.sxi2'
            if args.build:
                run([binary, 'build', '--input', fixture / orientation / 'docs',
                     '-o', ix, '-T', result / f'scratch-{orientation}',
                     '-j', '1', '-m', '256M', '--shards', '1'],
                    result / f'build-{orientation}', env, seconds=240)
            with ix.open('rb') as f:
                header = f.read(8)
            assert header == b'SXI2\x0a\x00\x00\x00', header
            for cross in [False, True]:
                mode = 'cross_document' if cross else 'within_document'
                argv = [binary, 'search', ix, '--patterns', fixture / orientation / 'patterns.txt',
                        '--jsonl', '--corpus', fixture / orientation / 'corpus.bin', '--max-occ', '65536']
                if cross:
                    argv.append('--cross-doc')
                stdout = run(argv, result / f'search-{orientation}-{mode}', env)
                actual = [[] for _ in manifest['patterns']]
                for line in stdout.read_text().splitlines():
                    row = json.loads(line)
                    pid, pos, length = row['id'], row['pos'], row['len']
                    assert 0 <= pid < len(actual)
                    assert length == len(manifest['patterns'][pid])
                    assert 0 <= pos <= meta['length'] - length
                    doc = max(d for d in range(len(docs)) if docs[d]['start'] <= pos)
                    crossing = pos + length > docs[doc]['start'] + docs[doc]['length']
                    assert bool(row['cross']) == crossing
                    assert cross or not crossing
                    if orientation == 'reverse':
                        pos = meta['length'] - (pos + length)
                    actual[pid].append(pos)
                actual = [sorted(hits) for hits in actual]
                expected = manifest['brute_force'][mode]
                if actual != expected:
                    differences = [{'pattern': manifest['patterns'][i], 'expected': e, 'actual': a}
                                   for i, (a, e) in enumerate(zip(actual, expected)) if a != e]
                    (result / f'differences-{orientation}-{mode}.json').write_text(json.dumps(differences, indent=2))
                    raise AssertionError(f'position mismatch in {orientation}/{mode}')
                receipt['checks'].append({'orientation': orientation, 'mode': mode,
                                          'patterns': len(actual), 'occurrences': sum(map(len, actual)),
                                          'index_sha256': sha(ix), 'passed': True})
        receipt['status'] = 'PASS'
    except Exception as error:
        receipt['status'] = 'FAIL'
        receipt['error'] = str(error)
        raise
    finally:
        report.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
