#!/usr/bin/env python3
"""Exact-search gate + PAM differential for the N-adjacency fixture.

Index side: both sxgc and Columba index the TRANSFORMED bytes (N substituted
with the same seeded random letters). Oracle/emit side: raw sequences with
N-aware eligibility, exactly like poc.cpp's emit recheck.
"""
import ctypes
import json
import os
import sys
from pathlib import Path

if __name__ == '__main__' and os.environ.get('SXLIB_PYTHON_RUNNING') != '1':
    _loader = '/gnu/store/8c402dgkchka6vj48096k79vfkqypm1s-glibc-2.39/lib/ld-linux-x86-64.so.2'
    _py = '/gnu/store/1vlrydklhvggjmi6d0dhzha45k0mr1jn-python-3.12.12/bin/python3'
    if Path(_loader).exists() and Path(_py).exists():
        _libs = ':'.join([
            '/gnu/store/8c402dgkchka6vj48096k79vfkqypm1s-glibc-2.39/lib',
            '/gnu/store/m57d52krll9vlzmc0cqfg6dwn7n0p52j-gcc-13.2.0-lib/lib',
            '/lib/x86_64-linux-gnu', '/usr/lib/x86_64-linux-gnu'])
        os.execve(_loader, [_loader, '--library-path', _libs, _py, __file__, *sys.argv[1:]],
                  dict(os.environ, SXLIB_PYTHON_RUNNING='1', LD_LIBRARY_PATH=_libs))

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from test_sxlib import lib, SxIndex, SxCtx, last_error  # noqa: E402
from pam_dfs import Dfs, oracle, passes_fraction, runlen, GUIDE_NAME  # noqa: E402


def run_search_gate(manifest, ix, ctx, tag):
    """Full-search positions must equal the transformed-bytes brute force."""
    patterns = manifest['patterns']
    L = manifest['orientations']['forward']['transformed']['length']
    docs = manifest['orientations']['forward']['transformed']['documents']
    checks = []
    for pid, pattern in enumerate(patterns):
        l = ctypes.c_uint64()
        r = ctypes.c_uint64()
        rc = lib.sx_search(ctx, pattern.encode(), len(pattern), ctypes.byref(l), ctypes.byref(r))
        assert rc == 0, (pattern, last_error())
        hits = [lib.sx_locate(ctx, row) for row in range(l.value, r.value)]
        exp = manifest['brute_force']['within_document'][pid]
        kept = []
        for pos in hits:
            doc = ctypes.c_uint64()
            start = ctypes.c_uint64()
            assert lib.sx_doc_of(ix, pos, ctypes.byref(doc), ctypes.byref(start)) == 0
            m = docs[doc.value]
            if pos + len(pattern) <= m['start'] + m['length']:
                kept.append(pos)
        checks.append(sorted(kept) == sorted(exp))
        if not checks[-1]:
            raise AssertionError((pattern, sorted(kept), sorted(exp)))
    return {'search_gate': 'PASS', 'patterns': len(patterns)}


def main():
    fixture = ROOT / 'fixtures' / 'n-adjacent-v1'
    manifest = json.loads((fixture / 'manifest.json').read_text())
    om = manifest['orientations']['forward']['raw']['documents']
    docs = [(m['name'], (fixture / 'forward' / 'raw' / 'docs' / m['filename']).read_bytes().decode(),
             m['start']) for m in om]
    L = manifest['orientations']['forward']['raw']['length']
    guide = manifest['guide']
    pam = 'GG'
    maxmm, maxgap, fraction = 5, 2, 0.75

    ix_f = lib.sx_open(str(ROOT / 'results' / 'nsearch-001' / 'indices' / 'forward.sxi2').encode())
    ix_r = lib.sx_open(str(ROOT / 'results' / 'nsearch-001' / 'indices' / 'reverse.sxi2').encode())
    assert ix_f and ix_r, last_error()
    ctx_f = lib.sx_ctx_new(ix_f)
    ctx_r = lib.sx_ctx_new(ix_r)
    gate = run_search_gate(manifest, ix_f, ctx_f, 'nsearch-001')
    dfs_hits = {}
    states = 0
    for strand, index, ctx in [('+', ix_f, ctx_f), ('-', ix_r, ctx_r)]:
        dfs = Dfs(lib, index, ctx, L, strand, guide, pam, maxmm, maxgap, fraction)
        dfs.run(docs)
        states += dfs.states
        dfs_hits.update(dfs.hits)
    lib.sx_ctx_free(ctx_f)
    lib.sx_ctx_free(ctx_r)
    lib.sx_free(ix_f)
    lib.sx_free(ix_r)
    ref_raw = oracle(docs, guide, pam, maxmm, maxgap, fraction)
    ref = {k: v[1] for k, v in ref_raw.items()}
    missing = sorted(set(ref) - set(dfs_hits))
    extra = sorted(set(dfs_hits) - set(ref))
    differing = [k for k in set(dfs_hits) & set(ref) if dfs_hits[k][1] != ref[k]]
    report = {'status': 'PASS' if not (missing or extra or differing) else 'FAIL',
              'tag': 'n-001', 'search_gate': gate, 'dfs_states': states,
              'dfs_anchors': len(dfs_hits), 'oracle_anchors': len(ref),
              'missing': [list(m) for m in missing],
              'extra': [list(e) for e in extra],
              'differing': differing}
    out = ROOT / 'results' / 'pam-dfs-n001'
    out.mkdir(parents=True, exist_ok=False)
    norm = lambda hits: {json.dumps(k, sort_keys=True): v[1] for k, v in hits.items()}
    (out / 'dfs_hits.json').write_text(json.dumps(norm(dfs_hits), indent=2, sort_keys=True) + '\n')
    (out / 'oracle_hits.json').write_text(json.dumps(
        {json.dumps(k, sort_keys=True): v for k, v in ref.items()}, indent=2, sort_keys=True) + '\n')
    (out / 'summary.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))
    return 0 if report['status'] == 'PASS' else 1


if __name__ == '__main__':
    sys.exit(main())
