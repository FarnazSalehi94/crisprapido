#!/usr/bin/env python3
"""Smoke-test the sxlib C ABI against the tiny fixture's brute-force data."""
import ctypes
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
LIB = ROOT / 'libtarget' / 'release' / 'libsxlib.so'

# The sxlib cdylib links the Guix glibc (2.35), while the host Python runs on
# Debian glibc 2.28. Re-exec under a Guix 2.39 loader with a Guix Python when
# available (a consistent Guix userland), else fall back to this interpreter.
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


class SxIndex(ctypes.Structure):
    pass


class SxCtx(ctypes.Structure):
    pass


lib = ctypes.CDLL(str(LIB))
lib.sx_open.argtypes = [ctypes.c_char_p]
lib.sx_open.restype = ctypes.POINTER(SxIndex)
lib.sx_free.argtypes = [ctypes.POINTER(SxIndex)]
lib.sx_n.argtypes = [ctypes.POINTER(SxIndex)]
lib.sx_n.restype = ctypes.c_uint64
lib.sx_corpus_len.argtypes = [ctypes.POINTER(SxIndex)]
lib.sx_corpus_len.restype = ctypes.c_uint64
lib.sx_sigma.argtypes = [ctypes.POINTER(SxIndex)]
lib.sx_sigma.restype = ctypes.POINTER(ctypes.c_ubyte)
lib.sx_docs.argtypes = [ctypes.POINTER(SxIndex)]
lib.sx_docs.restype = ctypes.c_uint64
lib.sx_doc_of.argtypes = [ctypes.POINTER(SxIndex), ctypes.c_uint64,
                          ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64)]
lib.sx_doc_of.restype = ctypes.c_int32
lib.sx_doc_name.argtypes = [ctypes.POINTER(SxIndex), ctypes.c_uint64, ctypes.c_char_p, ctypes.c_size_t]
lib.sx_doc_name.restype = ctypes.c_int64
lib.sx_ctx_new.argtypes = [ctypes.POINTER(SxIndex)]
lib.sx_ctx_new.restype = ctypes.POINTER(SxCtx)
lib.sx_ctx_free.argtypes = [ctypes.POINTER(SxCtx)]
lib.sx_search.argtypes = [ctypes.POINTER(SxCtx), ctypes.c_char_p, ctypes.c_size_t,
                          ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64)]
lib.sx_search.restype = ctypes.c_int32
lib.sx_extend_left.argtypes = [ctypes.POINTER(SxCtx), ctypes.c_uint64, ctypes.c_uint64,
                               ctypes.c_ubyte, ctypes.POINTER(ctypes.c_uint64),
                               ctypes.POINTER(ctypes.c_uint64)]
lib.sx_extend_left.restype = ctypes.c_int32
lib.sx_locate.argtypes = [ctypes.POINTER(SxCtx), ctypes.c_uint64]
lib.sx_locate.restype = ctypes.c_uint64
lib.sx_last_error.argtypes = [ctypes.c_char_p, ctypes.c_size_t]


def last_error():
    buf = ctypes.create_string_buffer(512)
    lib.sx_last_error(buf, 512)
    return buf.value.decode()


def main():
    fixture = ROOT / 'fixtures' / 'exact-v1'
    manifest = json.loads((fixture / 'manifest.json').read_text())
    idx = lib.sx_open(str(ROOT / 'results' / 'exact-001' / 'indices' / 'forward.sxi2').encode())
    assert idx, last_error()
    docs = lib.sx_docs(idx)
    assert docs == len(manifest['orientations']['forward']['documents']), docs
    names = []
    for d in range(docs):
        buf = ctypes.create_string_buffer(256)
        n = lib.sx_doc_name(idx, d, buf, 256)
        assert n >= 0, last_error()
        names.append(buf.value.decode())
    # In the --input DIR lane document names are the FILE names (with the
    # ordinal prefix used to fix byte order). Verify the mapping explicitly.
    expected_names = [m['filename'] for m in manifest['orientations']['forward']['documents']]
    assert names == expected_names, (names, expected_names)
    assert lib.sx_corpus_len(idx) == manifest['orientations']['forward']['length']
    ctx = lib.sx_ctx_new(idx)
    assert ctx, last_error()

    # Full search of every pattern matches the CROSS-DOCUMENT brute-force
    # occurrence lists: an SA interval legitimately spans document boundaries;
    # boundary filtering happens per located position (as in the CLI and in
    # the prototype's emit), which the second loop below verifies.
    patterns = manifest['patterns']
    expected_within = manifest['brute_force']['within_document']
    expected_cross = manifest['brute_force']['cross_document']
    for pid, pattern in enumerate(patterns):
        l = ctypes.c_uint64()
        r = ctypes.c_uint64()
        rc = lib.sx_search(ctx, pattern.encode(), len(pattern),
                           ctypes.byref(l), ctypes.byref(r))
        assert rc == 0, (pattern, last_error())
        hits = []
        for row in range(l.value, r.value):
            pos = lib.sx_locate(ctx, row)
            assert pos != 2**64 - 1, (pattern, row, last_error())
            hits.append(pos)
        assert sorted(hits) == sorted(expected_cross[pid]), (pattern, hits, expected_cross[pid])
        # Per-position document filtering: only within-document hits survive.
        kept = []
        for pos in hits:
            doc = ctypes.c_uint64()
            start = ctypes.c_uint64()
            assert lib.sx_doc_of(idx, pos, ctypes.byref(doc), ctypes.byref(start)) == 0
            meta = manifest['orientations']['forward']['documents'][doc.value]
            if pos + len(pattern) <= meta['start'] + meta['length']:
                kept.append(pos)
        assert sorted(kept) == sorted(expected_within[pid]), (pattern, kept, expected_within[pid])

    # Incremental extension equals full search, for a sample of patterns.
    sigma = bytes(ctypes.cast(lib.sx_sigma(idx), ctypes.POINTER(ctypes.c_ubyte * 256)).contents)
    checked = 0
    for pid, pattern in enumerate(patterns):
        if len(pattern) < 2 or checked >= 60:
            continue
        checked += 1
        l = ctypes.c_uint64(0)
        r = ctypes.c_uint64(lib.sx_n(idx))
        for ch in reversed(pattern):  # prepend right-to-left
            rc = lib.sx_extend_left(ctx, l, r, ord(ch), ctypes.byref(l), ctypes.byref(r))
            assert rc == 0, (pattern, ch, last_error())
        l2 = ctypes.c_uint64()
        r2 = ctypes.c_uint64()
        rc = lib.sx_search(ctx, pattern.encode(), len(pattern), ctypes.byref(l2), ctypes.byref(r2))
        assert rc == 0
        # Empty intervals may sit at different rows (full search stops at the
        # first empty step; the incremental loop keeps moving an empty
        # interval). Occurrence equality and emptiness are what must agree;
        # the DFS never extends an empty interval anyway.
        if l2.value == r2.value:
            assert l.value == r.value, (pattern, l.value, r.value)
        else:
            assert (l.value, r.value) == (l2.value, r2.value), (pattern, l.value, r.value, l2.value, r2.value)

    # doc_of agrees with the manifest's document boundaries.
    for d, meta in enumerate(manifest['orientations']['forward']['documents']):
        doc = ctypes.c_uint64()
        start = ctypes.c_uint64()
        assert lib.sx_doc_of(idx, meta['start'], ctypes.byref(doc), ctypes.byref(start)) == 0
        assert doc.value == d and start.value == meta['start']
    lib.sx_ctx_free(ctx)
    lib.sx_free(idx)
    print(json.dumps({'status': 'PASS', 'patterns': len(patterns), 'docs': docs,
                      'incremental_extension_samples': checked}))


if __name__ == '__main__':
    sys.exit(main())
