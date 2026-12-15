#!/usr/bin/env python3
"""PAM-first DFS replica over the sxlib ABI, checked against an independent
brute-force oracle.

This ports `research/pam_anchored_poc/poc.cpp` (Search::run/walk/emit) onto
sxgc's compressed BWT navigation:

  plus strand  -> forward index,  backward (prepend) extension
  minus strand -> REVERSED-reference index, backward (prepend) extension
                  (the forward-text append becomes a prepend after global
                  reversal; located positions convert via p = L - (q + m))

The DFS, emit recheck and representative rule are ported verbatim; the oracle
is written independently (it enumerates placements and single contiguous gap
events directly from the reference). N-containing target windows are excluded
from BOTH sides here because this fixture keeps raw N bytes (the prototype's
Columba index substituted them; see first_report.md section 7B).
"""
import ctypes
import json
import os
import sys
from pathlib import Path

# Re-exec under the Guix loader (same mechanism as test_sxlib.py).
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

COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(s):
    return s.translate(COMP)[::-1]


def f32(x):
    import struct
    return struct.unpack('f', struct.pack('f', x))[0]


def passes_fraction(matches, guide_len, fraction):
    # float arithmetic exactly as poc.cpp: float(matches)/float(len)*100.0f
    # >= float(fraction)*100.0f
    return f32(f32(f32(matches) / f32(guide_len)) * f32(100.0)) >= f32(f32(fraction) * f32(100.0))


def runlen(ops):
    out = []
    i = 0
    while i < len(ops):
        j = i + 1
        while j < len(ops) and ops[j] == ops[i]:
            j += 1
        out.append(f'{j - i}{ops[i]}')
        i = j
    return ''.join(out)


class Dfs:
    """One guide on one strand."""

    def __init__(self, lib, index, ctx, corpus_len, strand, guide, pam, maxmm, maxgap, fraction):
        self.lib = lib
        self.idx = index
        self.ctx = ctx
        self.L = corpus_len
        self.strand = strand
        self.guide = guide
        self.pam = pam  # two bases
        self.maxmm = maxmm
        self.maxgap = maxgap
        self.fraction = fraction
        self.hits = {}
        self.states = 0

    def extend(self, l, r, ch):
        nl = ctypes.c_uint64()
        nr = ctypes.c_uint64()
        rc = self.lib.sx_extend_left(self.ctx, l, r, ord(ch), ctypes.byref(nl), ctypes.byref(nr))
        if rc != 0 or nl.value == nr.value:
            return None
        return (nl.value, nr.value)

    def locate_all(self, l, r):
        out = []
        for row in range(l, r):
            p = self.lib.sx_locate(self.ctx, row)
            assert p != 2**64 - 1, last_error()
            out.append(p)
        return out

    def run(self, docs):
        l0, r0 = 0, self.lib.sx_n(self.idx)
        if self.strand == '+':
            seeds = [self.pam[1] + self.pam[0] + n for n in 'ACGT']
        else:
            # Reversed-corpus image of the minus-strand PAM site (see module
            # doc): the R suffix is comp(n) 'C' 'C', built by PREPENDING
            # R[-1], R[-2], R[-3] = 'C', 'C', comp(n) — one seed per resolved N.
            seeds = ['C' + 'C' + rc(n) for n in 'ACGT']
        for seed in seeds:
            state = (l0, r0)
            ok = True
            if self.strand == '+':
                for ch in seed:
                    nxt = self.extend(*state, ch)
                    if nxt is None:
                        ok = False
                        break
                    state = nxt
            else:
                for ch in seed:
                    nxt = self.extend(*state, ch)
                    if nxt is None:
                        ok = False
                        break
                    state = nxt
            if ok:
                self.walk(state, len(self.guide) - 1, 0, 0, 0, 0, 0, 0, 0, '', docs)
        return self.hits

    def walk(self, state, i, mm, gap_state, gaplen, ins, dele, span, matches, ops, docs):
        self.states += 1
        if mm > self.maxmm or not passes_fraction(matches + i + 1, len(self.guide), self.fraction):
            return
        l, r = state
        if i < 0:
            self.emit(l, r, span, ins, dele, ops, docs)
        if gap_state != 2 and gaplen < self.maxgap:
            for c in 'ACGT':
                nxt = self.extend(l, r, c)
                if nxt is not None:
                    self.walk(nxt, i, mm, 1, gaplen + 1, ins, dele + 1, span + 1, matches, ops + 'D', docs)
        if i < 0:
            return
        if gap_state != 2 and gaplen < self.maxgap:
            self.walk(state, i - 1, mm, 1, gaplen + 1, ins + 1, dele, span, matches, ops + 'I', docs)
        expected = self.guide[i] if self.strand == '+' else rc(self.guide[i])
        for c in 'ACGT':
            nxt = self.extend(l, r, c)
            if nxt is not None:
                m = 0 if c == expected else 1
                self.walk(nxt, i - 1, mm + m, 2 if gap_state else 0, gaplen,
                          ins, dele, span + 1, matches + (1 - m), ops + ('X' if m else '='), docs)

    def emit(self, l, r, span, ins, dele, ops, docs):
        ops = ops[::-1]
        m = span + 3
        guide = self.guide
        for row_pos in self.locate_all(l, r):
            if self.strand == '-':
                p = self.L - (row_pos + m)
            else:
                p = row_pos
            for name, seq, offset in docs:
                if p < offset or p - offset + span + 3 > len(seq):
                    continue
                q = p - offset
                start = q if self.strand == '+' else q + 3
                end = q + span if self.strand == '+' else q + 3 + span
                anchor = end if self.strand == '+' else start
                pam = seq[end:end + 3] if self.strand == '+' else seq[q:q + 3]
                if any(c not in 'ACGT' for c in pam):
                    continue
                if self.strand == '-':
                    pam = rc(pam)
                if len(pam) != 3 or pam[1] != self.pam[0] or pam[2] != self.pam[1] or pam[0] not in 'ACGT':
                    continue
                target = seq[start:end]
                if any(c not in 'ACGTN' for c in target):
                    continue
                if self.strand == '-':
                    target = rc(target)
                gi = ti = 0
                true_mm = 0
                true_matches = 0
                valid = True
                true_ops = ''
                for op in ops:
                    if op == 'I':
                        if gi >= len(guide):
                            valid = False
                            break
                        gi += 1
                        true_ops += 'I'
                    elif op == 'D':
                        if ti >= len(target):
                            valid = False
                            break
                        ti += 1
                        true_ops += 'D'
                    else:
                        if gi >= len(guide) or ti >= len(target):
                            valid = False
                            break
                        same = guide[gi] == target[ti]
                        true_ops += '=' if same else 'X'
                        true_matches += 1 if same else 0
                        true_mm += 0 if same else 1
                        gi += 1
                        ti += 1
                if (not valid or gi != len(guide) or ti != len(target)
                        or true_mm > self.maxmm or true_matches == 0
                        or not passes_fraction(true_matches, len(guide), self.fraction)):
                    continue
                cigar = runlen(true_ops)
                key = (name, self.strand, anchor)
                cand = (true_mm + ins + dele, true_mm, cigar, start)
                cur = self.hits.get(key)
                if cur is None or cand < cur[0]:
                    self.hits[key] = (cand, {
                        'guide': GUIDE_NAME, 'contig': name, 'strand': self.strand,
                        'start': start, 'end': end, 'anchor': anchor, 'pam': pam,
                        'cigar': cigar, 'mm': true_mm, 'ins': ins, 'del': dele,
                        'bulge_events': 1 if (ins or dele) else 0,
                        'matches': true_matches,
                        'match_fraction': true_matches / len(guide),
                    })


def oracle(docs, guide, pam, maxmm, maxgap, fraction):
    """Independent enumeration of placements with <= one contiguous gap event.

    A placement is anchored on the protospacer START; the reference span varies
    with the event (span' = guide_len - ins + del), and the PAM window follows
    the span. One contiguous mixed I/D event of <= maxgap columns may sit
    anywhere in the alignment (exactly the DFS-reachable family).
    """
    hits = {}
    l = len(guide)
    for name, seq, offset in docs:
        n = len(seq)
        for strand in '+-':
            lo = 0 if strand == '+' else 3
            for start in range(lo, n - 3 - (l - maxgap) + 1):
                for span in range(max(1, l - maxgap), l + maxgap + 1):
                    end = start + span
                    if end + 3 > n:
                        continue
                    if strand == '+':
                        pam_win = seq[end:end + 3]
                    else:
                        pam_win = seq[start - 3:start]
                    if any(c not in 'ACGT' for c in pam_win):
                        continue
                    pam_obs = pam_win if strand == '+' else rc(pam_win)
                    if pam_obs[1] != pam[0] or pam_obs[2] != pam[1] or pam_obs[0] not in 'ACGT':
                        continue
                    target = seq[start:end]
                    if any(c not in 'ACGTN' for c in target):
                        continue
                    # poc.cpp accepts N-containing targets and counts each N
                    # column as a mismatch when recomputing from the raw FASTA.
                    if strand == '-':
                        target = rc(target)
                    anchor = end if strand == '+' else start
                    for i_n in range(maxgap + 1):
                        for d_n in range(maxgap + 1):
                            if i_n + d_n > maxgap or (i_n and d_n and i_n + d_n > maxgap):
                                continue
                            if i_n + d_n == 0 and span != l:
                                continue
                            if span != l - i_n + d_n:
                                continue
                            for k1 in range(min(l - i_n, span - d_n) + 1):
                                ops = []
                                mm = 0
                                matches = 0
                                gi = ti = 0
                                for _ in range(k1):
                                    same = guide[gi] == target[ti]
                                    ops.append('=' if same else 'X')
                                    matches += 1 if same else 0
                                    mm += 0 if same else 1
                                    gi += 1
                                    ti += 1
                                for _ in range(i_n):
                                    ops.append('I')
                                    gi += 1
                                for _ in range(d_n):
                                    ops.append('D')
                                    ti += 1
                                while gi < l and ti < span:
                                    same = guide[gi] == target[ti]
                                    ops.append('=' if same else 'X')
                                    matches += 1 if same else 0
                                    mm += 0 if same else 1
                                    gi += 1
                                    ti += 1
                                if gi != l or ti != span:
                                    continue
                                if mm > maxmm or matches == 0:
                                    continue
                                if not passes_fraction(matches, l, fraction):
                                    continue
                                cigar = runlen(''.join(ops))
                                key = (name, strand, anchor)
                                cand = (mm + i_n + d_n, mm, cigar, start)
                                rec = {'guide': GUIDE_NAME, 'contig': name, 'strand': strand,
                                       'start': start, 'end': end, 'anchor': anchor,
                                       'pam': pam_obs, 'cigar': cigar, 'mm': mm,
                                       'ins': i_n, 'del': d_n,
                                       'bulge_events': 1 if (i_n or d_n) else 0,
                                       'matches': matches,
                                       'match_fraction': matches / l}
                                cur = hits.get(key)
                                if cur is None or cand < cur[0]:
                                    hits[key] = (cand, rec)
    return hits


GUIDE_NAME = 'guide'


def main():
    fixture = ROOT / 'fixtures' / 'exact-v1'
    manifest = json.loads((fixture / 'manifest.json').read_text())
    om = manifest['orientations']['forward']
    docs = [(m['name'], (fixture / 'forward' / 'docs' / m['filename']).read_bytes().decode(),
             m['start']) for m in om['documents']]
    L = om['length']
    guide = manifest['guide']
    pam = 'GG'
    import os as _os
    maxmm = int(_os.environ.get('PAM_MAXMM', '5'))
    maxbulges = int(_os.environ.get('PAM_MAXBULGES', '1'))
    maxgap = int(_os.environ.get('PAM_MAXGAP', '2'))
    if maxbulges == 0:
        maxgap = 0
    fraction = float(_os.environ.get('PAM_FRACTION', '0.75'))

    idx_f = lib.sx_open(str(ROOT / 'results' / 'exact-001' / 'indices' / 'forward.sxi2').encode())
    idx_r = lib.sx_open(str(ROOT / 'results' / 'exact-001' / 'indices' / 'reverse.sxi2').encode())
    assert idx_f and idx_r, last_error()
    ctx_f = lib.sx_ctx_new(idx_f)
    ctx_r = lib.sx_ctx_new(idx_r)
    states = 0
    dfs_hits = {}
    for strand, index, ctx in [('+', idx_f, ctx_f), ('-', idx_r, ctx_r)]:
        dfs = Dfs(lib, index, ctx, L, strand, guide, pam, maxmm, maxgap, fraction)
        dfs.run(docs)
        states += dfs.states
        dfs_hits.update(dfs.hits)
    lib.sx_ctx_free(ctx_f)
    lib.sx_ctx_free(ctx_r)
    lib.sx_free(idx_f)
    lib.sx_free(idx_r)
    ref_hits = oracle(docs, guide, pam, maxmm, maxgap, fraction)

    def norm(hits):
        return {json.dumps(k, sort_keys=True): v[1] for k, v in hits.items()}

    missing = sorted(set(ref_hits) - set(dfs_hits))
    extra = sorted(set(dfs_hits) - set(ref_hits))
    differing = [k for k in set(dfs_hits) & set(ref_hits) if dfs_hits[k][1] != ref_hits[k][1]]
    report = {'status': 'INCOMPLETE', 'guide': guide, 'pam': pam, 'maxmm': maxmm,
              'maxgap': maxgap, 'fraction': fraction, 'dfs_states': states,
              'dfs_anchors': len(dfs_hits), 'oracle_anchors': len(ref_hits),
              'missing': missing, 'extra': extra, 'differing': differing}
    tag = os.environ.get('PAM_TAG', '001')
    out = ROOT / 'results' / f'pam-dfs-{tag}'
    out.mkdir(parents=True, exist_ok=False)
    (out / 'dfs_hits.json').write_text(json.dumps(norm(dfs_hits), indent=2, sort_keys=True) + '\n')
    (out / 'oracle_hits.json').write_text(json.dumps(norm(ref_hits), indent=2, sort_keys=True) + '\n')
    if missing or extra or differing:
        report['status'] = 'FAIL'
        (out / 'summary.json').write_text(json.dumps(report, indent=2) + '\n')
        print(json.dumps(report, indent=2))
        return 1
    report['status'] = 'PASS'
    (out / 'summary.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))
    return 0


if __name__ == '__main__':
    sys.exit(main())
