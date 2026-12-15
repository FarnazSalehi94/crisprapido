#!/usr/bin/env bash
# sxgc index builder for the CRISPRapido backend binding.
# Input: the RAW reference FASTA ($1). SXGC_INDEX_PREFIX is the output prefix.
#
# Produces PREFIX.forward.sxi2, PREFIX.reverse.sxi2 and PREFIX.corpus.subst.bin
# from the SAME substituted text, derived exactly the way the Columba-vanilla
# comparison derived it: the substitution is performed here with minstd_rand(42)
# + uniform_int_distribution(0,3) over 'ACGT' — the same algorithm Columba's
# vanilla builder uses with -l 0 (verified against libstdc++ in Addendum G).
# For production with a real Columba index also present, the substitution could
# instead be extracted from columba's txt.bin; building it here keeps this
# backend self-contained.
#
# The reverse container indexes the GLOBALLY REVERSED corpus, with the same
# document order reversed; document names carry the ordinal so byte order is
# stable in both orientations.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)   # experiments/sxgc_adapter_001
XSA="$root/xsa-pinned"
PYTHON=${SXGC_PYTHON:-python3}
prefix=${SXGC_INDEX_PREFIX:?SXGC_INDEX_PREFIX must name the output prefix}
ref=$1
[[ -f "$ref" ]]

work=$(mktemp -d "$prefix.sxgc-work.XXXXXX")
trap 'chmod -R u+w "$work" 2>/dev/null; rm -rf "$work"' EXIT

# 1. Read the raw FASTA; substitute non-ACGT with the Columba-vanilla RNG.
"$PYTHON" - "$ref" "$work" <<'PYEOF'
import sys
from pathlib import Path

ref, work = Path(sys.argv[1]), Path(sys.argv[2])
name = None
chunks = []
order = []
seqs = {}
with ref.open() as f:
    for line in f:
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in seqs:
                raise ValueError('duplicate reference record')
            seqs[name] = []
            order.append(name)
        elif line.strip():
            if name is None:
                raise ValueError('sequence before header')
            seqs[name].append(''.join(line.split()).upper())
if not order:
    raise ValueError('empty reference')
concat = ''.join(''.join(seqs[n]) for n in order)
for c in concat:
    if c not in 'ACGTN':
        raise ValueError(f'reference must be ACGTN, found {c!r}')

# minstd_rand(42) + uniform_int_distribution<size_t>(0,3), libstdc++ semantics
# (verified byte-for-byte against a compiled probe in Addendum G).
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

pool = draws(sum(c == 'N' for c in concat))
it = iter(pool)
sub = ''.join(next(it) if c == 'N' else c for c in concat)
assert len(sub) == len(concat)
(work / 'corpus.subst.bin').write_bytes(sub.encode('ascii'))
(work / 'order.txt').write_text('\n'.join(order) + '\n')
offsets = {}
off = 0
for n in order:
    offsets[n] = (off, len(''.join(seqs[n])))
    off += len(''.join(seqs[n]))
import json
(work / 'offsets.json').write_text(json.dumps(offsets))
PYEOF

# 2. Split the substituted corpus into per-document raw files, both orientations.
"$PYTHON" - "$work" <<'PYEOF'
import sys, json
from pathlib import Path
work = Path(sys.argv[1])
sub = (work / 'corpus.subst.bin').read_bytes().decode()
offsets = json.loads((work / 'offsets.json').read_text())
order = (work / 'order.txt').read_text().splitlines()
for orient, corpus, names in (('forward', sub, list(enumerate(order))),
                              ('reverse', sub[::-1], list(enumerate(reversed(order))))):
    d = work / orient / 'docs'
    d.mkdir(parents=True)
    off = 0
    for ordinal, n in names:
        start, length = offsets[n]
        if orient == 'forward':
            seq = sub[start:start + length]
        else:
            # reversed corpus: documents reversed in order AND content. The
            # doc's bytes in the reversed corpus are the ORIGINAL doc bytes
            # REVERSED, placed at reverse offset L - (start+length).
            L = len(sub)
            seq = sub[start:start + length][::-1]
        assert len(seq) == length
        (d / f'{ordinal:03d}__{n}.dna').write_bytes(seq.encode('ascii'))
        off += length
    assert off == len(corpus)
    (work / orient / 'corpus.bin').write_bytes(corpus.encode('ascii'))
PYEOF

# 3. Build both containers. xsa-pinned needs the Guix libs it was linked
# with; scope that to a subshell so the rest of the script (host python, cp)
# keeps the host environment.
(
  export LD_LIBRARY_PATH='/gnu/store/ln6hxqjvz6m9gdd9s97pivlqck7hzs99-glibc-2.35/lib:/gnu/store/m57d52krll9vlzmc0cqfg6dwn7n0p52j-gcc-13.2.0-lib/lib:/usr/lib/x86_64-linux-gnu'
  for orient in forward reverse; do
    "$XSA" build --input "$work/$orient/docs" -o "$prefix.$orient.sxi2" \
      -T "$work/scratch-$orient" -j 1 -m 256M --shards 1 \
      > "$work/build-$orient.log" 2>&1
  done
)

cp "$work/corpus.subst.bin" "$prefix.corpus.subst.bin"
echo "sxgc index built: $prefix.forward.sxi2 $prefix.reverse.sxi2"
