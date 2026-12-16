#!/usr/bin/env bash
# Build a bound Movi index pair for the CRISPRapido movi backend.
#
# Usage: build_movi_index.sh REFERENCE.fa OUT_PREFIX [MOVI_BUILD_DIR]
#   Produces OUT_PREFIX.movi-subst.bin, OUT_PREFIX.movifw.tar,
#   OUT_PREFIX.movirev.tar and OUT_PREFIX.crispr-movi-binding.json.
#
# The indexes are built over the Columba-vanilla-substituted text
# (minstd_rand(42), same policy as the sxgc backend), forward corpus and
# per-record reversed corpus, one Movi regular-thresholds index each, both
# with sampled SA entries. Requires the movi build tree (default:
# ../../../../../movi/build relative to this script's repo root, override
# with MOVI_BUILD) and the poc_movi builder tooling for the substitution
# (movi_subst.py lives next to this script's compatibility/ directory).
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)              # research/pam_anchored_poc/integration
compat="$here/../compatibility"
ref=$1
prefix=$2
movi_build=${3:-${MOVI_BUILD:-}}
if [ -z "$movi_build" ]; then
    # default: sibling checkout of the crisprapido repo's parent
    cand="$(cd -- "$here/../../../../.." && pwd)/movi/build"
    if [ -d "$cand" ]; then movi_build=$cand; fi
fi
[ -n "$movi_build" ] && [ -x "$movi_build/movi" ] || { echo "movi build tree not found (set MOVI_BUILD)"; exit 1; }
prep="$movi_build/bin/movi-prepare-ref"
[ -x "$prep" ] || { echo "movi-prepare-ref not found in $movi_build/bin"; exit 1; }

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 "$compat/movi_subst.py" "$ref" "$work/subst.fa" "$work/names.txt"

# Forward corpus: the substituted FASTA itself.
for orient in fw rev; do
    if [ "$orient" = fw ]; then src=$work/subst.fa; else
        # reversed corpus: byte-reverse each record (NOT complemented),
        # same construction as the validated sxgc reverse container.
        python3 - "$work/subst.fa" "$work/subst.rev.fa" <<'PY'
import sys
from pathlib import Path
recs = []
name = None
buf = []
for line in Path(sys.argv[1]).read_text().splitlines():
    if line.startswith('>'):
        if name is not None:
            recs.append((name, ''.join(buf)))
        name = line[1:]
        buf = []
    elif line.strip():
        buf.append(''.join(line.split()))
recs.append((name, ''.join(buf)))
with open(sys.argv[2], 'w') as f:
    for n, s in recs:
        f.write('>' + n + '\n')
        t = s[::-1]
        for i in range(0, len(t), 70):
            f.write(t[i:i + 70] + '\n')
PY
        src=$work/subst.rev.fa
    fi
    idx=$work/movi-$orient
    mkdir -p "$idx"
    # 'fw fw' = forward-only records (no reverse complements), no separators
    "$prep" "$src" "$idx/ref.fa" fw fw > "$idx/prepare.log" 2>&1
    "$movi_build/movi" build --fasta "$idx/ref.fa" --index "$idx" \
        --skip-prepare --type regular-thresholds > "$idx/build.log" 2>&1
    "$movi_build/movi" build-SA --index "$idx" >> "$idx/build.log" 2>&1
    (cd "$work" && tar cf "$prefix.$([ "$orient" = fw ] && echo movifw || echo movirev).tar" "movi-$orient")
done

python3 - "$ref" "$work/subst.fa" "$prefix" <<'PY'
import hashlib, json, sys
from pathlib import Path
ref, subst_fa, prefix = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])

def digest(p):
    h = hashlib.sha256()
    h.update(Path(p).read_bytes())
    return h.hexdigest()

# corpus bytes = substituted records without headers, concatenated
corpus = ''.join(l for l in subst_fa.read_text().splitlines()
                 if not l.startswith('>')).encode('ascii')
Path(str(prefix) + '.movi-subst.bin').write_bytes(corpus)
manifest = {
    'format': 'crispr-movi-index-binding-v1',
    'reference_sha256': digest(ref),
    'corpus_bytes': len(corpus),
    'components_sha256': {
        'movifw.tar': digest(str(prefix) + '.movifw.tar'),
        'movirev.tar': digest(str(prefix) + '.movirev.tar'),
        'movi-subst.bin': digest(str(prefix) + '.movi-subst.bin'),
    },
}
Path(str(prefix) + '.crispr-movi-binding.json').write_text(
    json.dumps(manifest, indent=2) + '\n')
print('movi binding written:', prefix)
PY
