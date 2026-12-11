#!/usr/bin/env python3
"""sxgc-backend snapshot runner: verify a bound reference/index pair, run the
PAM search executable against the private snapshot, and append the target
sequences — the exact analog of research/pam_anchored_poc/integration/
run_snapshot.py for the sxgc backend.

Interface identical to the Columba runner (the Rust pam_backend only changes
this script path and the index suffixes):
  in : --binary --reference --index --mismatches --bulges --size --fraction
       --pam, guides FASTA on stdin
  out: header line + rows with '\ttarget\tcontig_length' appended
"""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'compatibility'))
from sxgc_binding import verify  # noqa: E402

HEADER = ('guide\tcontig\tstrand\tstart\tend\tanchor\tpam\tcigar\tmismatches\t'
          'inserted_guide_bases\tdeleted_guide_bases\tbulge_events\t'
          'match_count\tmatch_fraction')


def main():
    p = argparse.ArgumentParser()
    for name in ('binary', 'reference', 'index', 'mismatches', 'bulges',
                 'size', 'fraction', 'pam'):
        p.add_argument('--' + name, required=True)
    a = p.parse_args()
    with tempfile.TemporaryDirectory(prefix='crisprapido-sxgc-') as td:
        root = Path(td)
        ref = root / 'reference.fa'
        guides = root / 'guides.fa'
        shutil.copyfile(a.reference, ref)
        for suffix in ('forward.sxi2', 'reverse.sxi2', 'corpus.subst.bin',
                       'crispr-sxgc-binding.json'):
            shutil.copyfile(str(a.index) + '.' + suffix, str(root / ('sxindex.' + suffix)))
        guides.write_text(sys.stdin.read(), encoding='ascii')
        verify(ref, root / 'sxindex')
        for path in root.iterdir():
            path.chmod(0o400)
        run = subprocess.run([a.binary, str(root / 'sxindex.forward.sxi2'),
                              str(root / 'sxindex.reverse.sxi2'), str(ref),
                              str(guides), a.mismatches, a.size, a.fraction,
                              a.pam, a.bulges],
                             capture_output=True, text=True)
        sys.stderr.write(run.stderr)
        if run.returncode:
            raise RuntimeError('sxgc PAM search executable failed with status '
                               + str(run.returncode))
        verify(ref, root / 'sxindex')
        # Extract targets only from the exact verified snapshot used by the search.
        seqs = {}
        name = None
        with ref.open() as source:
            for line in source:
                if line.startswith('>'):
                    name = line[1:].split()[0]
                    if name in seqs:
                        raise ValueError('duplicate reference record')
                    seqs[name] = []
                elif name is not None:
                    seqs[name].append(''.join(line.split()).upper())
        seqs = {n: ''.join(chunks) for n, chunks in seqs.items()}
        lines = run.stdout.splitlines()
        try:
            start = lines.index(HEADER)
        except ValueError:
            raise ValueError('search output header missing')
        print(HEADER + '\ttarget\tcontig_length')
        complement = str.maketrans('ACGTN', 'TGCAN')
        for line in lines[start + 1:]:
            fields = line.split('\t')
            if len(fields) != 14:
                raise ValueError('invalid search output')
            seq = seqs[fields[1]]
            lo, hi = int(fields[3]), int(fields[4])
            if not 0 <= lo <= hi <= len(seq):
                raise ValueError('invalid search coordinates')
            target = seq[lo:hi]
            if fields[2] == '-':
                target = target.translate(complement)[::-1]
            elif fields[2] != '+':
                raise ValueError('invalid search strand')
            print(line + '\t' + target + '\t' + str(len(seq)))


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, KeyError, RuntimeError) as e:
        print('experimental sxgc PAM backend: ' + str(e), file=sys.stderr)
        sys.exit(1)
