#!/usr/bin/env python3
"""Movi-backend snapshot runner: verify a bound reference/index pair, run the
PAM search executable (poc_movi) against the private snapshot, and append the
target sequences — the exact analog of run_snapshot_sxgc.py for the movi
backend.

Interface identical to the other runners (the Rust pam_backend only changes
this script path and the index suffixes):
  in : --binary --reference --index --mismatches --bulges --size --fraction
       --pam, guides FASTA on stdin
  out: header line + rows with '\ttarget\tcontig_length' appended
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'compatibility'))
from movi_binding import verify  # noqa: E402

HEADER = ('guide\tcontig\tstrand\tstart\tend\tanchor\tpam\tcigar\tmismatches\t'
          'inserted_guide_bases\tdeleted_guide_bases\tbulge_events\t'
          'match_count\tmatch_fraction')


def main():
    p = argparse.ArgumentParser()
    for name in ('binary', 'reference', 'index', 'mismatches', 'bulges',
                 'size', 'fraction', 'pam'):
        p.add_argument('--' + name, required=True)
    a = p.parse_args()
    with tempfile.TemporaryDirectory(prefix='crisprapido-movi-') as td:
        root = Path(td)
        ref = root / 'reference.fa'
        guides = root / 'guides.fa'
        shutil.copyfile(a.reference, ref)
        for suffix in ('movifw.tar', 'movirev.tar', 'movi-subst.bin',
                       'crispr-movi-binding.json'):
            shutil.copyfile(str(a.index) + '.' + suffix,
                            str(root / ('movindex.' + suffix)))
        guides.write_text(sys.stdin.read(), encoding='ascii')
        verify(ref, root / 'movindex')
        for tarname in ('movifw.tar', 'movirev.tar'):
            with tarfile.open(root / ('movindex.' + tarname)) as t:
                t.extractall(root, filter='data')
        for path in root.iterdir():
            if path.is_file():
                path.chmod(0o400)
        for d in ('movi-fw', 'movi-rev'):
            dpath = root / d
            if dpath.is_dir():
                dpath.chmod(0o500)
                for q in dpath.rglob('*'):
                    if q.is_file():
                        q.chmod(0o400)
                    elif q.is_dir():
                        q.chmod(0o500)
        env = dict(os.environ)
        threads = os.environ.get('CRISPR_MOVI_THREADS')
        search_env = {k: env[k] for k in env
                      if k.startswith('POC_WIN_')} if threads else {}
        if threads:
            search_env['POC_WIN_THREADS'] = threads
        run = subprocess.run([a.binary, str(root / 'movi-fw'),
                              str(root / 'movi-rev'), str(ref),
                              str(guides), a.mismatches, a.size, a.fraction,
                              a.pam, a.bulges],
                             capture_output=True, text=True, env=search_env or None)
        sys.stderr.write(run.stderr)
        if run.returncode:
            raise RuntimeError('movi PAM search executable failed with status '
                               + str(run.returncode))
        # The search ran against read-only copies of the verified snapshot;
        # re-verify to detect any tampering during the run.
        for path in root.iterdir():
            if path.is_file():
                path.chmod(0o644)
        for d in ('movi-fw', 'movi-rev'):
            dpath = root / d
            if dpath.is_dir():
                dpath.chmod(0o700)
                for q in dpath.rglob('*'):
                    if q.is_file():
                        q.chmod(0o644)
                    elif q.is_dir():
                        q.chmod(0o700)
        verify(ref, root / 'movindex')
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
            strand, start_s, end_s = fields[2], int(fields[3]), int(fields[4])
            target = seq[start_s:end_s]
            if strand == '-':
                target = target.translate(complement)[::-1]
            print(line + '\t' + target + '\t' + str(len(seq)))


if __name__ == '__main__':
    main()
