#!/usr/bin/env python3
"""Create sxlib/vendored/ from the pristine archived sxgc sources.

The archive under source/ stays byte-identical to the pinned revision. This
script copies the query-kernel files into sxlib/vendored/ and applies EXACTLY
the visibility widenings listed in PATCHES (nothing else). Re-running
overwrites vendored/ deterministically from the archive.
"""
import re
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / 'source' / 'xsa' / 'src'
DST = ROOT / 'sxlib' / 'vendored'

# (file, old, new) — the ONLY edits applied. Keep this list minimal.
PATCHES = [
    ('qlite.rs', 'pub struct Ctx<\'a> {\n    arena: Option<&\'a std::cell::RefCell<WorkerArena>>,\n    idx: &\'a Index,',
     'pub struct Ctx<\'a> {\n    arena: Option<&\'a std::cell::RefCell<WorkerArena>>,\n    pub idx: &\'a Index,'),
    ('qlite.rs', '    #[inline]\n    fn rank(&mut self, ch: u8, i: u64) -> u64 {',
     '    #[inline]\n    pub fn rank(&mut self, ch: u8, i: u64) -> u64 {'),
]

FILES = ['qlite.rs', 'branches.inc.rs', 'mem.inc.rs', 'seeds.inc.rs', 'fanout.inc.rs',
         'consult.inc.rs', 'search.inc.rs', 'positional.inc.rs', 'stateless.inc.rs']


def main():
    DST.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        text = (SRC / name).read_text()
        for filename, old, new in PATCHES:
            if filename != name:
                continue
            if old not in text:
                raise SystemExit(f'patch anchor not found in {name}:\n{old}')
            count = text.count(old)
            if count != 1:
                raise SystemExit(f'patch anchor not unique in {name}: {count} matches')
            text = text.replace(old, new)
        (DST / name).write_text(text)
    # sxlib adapter extension: batched left extension (see the appended block
    # for the contract). Appended AFTER the patches, always to qlite.rs.
    qlite = DST / 'qlite.rs'
    if 'pub fn extend_all' not in qlite.read_text():
        qlite.open('a').write('''
// ---------------------------------------------------------------------------
// sxlib adapter extension: BATCHED LEFT EXTENSION for the PAM DFS.
// ---------------------------------------------------------------------------
// One call extends the interval [l, r) by ALL FOUR DNA bases (raw bytes as
// mapped through the container's sigma), returning the four child intervals.
// Semantically identical to four rank-pair computations, with the interval
// endpoints batched. Order convention: out[0..4] = children for A,C,G,T.
impl<'a> Ctx<'a> {
    pub fn extend_all(&mut self, l: u64, r: u64, out: &mut [(u64, u64); 4]) {
        if l == r {
            for c in out.iter_mut() {
                *c = (l, l);
            }
            return;
        }
        let sigma = self.idx.reader.sigma;
        for (slot, raw) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
            let sym = sigma[*raw as usize];
            if sym == 0 {
                out[slot] = (u64::MAX, u64::MAX);
                continue;
            }
            let base = self.idx.c[sym as usize];
            out[slot] = (base + self.rank(sym, l), base + self.rank(sym, r));
        }
    }
}
''')
        # Materialization overlay for the sxlib adapter (CRISPR-scale
        # containers only): flat per-run heads/lengths + per-symbol cumulative
        # counts at 64-run superblocks. Built ONCE at open through the block
        # decoder; per-rank cost becomes O(superblock scan).
        if 'pub struct Materialized' not in qlite.read_text():
            qlite.open('a').write("""
// -------------------------------------------------------------------------
// sxlib adapter extension: MATERIALIZED RUN COLUMNS (opt-in, small containers)
// -------------------------------------------------------------------------
// Consult's memory law forbids materializing per-run columns at pile scale
// (13 B/run = 408 GB there). CRISPR-scale containers (a few Mb to a few Gb
// of text) have no such constraint. This overlay materializes heads,
// lengths and 64-run-superblock per-symbol cumulative counts ONCE at open,
// so rank becomes an O(64) scan + O(log) bisect with NO block decodes and
// NO cache locks - Columba-like latency, same compressed file format.
// The overlay is passed BY PARAMETER (the Ctx struct is upstream's).
pub struct Materialized {
    pub heads: Vec<u8>,
    pub lens: Vec<u32>,
    /// per symbol c: cumulative count BEFORE each 64-run superblock start,
    /// FLAT symbol-major: counts[c * nsuper + j]. nsuper = runs/64 + 1.
    pub counts: Vec<u64>,
    pub nsuper: usize,
    /// OPTIONAL (small containers): per-symbol cumulative count before EVERY
    /// run start, flat symbol-major: counts_full[c * (runs+1) + k]. Built
    /// only when 4*(runs+1)*4 bytes <= COUNTS_FULL_CAP (256 MiB). With this,
    /// rank is O(bisect) + O(1).
    pub counts_full: Option<Vec<u32>>,
    /// start row of each run (prefix sums of lens), len = runs + 1.
    pub starts: Vec<u64>,
    pub runs: u64,
}

impl Index {
    pub fn materialize(&self) -> Materialized {
        let r = self.reader.r as usize;
        let mut heads = vec![0u8; r];
        let mut lens = vec![0u32; r];
        let br = self.block_runs as usize;
        let nblocks = (r + br - 1) / br;
        for b in 0..nblocks {
            let base = b * br;
            let avail = (r - base).min(br);
            self.with_block(b as u64, |hb, ll| {
                heads[base..base + avail].copy_from_slice(&hb[..avail]);
                lens[base..base + avail].copy_from_slice(&ll[..avail]);
            });
        }
        const SB: usize = 64;
        let nsuper = r / SB + 1;
        let mut counts = vec![0u64; 256 * nsuper];
        let mut acc = [0u64; 256];
        for j in 0..nsuper {
            for c in 0..256 {
                counts[c * nsuper + j] = acc[c];
            }
            let end = ((j + 1) * SB).min(r);
            for k in j * SB..end {
                acc[heads[k] as usize] += lens[k] as u64;
            }
        }
        let mut starts = vec![0u64; r + 1];
        for k in 0..r {
            starts[k + 1] = starts[k] + lens[k] as u64;
        }
        let sigma = self.reader.sigma;
        let counts_full = if 4 * (r + 1) * 4 <= (256 << 20) {
            let mut cf = vec![0u32; 4 * (r + 1)];
            let mut acc = [0u32; 4];
            for k in 0..r {
                for (i, raw) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
                    cf[(i) * (r + 1) + k] = acc[i];
                }
                let sym = {
                    // map head byte to slot via sigma inverse is expensive;
                    // instead increment the slot whose sigma == head.
                    let mut slot = 4usize; // none
                    for (i, raw) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
                        if sigma[*raw as usize] == heads[k] {
                            slot = i;
                        }
                    }
                    if slot < 4 {
                        acc[slot] += lens[k] as u32;
                    }
                    slot
                };
                let _ = sym;
                for (i, _raw) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
                    cf[(i) * (r + 1) + (k + 1)] = acc[i];
                }
            }
            Some(cf)
        } else {
            None
        };
        Materialized { heads, lens, counts, nsuper, starts, runs: r as u64, counts_full }
    }
}

impl Materialized {
    /// Contiguous pointer to the flat counts (symbol-major).
    pub fn counts_ptr(&self) -> *const u64 {
        self.counts.as_ptr()
    }
}

impl<'a> Ctx<'a> {
    /// occurrences of ch before `row`, using the materialized overlay.
    pub fn rank_mat(&mut self, m: &Materialized, ch: u8, row: u64) -> u64 {
        if row == 0 {
            return 0;
        }
        if row >= self.idx.reader.n {
            return self.idx.total[ch as usize];
        }
        // find the run containing row by binary search over the materialized
        // lens prefix (no m12 bisect, no block decode).
        let run = {
            let lens = &m.lens;
            // run k starts at row = sum(lens[0..k]); find last k with start<=row
            let mut lo = 0usize;
            let mut hi = lens.len();
            let mut acc = 0u64;
            // simple galloping binary search on prefix sums computed on the fly
            // is O(n); instead cache a prefix-sum array at materialize time.
            // For now: linear scan with a cursor is too slow; use the cached
            // starts array added to Materialized.
            let starts = &m.starts;
            let mut a = 0usize;
            let mut b = starts.len();
            while a + 1 < b {
                let mid = (a + b) / 2;
                if starts[mid] <= row {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            a
        };
        let s = m.starts[run as usize];
        let sb = (run as usize) / 64;
        let sb_start = sb * 64;
        let mut acc = m.counts[ch as usize * m.nsuper + sb];
        for k in sb_start..run as usize {
            if m.heads[k] == ch {
                acc += m.lens[k] as u64;
            }
        }
        if m.heads[run as usize] == ch {
            acc += row - s;
        }
        acc
    }

    /// Batched extension of [l, r) by all four DNA bases on the overlay.
    /// Each endpoint's run is located ONCE; all four symbols' counts are
    /// derived from a single superblock walk per endpoint.
    pub fn extend_all_mat(&mut self, m: &Materialized, l: u64, r: u64,
                          out: &mut [(u64, u64); 4]) {
        if l == r {
            for c in out.iter_mut() {
                *c = (l, l);
            }
            return;
        }
        let sigma = self.idx.reader.sigma;
        let mut per_endpoint = |row: u64| -> [u64; 4] {
            if row == 0 {
                return [0; 4];
            }
            if row >= self.idx.reader.n {
                // total[] per raw byte
                let mut t = [0u64; 4];
                for (i, raw) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
                    t[i] = self.idx.total[sigma[*raw as usize] as usize];
                }
                return t;
            }
            // locate run once via starts bisect
            let starts = &m.starts;
            let mut a = 0usize;
            let mut b = starts.len();
            while a + 1 < b {
                let mid = (a + b) / 2;
                if starts[mid] <= row {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            let run = a;
            let s = starts[run];
            let sb = run / 64;
            let sb_start = sb * 64;
            // one pass over the superblock accumulating all four symbols
            let mut acc = [0u64; 4];
            for k in sb_start..run {
                for (i, raw) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
                    if m.heads[k] == sigma[*raw as usize] {
                        acc[i] += m.lens[k] as u64;
                    }
                }
            }
            if m.heads[run] == sigma[b'A' as usize] { acc[0] += row - s; }
            if m.heads[run] == sigma[b'C' as usize] { acc[1] += row - s; }
            if m.heads[run] == sigma[b'G' as usize] { acc[2] += row - s; }
            if m.heads[run] == sigma[b'T' as usize] { acc[3] += row - s; }
            for (i, raw) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
                acc[i] += m.counts[sigma[*raw as usize] as usize * m.nsuper + sb];
            }
            acc
        };
        let cl = per_endpoint(l);
        let cr = per_endpoint(r);
        for (slot, raw) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
            let sym = sigma[*raw as usize];
            if sym == 0 {
                out[slot] = (u64::MAX, u64::MAX);
            } else {
                let base = self.idx.c[sym as usize];
                out[slot] = (base + cl[slot], base + cr[slot]);
            }
        }
    }
}
""")
    print(f'vendored {len(FILES)} files with {len(PATCHES)} patches + extend_all + materialize into {DST}')
    print(f'vendored {len(FILES)} files with {len(PATCHES)} patches + extend_all + materialize into {DST}')


if __name__ == '__main__':
    main()
