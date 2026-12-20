// Two-phase PAM-anchored search over Movi's move structure.
//
// Phase 1 (window discovery): the validated DFS walk, stripped of per-path
// ops strings, with a visited-state set.  Merging states is SAFE here (unlike
// candidate-path dedup): a window candidate (contig, wstart, span, ins, del)
// depends only on the completion of the state (interval, i, mm, ins, del,
// gap_state, gaplen), never on the prefix path; span and match_count are
// derivable from (i, ins, del, mm).  Every window the plain DFS can reach is
// reached (the prunes are unchanged and admissible).
//
// Phase 2 (path enumeration): for each discovered window, enumerate ALL
// alignment paths (I/D placements with the window's |I|=ins, |D|=del; the
// '='/'X' labels are re-derived by the recheck from the raw FASTA exactly as
// in the DFS).  The candidate set therefore equals the plain DFS's candidate
// set exactly, so the representative rule (min by (mm+ins+del, mm, cigar,
// start)) produces byte-identical output.
//
// Phase 3: the unchanged recheck + representative machinery.
//
// Usage: poc_movi_win FW_DIR REV_DIR REF.fa GUIDES.fa MAXMM MAXGAP
//                  MIN_MATCH_FRACTION [PAM MAX_BULGE_EVENTS]
// Env: POC_WIN_NOSTATS (skip Phase-1 state stats), POC_WIN_TRACE.
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <unordered_set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <sys/resource.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <cerrno>
#include <sys/stat.h>
#include <unistd.h>
#include <sstream>
#include <thread>
#include <atomic>

#include "move_structure.hpp"
#include "move_query.hpp"
#include "movi_options.hpp"

static double now_ns() {
    return std::chrono::duration<double, std::nano>(
        std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct Seq { std::string name, seq; size_t offset; };

static std::vector<Seq> fasta(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open FASTA " + path);
    std::vector<Seq> out; std::string line; size_t offset = 0;
    while (std::getline(f, line)) {
        if (!line.empty() && line[0] == '>') {
            if (!out.empty()) offset += out.back().seq.size();
            out.push_back({line.substr(1, line.find_first_of(" \t") - 1), "", offset});
        } else if (!line.empty()) {
            if (out.empty()) throw std::runtime_error("invalid FASTA");
            for (char c : line)
                if (!isspace(static_cast<unsigned char>(c)))
                    out.back().seq += static_cast<char>(toupper(static_cast<unsigned char>(c)));
        }
    }
    return out;
}

static char comp(char c) {
    switch (c) {
        case 'A': return 'T'; case 'C': return 'G';
        case 'G': return 'C'; case 'T': return 'A';
        case 'N': return 'N';
        default: throw std::runtime_error("guide must be ACGT");
    }
}

static std::vector<unsigned long long> doc_ends(const std::string& dir) {
    std::ifstream f(dir + "/ref.fa.doc_offsets");
    if (!f) throw std::runtime_error("cannot open " + dir + "/ref.fa.doc_offsets");
    std::vector<unsigned long long> v;
    unsigned long long x;
    while (f >> x) v.push_back(x);
    if (v.empty()) throw std::runtime_error("empty doc_offsets");
    return v;
}

// ---------------------------------------------------------------------------
// OwnSA (identical to poc_movi.cpp; see there for rationale).
// ---------------------------------------------------------------------------
struct OwnSA {
    unsigned rate = 100;
    bool full = false;
    std::vector<unsigned int> sa_full;
    std::vector<unsigned long long> sample;
    unsigned long long tot_len = 0;
    uint64_t zero_row = 0;
    unsigned long long zero_pos = 0;
    // row starts owned by this table (needed when the structure's all_p is
    // not populated -- ssa-less indexes); locate() uses these
    std::vector<unsigned long long> own_starts;
    bool use_own_starts = false;
    unsigned long long rowstart(MoveStructure& mv, uint64_t r) const {
        return use_own_starts ? own_starts[r] : mv.row_bwt_start(r);
    }

    void build(MoveStructure& mv, const std::string& cache_path = {},
               bool have_all_p = false) {
        // Row starts: prefer the structure's own all_p (populated by
        // deserialize_sampled_SA when ssa.movi exists); otherwise compute
        // locally (8 B/row transient; required for ssa-less indexes like
        // the distributed one).
        unsigned long long nrows = mv.num_rows();
        const unsigned long long* starts_ptr = nullptr;
        if (have_all_p) {
            tot_len = mv.row_bwt_start(nrows - 1) + mv.get_run_len(nrows - 1);
            starts_ptr = nullptr;
            use_own_starts = false;
        } else {
            own_starts.resize(nrows + 1);
            unsigned long long acc = 0;
            for (unsigned long long i = 0; i < nrows; ++i) {
                own_starts[i] = acc;
                acc += mv.get_run_len(i);
            }
            own_starts[nrows] = acc;
            tot_len = acc;
            starts_ptr = own_starts.data();
            use_own_starts = true;
        }
        if (!cache_path.empty()) {
            std::ifstream f(cache_path, std::ios::binary);
            if (f) {
                char magic[4];
                unsigned long long h[4] = {0,0,0,0};
                unsigned int ufull = 0;
                if (f.read(magic, 4) && std::memcmp(magic, "OSA1", 4) == 0
                    && f.read(reinterpret_cast<char*>(h), sizeof(h))
                    && f.read(reinterpret_cast<char*>(&ufull), sizeof(ufull))
                    && h[0] == tot_len && h[1] == rate) {
                    zero_row = h[2]; zero_pos = h[3];
                    if (ufull) {
                        full = true;
                        sa_full.resize(tot_len);
                        f.read(reinterpret_cast<char*>(sa_full.data()),
                               static_cast<std::streamsize>(tot_len * sizeof(unsigned int)));
                        if (f) return;
                        full = false; sa_full.clear();
                    } else {
                        sample.assign(static_cast<size_t>(tot_len / rate) + 1, 0);
                        f.read(reinterpret_cast<char*>(sample.data()),
                               static_cast<std::streamsize>(sample.size() * sizeof(unsigned long long)));
                        if (f) return;
                        sample.clear();
                    }
                }
                std::cerr << "ownsa cache unusable; rebuilding\n";
            }
        }
        if (tot_len <= 4200000000ULL) {
            // genome scale: full u32 table (4 B/position)
            std::vector<unsigned int> table(tot_len);
            uint64_t idx = 0, off = 0;
            unsigned long long sa = tot_len;
            for (unsigned long long step = 0; step < tot_len; ++step) {
                --sa;
                unsigned long long p = starts_ptr ? starts_ptr[idx] : mv.row_bwt_start(idx);
                p += off;
                if (sa == 0) { zero_row = idx; zero_pos = p; }
                table[p] = static_cast<unsigned int>(sa);
                mv.LF_move(off, idx);
            }
            if (idx != 0 || off != 0)
                throw std::runtime_error("LF cycle did not close; index inconsistent");
            full = true;
            sa_full = std::move(table);
            if (!cache_path.empty()) save(cache_path, true);
            return;
        }
        // pangenome scale (positions > u32 range; a full table would need
        // 4 B x tot_len = 11+ TB): collect rate-spaced samples DURING the
        // single LF-cycle walk, no full table.  Wrap-correct (Movi's own
        // sampler has the +tot_len wrap bug we documented).
        // POC_WIN_SA_TEXT=PATH: also dump the substituted concatenated text
        // in FORWARD order.  sa descends contiguously (tot_len-1 .. 0), so
        // text[sa] = BWT char at the current position writes the file
        // backward-sequentially (block-buffered).
        std::ofstream text_out;
        const char* text_path = getenv("POC_WIN_SA_TEXT");
        const unsigned long long TBUF = 1ULL << 26;   // 64 MB blocks
        std::vector<char> tblock;
        unsigned long long tblock_base = 0;
        if (text_path) {
            text_out.open(text_path, std::ios::binary | std::ios::trunc);
            if (!text_out) throw std::runtime_error("cannot open text dump " + std::string(text_path));
            text_out.seekp(static_cast<std::streamoff>(tot_len - 1));
            text_out.write("\0", 1);
            tblock.assign(TBUF, 0);
            tblock_base = ((tot_len - 1) / TBUF) * TBUF;
        }
        auto text_put = [&](unsigned long long sa, char c) {
            if (!text_out.is_open()) return;
            unsigned long long b = (sa / TBUF) * TBUF;
            if (b != tblock_base) {
                text_out.seekp(static_cast<std::streamoff>(tblock_base));
                text_out.write(tblock.data(), static_cast<std::streamsize>(
                    std::min<unsigned long long>(TBUF, tot_len - tblock_base)));
                tblock_base = b;
            }
            tblock[sa - tblock_base] = c;
        };
        uint64_t idx = 0, off = 0;
        unsigned long long sa = tot_len;
        sample.assign(static_cast<size_t>(tot_len / rate) + 1, 0);
        unsigned long long last_report = 0;
        for (unsigned long long step = 0; step < tot_len; ++step) {
            --sa;
            unsigned long long p = (starts_ptr ? starts_ptr[idx] : mv.row_bwt_start(idx)) + off;
            if (sa == 0) { zero_row = idx; zero_pos = p; }
            if (p % rate == 0) sample[p / rate] = sa;
            if (text_out.is_open()) text_put(sa, mv.get_char(idx));
            if (step - last_report >= 10000000000ULL) {
                last_report = step;
                fprintf(stderr, "walk step=%llu/%llu (%.1f%%) idx=%llu off=%llu\n",
                        step, tot_len, 100.0 * step / tot_len,
                        (unsigned long long)idx, (unsigned long long)off);
                fflush(stderr);
            }
            if (idx >= nrows) {
                fprintf(stderr, "row out of range at step %llu: idx=%llu >= nrows=%llu\n",
                        step, (unsigned long long)idx, nrows);
                fflush(stderr);
                throw std::runtime_error("LF_move produced out-of-range row");
            }
            mv.LF_move(off, idx);
        }
        if (idx != 0 || off != 0)
            throw std::runtime_error("LF cycle did not close; index inconsistent");
        if (text_out.is_open()) {
            text_out.seekp(static_cast<std::streamoff>(tblock_base));
            text_out.write(tblock.data(), static_cast<std::streamsize>(
                std::min<unsigned long long>(TBUF, tot_len - tblock_base)));
            text_out.flush();
            if (!text_out) throw std::runtime_error("text dump write failed");
            std::cerr << "text dump written: " << text_path << "\n";
        }
        full = false;
        if (!cache_path.empty()) save(cache_path, false);
    }

    void save(const std::string& path, bool is_full) const {
        std::ofstream f(path, std::ios::binary | std::ios::trunc);
        if (!f) return;
        unsigned long long h[4] = { tot_len, rate, zero_row, zero_pos };
        unsigned int ufull = is_full ? 1u : 0u;
        f.write("OSA1", 4);
        f.write(reinterpret_cast<const char*>(h), sizeof(h));
        f.write(reinterpret_cast<const char*>(&ufull), sizeof(ufull));
        if (is_full)
            f.write(reinterpret_cast<const char*>(sa_full.data()),
                    static_cast<std::streamsize>(sa_full.size() * sizeof(unsigned int)));
        else
            f.write(reinterpret_cast<const char*>(sample.data()),
                    static_cast<std::streamsize>(sample.size() * sizeof(unsigned long long)));
    }

    unsigned long long locate(MoveStructure& mv, uint64_t row, uint64_t off) const {
        unsigned long long p = rowstart(mv, row) + off;
        if (full) return sa_full[p];
        unsigned long long dist = 0;
        bool wrapped = false;
        while (p % rate != 0) {
            if (p == zero_pos) wrapped = true;
            mv.LF_move(off, row);
            p = mv.row_bwt_start(row) + off;
            ++dist;
            if (dist > 2000000ULL)
                throw std::runtime_error("SA sample walk exceeded bound");
        }
        unsigned long long sa = sample[p / rate] + dist;
        if (wrapped) sa -= tot_len;
        return sa;
    }
};

struct Hit { std::string guide, contig, cigar, pam; char strand;
             size_t start, end, anchor; int mm, ins, del, matches; };

static std::string runlen(const std::string& ops) {
    std::string cigar;
    for (size_t i = 0; i < ops.size();) {
        size_t j = i + 1;
        while (j < ops.size() && ops[j] == ops[i]) ++j;
        cigar += std::to_string(j - i) + ops[i];
        i = j;
    }
    return cigar;
}

// ---------------------------------------------------------------------------
// Phase 3 machinery: recheck + representative (identical to the DFS POC;
// wstart = window start in doc coordinates).
// ---------------------------------------------------------------------------
struct Judge {
    std::vector<Seq>& ref;
    std::string name, guide, requested_pam; char strand;
    int maxmm; double fraction;
    // distributed-index mode (POC_WIN_DIST=1): the concatenated text holds
    // [record, record_rev_comp] pairs (932 docs for 466 entries).  A
    // candidate from an even doc is a '+' hit on entry d/2; from an odd doc
    // a '-' hit on entry d/2 (the rc record carries comp(reverse(text)), so
    // matching the plain guide against it is the '-' alignment; ops
    // positions are unchanged by the complement).  The recheck for the '-'
    // case mirrors the byte-reversed-corpus '-' recheck verbatim.
    bool dist = false;
    const std::vector<std::vector<std::pair<unsigned long long, unsigned long long>>>* nruns = nullptr;
    const char* subst_base = nullptr;          // mmap of subst.dump
    const std::vector<unsigned long long>* entry_lengths = nullptr;   // per entry
    const std::vector<unsigned long long>* entry_prefix = nullptr;    // per doc
    long long rechecks = 0;
    double verify_ns = 0, output_ns = 0;
    std::map<std::tuple<std::string, char, size_t>, Hit> hits;

    bool fraction_ok(int matches) const {
        return (float(matches) / float(guide.size()) * 100.0f)
               >= (float(fraction) * 100.0f);
    }

    // distributed-index recheck: doc d, match start y (0-based within the
    // doc), span/ins/del from the DFS, ops in the DFS's window order.
    // Raw sequence = substituted text (mmap) with Ns restored from the
    // per-entry N-run overlay.  Doc base offsets come from entry_prefix.
    void recheck_dist(size_t d, unsigned long long y, int span, int ins,
                      int del, const std::string& ops) {
        ++rechecks;
        double t0 = now_ns();
        size_t entry = d / 2;
        bool is_rc = (d & 1) != 0;
        unsigned long long L = (*entry_lengths)[entry];
        do {
            // bounds: the DFS matched span+3 chars starting at y
            if (y + static_cast<unsigned long long>(span) + 3 > L) break;
            size_t wstart = is_rc
                ? static_cast<size_t>(L - (y + span))   // forward window start
                : static_cast<size_t>(y);
            char strand_c = is_rc ? '-' : '+';
            const char* st = subst_base;
            unsigned long long doc_base = (*entry_prefix)[d];
            unsigned long long woff = is_rc
                ? doc_base + (L - (y + span))            // forward window start
                : doc_base + y;
            // build the raw window (forward orientation, span chars)
            std::string tgt;
            tgt.reserve(span);
            const auto& runs = (*nruns)[entry];
            size_t ri = 0;
            for (int j = 0; j < span; ++j) {
                unsigned long long pos = is_rc
                    ? (L - 1 - (y + j))                  // rc char j -> fw pos
                    : (y + j);
                char c = st[doc_base + (is_rc ? (L - 1 - (y + j)) : (y + j))];
                // restore Ns
                while (ri < runs.size() && runs[ri].first + runs[ri].second <= pos) ++ri;
                if (ri < runs.size() && pos >= runs[ri].first
                    && pos < runs[ri].first + runs[ri].second) c = 'N';
                if (is_rc) c = comp(c);
                tgt += c;
            }
            // PAM: '+' -> forward [wstart+span, +3); '-' -> forward
            // [wstart-3, wstart) revcomp'd
            std::string pam;
            if (!is_rc) {
                if (wstart + span + 3 > L) break;
                for (int j = 0; j < 3; ++j) {
                    unsigned long long pos = wstart + span + j;
                    char c = st[doc_base + pos];
                    const auto& rr = runs;
                    size_t k = 0;
                    while (k < rr.size() && rr[k].first + rr[k].second <= pos) ++k;
                    if (k < rr.size() && pos >= rr[k].first
                        && pos < rr[k].first + rr[k].second) c = 'N';
                    pam += c;
                }
            } else {
                if (wstart < 3) break;
                std::string tmp;
                for (int j = 0; j < 3; ++j) {
                    unsigned long long pos = wstart - 3 + j;
                    char c = st[doc_base + pos];
                    const auto& rr = runs;
                    size_t k = 0;
                    while (k < rr.size() && rr[k].first + rr[k].second <= pos) ++k;
                    if (k < rr.size() && pos >= rr[k].first
                        && pos < rr[k].first + rr[k].second) c = 'N';
                    tmp += c;
                }
                std::reverse(tmp.begin(), tmp.end());
                for (char& c : tmp) c = comp(c);
                pam = tmp;
            }
            if (pam.find_first_not_of("ACGT") != std::string::npos) break;
            if (pam.size() != 3 || pam[1] != requested_pam[0]
                || pam[2] != requested_pam[1]
                || std::string("ACGT").find(pam[0]) == std::string::npos)
                break;
            // N inside the window is allowed (recheck counts it as a
            // mismatch via the column comparison below)
            size_t gi = 0, ti = 0; int true_mm = 0, true_matches = 0;
            bool valid = true; std::string true_ops;
            for (char op : ops) {
                if (op == 'I') {
                    if (gi >= guide.size()) { valid = false; break; }
                    ++gi; true_ops += 'I';
                } else if (op == 'D') {
                    if (ti >= tgt.size()) { valid = false; break; }
                    ++ti; true_ops += 'D';
                } else {
                    if (gi >= guide.size() || ti >= tgt.size()) { valid = false; break; }
                    bool same = guide[gi] == tgt[ti];
                    true_ops += same ? '=' : 'X';
                    true_matches += same ? 1 : 0;
                    true_mm += same ? 0 : 1;
                    ++gi; ++ti;
                }
            }
            if (!valid || gi != guide.size() || ti != tgt.size()
                || true_mm > maxmm || true_matches == 0
                || !fraction_ok(true_matches))
                break;
            Hit h{name, std::to_string(entry), runlen(true_ops), pam, strand_c,
                  fstart_abs(entry, wstart), fstart_abs(entry, wstart) + span,
                  is_rc ? fstart_abs(entry, wstart)
                        : fstart_abs(entry, wstart) + span,
                  true_mm, ins, del, true_matches};
            auto key = std::make_tuple(h.contig, h.strand, h.anchor);
            auto it = hits.find(key);
            bool store = it == hits.end()
                || std::make_tuple(true_mm + ins + del, true_mm, h.cigar, h.start)
                   < std::make_tuple(it->second.mm + it->second.ins + it->second.del,
                                     it->second.mm, it->second.cigar, it->second.start);
            if (store) {
                double to = now_ns();
                hits[key] = h;
                output_ns += now_ns() - to;
            }
        } while (false);
        verify_ns += now_ns() - t0;
    }

    // entry-relative position -> concatenated-subst position of the entry's
    // FORWARD record (for output coordinates)
    unsigned long long fstart_abs(size_t entry, size_t wstart) const {
        return (*entry_prefix)[entry * 2] + wstart;
    }

    void recheck(size_t contig, size_t wstart, int span, int ins, int del,
                 const std::string& ops) {
        ++rechecks;
        double t0 = now_ns();
        const Seq& s = ref[contig];
        do {
            if (wstart + static_cast<size_t>(span) > s.seq.size()) break;
            size_t start = wstart, end = wstart + span;
            size_t anchor = strand == '+' ? end : start;
            std::string pam;
            if (strand == '+') {
                if (end + 3 > s.seq.size()) break;
                pam = s.seq.substr(end, 3);
            } else {
                if (start < 3) break;
                pam = s.seq.substr(start - 3, 3);
            }
            if (pam.find_first_not_of("ACGT") != std::string::npos) break;
            if (strand == '-') {
                std::reverse(pam.begin(), pam.end());
                for (char& c : pam) c = comp(c);
            }
            if (pam.size() != 3 || pam[1] != requested_pam[0]
                || pam[2] != requested_pam[1]
                || std::string("ACGT").find(pam[0]) == std::string::npos)
                break;
            std::string tgt = s.seq.substr(start, span);
            if (tgt.find_first_not_of("ACGTN") != std::string::npos) break;
            if (strand == '-') {
                std::reverse(tgt.begin(), tgt.end());
                for (char& c : tgt) c = comp(c);
            }
            size_t gi = 0, ti = 0; int true_mm = 0, true_matches = 0;
            bool valid = true; std::string true_ops;
            for (char op : ops) {
                if (op == 'I') {
                    if (gi >= guide.size()) { valid = false; break; }
                    ++gi; true_ops += 'I';
                } else if (op == 'D') {
                    if (ti >= tgt.size()) { valid = false; break; }
                    ++ti; true_ops += 'D';
                } else {
                    if (gi >= guide.size() || ti >= tgt.size()) { valid = false; break; }
                    bool same = guide[gi] == tgt[ti];
                    true_ops += same ? '=' : 'X';
                    true_matches += same ? 1 : 0;
                    true_mm += same ? 0 : 1;
                    ++gi; ++ti;
                }
            }
            if (!valid || gi != guide.size() || ti != tgt.size()
                || true_mm > maxmm || true_matches == 0
                || !fraction_ok(true_matches))
                break;
            Hit h{name, s.name, runlen(true_ops), pam, strand, start, end,
                  anchor, true_mm, ins, del, true_matches};
            auto key = std::make_tuple(s.name, strand, anchor);
            auto it = hits.find(key);
            bool store = it == hits.end()
                || std::make_tuple(true_mm + ins + del, true_mm, h.cigar, start)
                   < std::make_tuple(it->second.mm + it->second.ins + it->second.del,
                                     it->second.mm, it->second.cigar, it->second.start);
            if (store) {
                double to = now_ns();
                hits[key] = h;
                output_ns += now_ns() - to;
            }
        } while (false);
        verify_ns += now_ns() - t0;
    }
};

// ---------------------------------------------------------------------------
// Phase 1: window-discovery DFS with a visited-state set.
// ---------------------------------------------------------------------------
static inline uint64_t mix64(uint64_t h, uint64_t x) {
    h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    return h;
}

struct WinSearch {
    MoveStructure& mv;
    const OwnSA& sa;
    const std::vector<unsigned long long>& ends;
    Judge& judge;
    std::string guide; char strand;
    int maxmm, maxgap;

    long long states = 0, dedup_hits = 0, terminals = 0, cells = 0;
    double locate_ns = 0, enum_ns = 0;
    // discovered windows: (contig, wstart, span, ins, del)
    std::set<std::tuple<size_t, size_t, int, int, int>> windows;

    // Exact-state visited table (open addressing, linear probing).  A
    // duplicate means the IDENTICAL state was expanded before; no false
    // drops are possible because the full state is stored and compared.
    struct Slot { uint64_t a, b, c, d, e; bool used; };
    std::vector<Slot> table;
    size_t mask = 0, count = 0;
    bool use_dedup = true;
    int dedup_maxi = 1 << 30;   // dedup only for guide index <= this

    void table_init(size_t cap) {
        size_t c = 1;
        while (c < cap) c <<= 1;
        table.assign(c, {0, 0, 0, 0, 0, false});
        mask = c - 1;
        count = 0;
    }
    void table_grow() {
        std::vector<Slot> old = std::move(table);
        table.assign(old.size() * 2, {0, 0, 0, 0, 0, false});
        mask = table.size() - 1;
        count = 0;
        for (auto& s : old)
            if (s.used) table_insert(s.a, s.b, s.c, s.d, s.e);
    }
    // returns true if the state was fresh (and stores it)
    bool table_insert(uint64_t a, uint64_t b, uint64_t c, uint64_t d, uint64_t e) {
        if (table.empty()) table_init(1 << 20);
        if ((count + 1) * 10 >= table.size() * 7) table_grow();
        uint64_t h = mix64(1469598103934665603ULL, a);
        h = mix64(h, b); h = mix64(h, c); h = mix64(h, d); h = mix64(h, e);
        size_t p = static_cast<size_t>(h) & mask;
        while (true) {
            Slot& s = table[p];
            if (!s.used) {
                s = {a, b, c, d, e, true};
                ++count;
                return true;
            }
            if (s.a == a && s.b == b && s.c == c && s.d == d && s.e == e)
                return false;
            p = (p + 1) & mask;
        }
    }

    bool fraction_ok(int matches) const { return judge.fraction_ok(matches); }

    void walk(MoveInterval iv, int i, int mm, int gs, int gl, int ins,
              int del, int span, int matches) {
        ++states;
        if (use_dedup && i <= dedup_maxi) {
            // span and matches are derivable from (i, ins, del, mm); the
            // exact tuple (interval, i, mm, ins, del, gs, gl) is stored, so
            // a "duplicate" is a true duplicate.
            int glc = gs == 2 ? 0 : gl;
            uint64_t e = (uint64_t(i + 1) << 56) | (uint64_t(mm) << 48)
                       | (uint64_t(ins) << 40) | (uint64_t(del) << 32)
                       | (uint64_t(gs) << 30) | (uint64_t(glc) << 28);
            if (!table_insert(iv.run_start, iv.offset_start, iv.run_end,
                              iv.offset_end, e)) {
                ++dedup_hits;
                return;
            }
        }
        if (mm > maxmm || !fraction_ok(matches + i + 1)) return;
        if (i < 0) {
            emit(iv, span, ins, del);
            if (gs != 2 && gl < maxgap) {
                MoveInterval ch[4]; bool present[4];
                for (int k = 0; k < 4; ++k)
                    present[k] = extend(iv, "ACGT"[k], &ch[k]);
                for (int k = 0; k < 4; ++k)
                    if (present[k])
                        walk(ch[k], i, mm, 1, gl + 1, ins, del + 1, span + 1,
                             matches);
            }
            return;
        }
        MoveInterval ch[4]; bool present[4];
        for (int k = 0; k < 4; ++k)
            present[k] = extend(iv, "ACGT"[k], &ch[k]);
        if (gs != 2 && gl < maxgap) {
            for (int k = 0; k < 4; ++k)
                if (present[k])
                    walk(ch[k], i, mm, 1, gl + 1, ins, del + 1, span + 1,
                         matches);
        }
        if (gs != 2 && gl < maxgap) {
            walk(iv, i - 1, mm, 1, gl + 1, ins + 1, del, span, matches);
        }
        char expected = strand == '+' ? guide[i] : comp(guide[i]);
        for (int k = 0; k < 4; ++k) {
            if (present[k]) {
                char c = "ACGT"[k];
                int mch = (c != expected) ? 1 : 0;
                walk(ch[k], i - 1, mm + mch, gs ? 2 : 0, gl, ins, del,
                     span + 1, matches + !mch);
            }
        }
    }

    bool extend(MoveInterval state, char c, MoveInterval* out) {
        MoveInterval child = state;
        if (!mv.backward_search_step(c, child)) return false;
        *out = child;
        return true;
    }

    void emit(const MoveInterval& iv, int span, int ins, int del) {
        ++terminals;
        double t0 = now_ns();
        std::vector<std::pair<unsigned long long, unsigned long long>> cells_v;
        if (iv.run_start == iv.run_end) {
            for (auto off = iv.offset_start; off <= iv.offset_end; ++off)
                cells_v.emplace_back(iv.run_start, off);
        } else {
            for (auto off = iv.offset_start; off < mv.get_n(iv.run_start); ++off)
                cells_v.emplace_back(iv.run_start, off);
            for (auto k = iv.run_start + 1; k < iv.run_end; ++k)
                for (auto off = 0; off < mv.get_n(k); ++off)
                    cells_v.emplace_back(k, off);
            for (auto off = 0; off <= iv.offset_end; ++off)
                cells_v.emplace_back(iv.run_end, off);
        }
        enum_ns += now_ns() - t0;
        for (auto& cell : cells_v) {
            ++cells;
            double t1 = now_ns();
            unsigned long long p = sa.locate(mv, cell.first, cell.second);
            locate_ns += now_ns() - t1;
            size_t lo = 0, hi = ends.size() - 1;
            while (lo < hi) {
                size_t mid = (lo + hi + 1) / 2;
                if (ends[mid - 1] <= p) lo = mid; else hi = mid - 1;
            }
            size_t doc_len = ends[lo] - (lo ? ends[lo - 1] : 0);
            size_t y = p - (lo ? ends[lo - 1] : 0);
            // skip windows that would extend past the record boundary (see
            // poc_movi.cpp note; invalid single-document hits)
            if (strand == '-' &&
                y + static_cast<size_t>(span) + 3 > doc_len) continue;
            size_t wstart = strand == '+'
                ? y
                : doc_len - (y + static_cast<size_t>(span));
            windows.insert({lo, wstart, span, ins, del});
        }
    }

    void run(const std::vector<MoveInterval>& seeds) {
        for (auto& iv : seeds)
            walk(iv, static_cast<int>(guide.size()) - 1, 0, 0, 0, 0, 0, 0, 0);
    }
};

// ---------------------------------------------------------------------------
// Phase 2: enumerate all I/D placements for a window and recheck each.
// The '=' / 'X' labels are irrelevant (recheck re-derives them), so the
// hypothesis ops use '=' for every paired column.
// ---------------------------------------------------------------------------
// Real Phase-2 implementation (the stub above is unused).
struct PathEnum {
    Judge& judge;
    long long paths = 0;

    // The DFS's gap machine admits at most ONE contiguous I/D run of total
    // length < maxgap... exactly: the run's length is bounded by maxgap and
    // once a paired column follows the run, the event is closed forever.
    // Phase 2 enumerates exactly those patterns.
    void run(size_t contig, size_t wstart, int span, int ins, int del,
             int maxgap) {
        const std::string& guide = judge.guide;
        int m = static_cast<int>(guide.size());
        std::string ops;
        // state: 0 = before event, 1 = in event, 2 = event closed
        std::function<void(int, int, int, int, int, int)> rec =
            [&](int gi, int ti, int il, int dl, int st, int rl) {
            if (gi == m && ti == span) {
                if (il == 0 && dl == 0) {
                    ++paths;
                    judge.recheck(contig, wstart, span, ins, del, ops);
                }
                return;
            }
            if (m - gi < il) return;
            if (span - ti < dl) return;
            // paired column
            if (gi < m && ti < span) {
                ops += '=';
                rec(gi + 1, ti + 1, il, dl, st == 1 ? 2 : st, rl);
                ops.pop_back();
            }
            // gap ops: only before the event or inside it
            if (st != 2 && rl < maxgap) {
                if (gi < m && il > 0) {
                    ops += 'I';
                    rec(gi + 1, ti, il - 1, dl, 1, rl + 1);
                    ops.pop_back();
                }
                if (ti < span && dl > 0) {
                    ops += 'D';
                    rec(gi, ti + 1, il, dl - 1, 1, rl + 1);
                    ops.pop_back();
                }
            }
        };
        rec(0, 0, ins, del, 0, 0);
    }
};

static void load_strand(const std::string& dir, MoveStructure& mv) {
    mv.deserialize();
    mv.deserialize_sampled_SA();
}

int main(int argc, char** argv) {
    try {
        // SA-only mode (before argv checks): POC_WIN_SA_ONLY=DIR
        if (const char* sa_only = getenv("POC_WIN_SA_ONLY")) {
            MoviOptions opt;
            opt.set_index_dir(std::string(sa_only)); opt.set_ftab_k(1);
            opt.set_use_separators(false);
            MoveStructure mv(&opt);
            mv.deserialize();
            bool have_all_p = false;
            {   // the distributed index ships without ssa.movi; we build our
                // own table, so Movi's sampled SA is optional here
                std::ifstream ssa(std::string(sa_only) + "/ssa.movi", std::ios::binary);
                if (ssa) { mv.deserialize_sampled_SA(); have_all_p = true; }
                else std::cerr << "no ssa.movi; skipping (OwnSA builds its own)\n";
            }
            OwnSA sa;
            { const char* e = getenv("POC_WIN_SA_RATE"); if (e) sa.rate = atoi(e); }
            double t0 = now_ns();
            const char* cache = getenv("POC_WIN_SA_CACHE");
            std::string cp = cache ? std::string(cache)
                                   : std::string(sa_only) + "/ownsa.bin";
            int sa_threads = 1;
            { const char* e = getenv("POC_WIN_SA_THREADS"); if (e) sa_threads = std::max(1, atoi(e)); }
            if (sa_threads > 1) {
                // Parallel LF-cycle walk via arc partitioning.
                // The cycle visits BWT positions in LF order; SA decreases by
                // exactly 1 per step; SA[position 0] = TOT-1 (validated).
                // W walkers start at W BWT positions; each walks its cycle
                // arc until it reaches another walker's start; arcs tile the
                // cycle.  SA constants resolve by chaining
                // SA[stop] = SA[start] - arc_len from the anchor SA[0]=TOT-1.
                // Samples: rate-spaced (position, relative sa) pairs, rebased
                // after the chain and written into one ownsa.bin.
                double tw = now_ns();
                unsigned long long nrows = mv.num_rows();
                std::vector<unsigned long long> starts(nrows + 1);
                {
                    unsigned long long acc = 0;
                    for (unsigned long long i = 0; i < nrows; ++i) {
                        starts[i] = acc;
                        acc += mv.get_run_len(i);
                    }
                    starts[nrows] = acc;
                }
                unsigned long long TOT = starts[nrows];
                sa.tot_len = TOT;
                sa.full = false;
                size_t nsamp = static_cast<size_t>(TOT / sa.rate) + 1;
                const size_t HDR = 4 + 4 * 8 + 4;
                std::cerr << "parallel SA walk (arcs): tot_len=" << TOT
                          << " workers=" << sa_threads << "\n";
                std::vector<unsigned long long> qstart(static_cast<size_t>(sa_threads));
                for (int w = 0; w < sa_threads; ++w)
                    qstart[static_cast<size_t>(w)] =
                        (w == 0) ? 0ULL : (TOT / static_cast<unsigned long long>(sa_threads))
                                          * static_cast<unsigned long long>(w);
                std::unordered_map<unsigned long long, int> start_of;
                for (int w = 0; w < sa_threads; ++w)
                    start_of[qstart[static_cast<size_t>(w)]] = w;
                struct ArcResult {
                    unsigned long long steps = 0;
                    int stopped_at = -1;
                    unsigned long long zero_pos = 0;   // SA==0 position ('$' cell)
                    uint64_t zero_row = 0;
                    bool saw_dollar = false;
                    std::vector<std::pair<unsigned long long, unsigned long long>>
                        samples;   // (bwt position, relative sa = steps from q)
                };
                std::vector<ArcResult> arcs(static_cast<size_t>(sa_threads));
                std::vector<std::thread> workers;
                std::mutex errmu;
                std::atomic<int> failures(0);
                std::atomic<unsigned long long> steps_done(0);
                for (int w = 0; w < sa_threads; ++w) {
                    workers.emplace_back([&, w]() {
                        try {
                            unsigned long long q = qstart[static_cast<size_t>(w)];
                            size_t lo = 0, hi = static_cast<size_t>(nrows);
                            while (lo + 1 < hi) {
                                size_t mid = (lo + hi) / 2;
                                if (starts[mid] <= q) lo = mid; else hi = mid;
                            }
                            uint64_t row = static_cast<uint64_t>(lo);
                            uint64_t off = static_cast<uint64_t>(q - starts[lo]);
                            ArcResult& A = arcs[static_cast<size_t>(w)];
                            unsigned long long rel = 0;
                            for (;;) {
                                unsigned long long p = starts[row] + off;
                                auto it = start_of.find(p);
                                if (rel > 0 && it != start_of.end()
                                    && it->second != w) {
                                    A.stopped_at = it->second;
                                    break;
                                }
                                if (p % sa.rate == 0)
                                    A.samples.emplace_back(p, rel);
                                if (!A.saw_dollar && mv.get_char(row) == '$') {
                                    // the unique '$' BWT cell: SA == 0 here
                                    A.saw_dollar = true;
                                    A.zero_pos = p;
                                    A.zero_row = row;
                                }
                                ++rel;
                                if (rel >= TOT) { A.stopped_at = -2; break; }
                                mv.LF_move(off, row);
                                if (row == 0 && off == 0) { A.stopped_at = -2; break; }
                            }
                            A.steps = rel;
                            steps_done.fetch_add(rel);
                        } catch (const std::exception& e) {
                            std::lock_guard<std::mutex> lk(errmu);
                            std::cerr << "walker " << w << " failed: " << e.what() << "\n";
                            ++failures;
                        }
                    });
                }
                for (auto& th : workers) th.join();
                if (failures != 0)
                    throw std::runtime_error("parallel SA walk had failures");
                std::cerr << "walk done: steps=" << steps_done.load()
                          << " wall=" << (now_ns() - tw) / 1e9 << "s\n";
                // ---- chain resolution ----
                // SA[q_w] - steps_w = SA[q_stopped_at]  (mod TOT)
                std::vector<unsigned long long> sa_at(static_cast<size_t>(sa_threads), 0);
                std::vector<char> resolved(static_cast<size_t>(sa_threads), 0);
                resolved[0] = 1; sa_at[0] = TOT - 1;    // anchor: SA[0] = TOT-1
                // build edges: w -> stopped_at with weight steps_w
                bool progress = true;
                while (progress) {
                    progress = false;
                    for (int w = 0; w < sa_threads; ++w) {
                        auto& A = arcs[static_cast<size_t>(w)];
                        if (resolved[static_cast<size_t>(w)]
                            && A.stopped_at >= 0
                            && !resolved[static_cast<size_t>(A.stopped_at)]) {
                            sa_at[static_cast<size_t>(A.stopped_at)] =
                                (sa_at[static_cast<size_t>(w)] + TOT
                                 - (A.steps % TOT)) % TOT;
                            resolved[static_cast<size_t>(A.stopped_at)] = 1;
                            progress = true;
                        }
                        // reverse edge: if the target is resolved, the source is too
                        if (!resolved[static_cast<size_t>(w)]
                            && A.stopped_at >= 0
                            && resolved[static_cast<size_t>(A.stopped_at)]) {
                            sa_at[static_cast<size_t>(w)] =
                                (sa_at[static_cast<size_t>(A.stopped_at)] + A.steps) % TOT;
                            resolved[static_cast<size_t>(w)] = 1;
                            progress = true;
                        }
                    }
                }
                for (int w = 0; w < sa_threads; ++w)
                    if (!resolved[static_cast<size_t>(w)])
                        throw std::runtime_error("SA chain unresolved at walker "
                                                 + std::to_string(w));
                // sanity: total arc length must equal TOT
                unsigned long long tot_steps = 0;
                for (int w = 0; w < sa_threads; ++w)
                    tot_steps += arcs[static_cast<size_t>(w)].steps;
                if (tot_steps != TOT)
                    throw std::runtime_error("arc lengths do not tile the cycle: "
                                             + std::to_string(tot_steps)
                                             + " != " + std::to_string(TOT));
                // ---- wrap marker from the walker that saw '$' ----
                unsigned long long zero_pos = 0; uint64_t zero_row = 0;
                for (int w = 0; w < sa_threads; ++w) {
                    auto& A = arcs[static_cast<size_t>(w)];
                    if (A.saw_dollar) { zero_pos = A.zero_pos; zero_row = A.zero_row; }
                }
                if (!zero_pos)
                    throw std::runtime_error("no walker saw the '$' cell");
                // ---- write ownsa.bin (sampled) ----
                std::ofstream out(cp, std::ios::binary | std::ios::trunc);
                if (!out) throw std::runtime_error("cannot write " + cp);
                char magic[4] = {'O','S','A','1'};
                unsigned long long h[4] = { TOT, sa.rate, zero_row, zero_pos };
                unsigned int ufull = 0;
                out.write(magic, 4);
                out.write(reinterpret_cast<const char*>(h), sizeof(h));
                out.write(reinterpret_cast<const char*>(&ufull), 4);
                std::vector<unsigned long long> sampbuf(nsamp, 0);
                for (int w = 0; w < sa_threads; ++w) {
                    auto& A = arcs[static_cast<size_t>(w)];
                    unsigned long long base = sa_at[static_cast<size_t>(w)];
                    for (auto& [p, rel] : A.samples) {
                        unsigned long long sa_abs = (base + TOT - (rel % TOT)) % TOT;
                        sampbuf[static_cast<size_t>(p / sa.rate)] = sa_abs;
                    }
                    A.samples.clear();
                    A.samples.shrink_to_fit();
                }
                out.write(reinterpret_cast<const char*>(sampbuf.data()),
                          static_cast<std::streamsize>(sampbuf.size() * 8));
                out.close();
                std::cerr << "ownsa (sampled, parallel) written: " << cp
                          << " wall=" << (now_ns() - tw) / 1e9 << "s\n";
                return 0;
            }
            sa.build(mv, cp, have_all_p);
            std::cerr << "ownsa built: tot_len=" << sa.tot_len
                      << " full=" << sa.full
                      << " wall=" << (now_ns() - t0) / 1e9 << "s\n";
            return 0;
        }
        if (argc != 8 && argc != 10) {
            std::cerr << "usage: poc_movi_win FW_DIR REV_DIR REF.fa GUIDES.fa "
                         "MAX_MISMATCH MAX_GAP MIN_MATCH_FRACTION "
                         "[PAM MAX_BULGE_EVENTS]\n";
            return 2;
        }
        auto number = [](const char* x) {
            size_t p = 0; int n = std::stoi(x, &p);
            if (x[p] || n < 0) throw std::runtime_error("limits must be non-negative integers");
            return n;
        };
        int maxmm = number(argv[5]), maxgap = number(argv[6]), maxbulges = argc == 10 ? number(argv[9]) : 1;
        size_t parsed = 0;
        double fraction = std::stod(argv[7], &parsed);
        if (argv[7][parsed] || !(fraction >= 0.0 && fraction <= 1.0))
            throw std::runtime_error("match fraction must be between 0 and 1");
        std::string pam = argc == 10 ? argv[8] : "GG";
        for (char& c : pam) c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
        if (pam.size() != 2 || pam.find_first_not_of("ACGT") != std::string::npos)
            throw std::runtime_error("PAM must be exactly two A/C/G/T bases");
        if (maxbulges > 1) throw std::runtime_error("unsupported maximum bulge events: prototype supports only 0 or 1");
        if (maxgap > 2) throw std::runtime_error("unsupported maximum bulge size: prototype supports 0, 1 or 2");
        if (maxbulges == 0) maxgap = 0;

        auto ref = fasta(argv[3]);
        std::vector<std::pair<std::string, std::string>> guides;
        {
            std::ifstream f(argv[4]);
            if (!f) throw std::runtime_error("cannot open FASTA " + std::string(argv[4]));
            std::string line, name, seq;
            while (std::getline(f, line)) {
                if (!line.empty() && line[0] == '>') {
                    if (!name.empty()) guides.push_back({name, seq});
                    name = line.substr(1, line.find_first_of(" \t") - 1);
                    seq.clear();
                } else if (!line.empty()) {
                    for (char c : line)
                        if (!isspace(static_cast<unsigned char>(c)))
                            seq += static_cast<char>(toupper(static_cast<unsigned char>(c)));
                }
            }
            if (!name.empty()) guides.push_back({name, seq});
        }
        auto endsF = doc_ends(argv[1]);
        auto endsR = doc_ends(argv[2]);
        if (endsF.size() != ref.size() || endsR.size() != ref.size())
            throw std::runtime_error("doc count mismatch vs reference");

        MoviOptions optF, optR;
        optF.set_index_dir(std::string(argv[1])); optF.set_ftab_k(1);
        optF.set_use_separators(false);
        optR.set_index_dir(std::string(argv[2])); optR.set_ftab_k(1);
        optR.set_use_separators(false);
        MoveStructure mvF(&optF), mvR(&optR);
        double t0 = now_ns();
        load_strand(argv[1], mvF);
        OwnSA saF; saF.build(mvF, std::string(argv[1]) + "/ownsa.bin");
        double t1 = now_ns();
        load_strand(argv[2], mvR);
        OwnSA saR; saR.build(mvR, std::string(argv[2]) + "/ownsa.bin");
        double t2 = now_ns();
        std::cerr << "load: fwd=" << (t1 - t0) / 1e9 << "s rev=" << (t2 - t1) / 1e9 << "s\n";

        bool quiet = getenv("POC_WIN_QUIET") != nullptr;
        bool noddedup = getenv("POC_WIN_NODEDUP") != nullptr;

        std::cout << "guide\tcontig\tstrand\tstart\tend\tanchor\tpam\tcigar\t"
                     "mismatches\tinserted_guide_bases\tdeleted_guide_bases\t"
                     "bulge_events\tmatch_count\tmatch_fraction\n";

        double search_seconds = 0, path_seconds = 0;
        double tot_locate = 0, tot_enum = 0, tot_verify = 0, tot_output = 0;

        int nthreads = 1;
        { const char* e = getenv("POC_WIN_THREADS"); if (e) nthreads = std::max(1, atoi(e)); }

        // work items = (guide index, strand); results kept per item so the
        // output order is deterministic and identical to the serial run.
        struct ItemResult {
            long long states = 0, dedup = 0, terminals = 0, cells = 0;
            long long windows = 0, paths = 0, rechecks = 0;
            double search_s = 0, path_s = 0, locate_ns = 0, enum_ns = 0;
            double verify_ns = 0, output_ns = 0;
            std::vector<Hit> hits;
            std::vector<std::string> lines;
        };
        size_t nitems = guides.size() * 2;
        std::vector<ItemResult> results(nitems);
        std::atomic<size_t> next_item(0);
        std::atomic<long long> tot_states(0), tot_dedup(0), tot_terminals(0), tot_cells(0);
        std::atomic<long long> tot_windows(0), tot_paths(0), tot_rechecks(0);

        auto worker = [&](size_t thread_idx) {
            for (;;) {
                size_t it = next_item.fetch_add(1);
                if (it >= nitems) break;
                size_t gidx = it / 2;
                char strand = (it % 2) ? '-' : '+';
                auto& g = guides[gidx];
                MoveStructure& mv = strand == '+' ? mvF : mvR;
                const OwnSA& sa = strand == '+' ? saF : saR;
                const auto& ends = strand == '+' ? endsF : endsR;

                Judge judge{ref, g.first, g.second, pam, strand, maxmm, fraction};
                WinSearch ws{mv, sa, ends, judge, g.second, strand, maxmm, maxgap};
                ws.use_dedup = !noddedup;
                { const char* e = getenv("POC_WIN_DEDUP_MAXI"); if (e) ws.dedup_maxi = atoi(e); }

                std::vector<MoveInterval> seeds;
                for (char n : std::string("ACGT")) {
                    std::string R;
                    if (strand == '+') R = std::string(1, n) + pam[0] + pam[1];
                    else R = std::string(1, comp(n)) + "CC";
                    MoveQuery mq(R);
                    int32_t pos = static_cast<int32_t>(R.size()) - 1;
                    uint64_t match_len = 0;
                    MoveInterval iv = mv.initialize_backward_search(mq, pos, match_len);
                    bool ok = !MoveInterval(iv).is_empty();
                    for (int k = static_cast<int>(R.size()) - 2; ok && k >= 0; --k)
                        ok = mv.backward_search_step(R[k], iv);
                    if (ok) seeds.push_back(iv);
                }

                double st = now_ns();
                ws.run(seeds);
                double se = now_ns() - st;

                PathEnum pe{judge};
                double pt = now_ns();
                for (auto& w : ws.windows)
                    pe.run(std::get<0>(w), std::get<1>(w), std::get<2>(w),
                           std::get<3>(w), std::get<4>(w), maxgap);
                double pe_s = now_ns() - pt;

                ItemResult& r = results[it];
                r.states = ws.states; r.dedup = ws.dedup_hits;
                r.terminals = ws.terminals; r.cells = ws.cells;
                r.windows = static_cast<long long>(ws.windows.size());
                r.paths = pe.paths; r.rechecks = judge.rechecks;
                r.search_s = se / 1e9; r.path_s = pe_s / 1e9;
                r.locate_ns = ws.locate_ns; r.enum_ns = ws.enum_ns;
                r.verify_ns = judge.verify_ns; r.output_ns = judge.output_ns;
                for (auto& kv : judge.hits) {
                    auto& h = kv.second;
                    std::string line;
                    line.reserve(160);
                    line += h.guide; line += '\t'; line += h.contig; line += '\t';
                    line += h.strand; line += '\t';
                    line += std::to_string(h.start); line += '\t';
                    line += std::to_string(h.end); line += '\t';
                    line += std::to_string(h.anchor); line += '\t';
                    line += h.pam; line += '\t'; line += h.cigar; line += '\t';
                    line += std::to_string(h.mm); line += '\t';
                    line += std::to_string(h.ins); line += '\t';
                    line += std::to_string(h.del); line += '\t';
                    line += (h.ins || h.del) ? "1" : "0"; line += '\t';
                    line += std::to_string(h.matches); line += '\t';
                    { std::ostringstream fs; fs << (double(h.matches) / g.second.size());
                      line += fs.str(); }
                    r.lines.push_back(std::move(line));
                }
                tot_states.fetch_add(ws.states); tot_dedup.fetch_add(ws.dedup_hits);
                tot_terminals.fetch_add(ws.terminals); tot_cells.fetch_add(ws.cells);
                tot_windows.fetch_add(static_cast<long long>(ws.windows.size()));
                tot_paths.fetch_add(pe.paths); tot_rechecks.fetch_add(judge.rechecks);
            }
        };
        std::vector<std::thread> pool;
        for (int ti = 1; ti < nthreads; ++ti) pool.emplace_back(worker, static_cast<size_t>(ti));
        worker(0);
        for (auto& th : pool) th.join();

        // deterministic output in the serial order
        size_t k = 0;
        for (auto& g : guides) {
            for (char strand : std::string("+-")) {
                ItemResult& r = results[k++];
                search_seconds += r.search_s; path_seconds += r.path_s;
                tot_locate += r.locate_ns; tot_enum += r.enum_ns;
                tot_verify += r.verify_ns; tot_output += r.output_ns;
                if (!quiet)
                    std::cerr << "per-guide " << g.first << ' ' << strand
                              << " states=" << r.states
                              << " dedup=" << r.dedup
                              << " terminals=" << r.terminals
                              << " cells=" << r.cells
                              << " windows=" << r.windows
                              << " paths=" << r.paths
                              << " rechecks=" << r.rechecks
                              << " hits=" << r.lines.size()
                              << " search_s=" << r.search_s
                              << " paths_s=" << r.path_s << '\n';
                for (auto& line : r.lines) std::cout << line << '\n';
            }
        }
        struct rusage ru; getrusage(RUSAGE_SELF, &ru);
        std::cerr << "states=" << tot_states.load()
                  << " dedup_skips=" << tot_dedup.load()
                  << " search_wall_seconds=" << search_seconds
                  << " terminals=" << tot_terminals.load()
                  << " cells=" << tot_cells.load()
                  << " windows=" << tot_windows.load()
                  << " paths=" << tot_paths.load()
                  << " rechecks=" << tot_rechecks.load()
                  << " path_wall_seconds=" << path_seconds
                  << " locate_s=" << tot_locate / 1e9
                  << " enum_s=" << tot_enum / 1e9
                  << " verify_s=" << tot_verify / 1e9
                  << " out_s=" << tot_output / 1e9
                  << " maxrss_mb=" << ru.ru_maxrss / 1024 << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
