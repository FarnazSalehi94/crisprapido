// PAM-first DFS over Movi's move structure (v2.0.0), ported from
// experiments/sxgc_adapter_001/poc/poc_sxgc.cpp with the search logic
// unchanged: same seeds, same walk transitions, same emit recheck and
// representative rule. This is the sxgc architecture (two indexes,
// prepend-only unidirectional extension) re-expressed on Movi, because
// Movi's bidirectional extension (extend_right/extend_bidirectional) proved
// unreliable for our use: on the regular-thresholds index (MODE 6) the
// skip-walk-maintained fw interval diverges from brute force, and on the
// regular index (MODE 3) the path segfaults; Movi's own bidirectional test
// targets a different configuration. Only primitives validated against
// brute force are used: initialize_backward_search, backward_search_step,
// LF_move (count queries match brute force exactly on this index).
//
// v2 (2026-12-16): instrumentation + hoisted loading. Search semantics
// unchanged.
//   - The two MoveStructure indexes are deserialized ONCE per strand and
//     shared across all guides (the structure is read-only during query:
//     LF_move/backward_search_step mutate only their arguments; the only
//     mutations inside Movi are optional log counters we keep disabled).
//   - The own-SA table is built once per strand (unchanged).
//   - Timing/counters (stderr, per guide x strand): DFS states, terminal
//     (emit) calls, BWT cells enumerated, SA locates, rechecks, and ns in
//     emit-enumeration / SA-locate / verify(recheck). POC_MOVI_DEDUP=1 adds
//     a visited-state hash set to measure the duplicate-subtree potential.
//
// Strand mapping (identical to the validated sxgc POC):
//   plus  -> forward index, prepend extension
//   minus -> reversed-corpus index (per-record byte reversal, NOT
//            complemented), prepend extension; the matched string is the
//            reversed image of the true forward window, so the located
//            in-doc offset converts as q = doc_len - (y + m), m = span + 3.
//
// The indexes are built over the Columba-vanilla-substituted text
// (minstd_rand(42) + uniform_int_distribution(0,3); the reversed index over
// the same substituted bytes, reversed per record) via
//   movi-prepare-ref SUBST.fa DIR/ref.fa fw fw     (forward-only, no rc)
//   movi build --fasta DIR/ref.fa --index DIR --skip-prepare --type regular-thresholds
//   movi build-SA --index DIR
//
// Usage: poc_movi FW_DIR REV_DIR REF.fa GUIDES.fa MAXMM MAXGAP
//               MIN_MATCH_FRACTION [PAM MAX_BULGE_EVENTS]
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <unordered_set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <sys/resource.h>
#include <thread>
#include <atomic>
#include <sstream>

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

// doc_offsets: one cumulative end position per record (forward-only index:
// one record per contig), in concatenated-text coordinates, exactly as
// written by movi-prepare-ref. Doc k = contig k.
static std::vector<unsigned long long> doc_ends(const std::string& dir) {
    std::ifstream f(dir + "/ref.fa.doc_offsets");
    if (!f) throw std::runtime_error("cannot open " + dir + "/ref.fa.doc_offsets");
    std::vector<unsigned long long> v;
    unsigned long long x;
    while (f >> x) v.push_back(x);
    if (v.empty()) throw std::runtime_error("empty doc_offsets");
    return v;
}

struct Hit { std::string guide, contig, cigar, pam; char strand;
             size_t start, end, anchor; int mm, ins, del, matches; };

// Our own SA table, built at startup by walking the LF cycle once and
// self-validated. Two reasons not to trust Movi 2.0.0's get_SA_entries:
// (1) upstream bug: its LF-walk to the nearest sampled position does not
//     handle wrapping around the cycle's sentinel, returning SA + tot_len
//     for cells whose walk crosses the wrap (observed exactly +476 on a
//     476-position text);
// (2) we need a wrap-correct, self-checked implementation anyway.
// SA convention (same as Movi's find_sampled_SA_entries, verified
// consistent): BWT position 0 holds SA = tot_len - 1; each LF step
// decrements SA by 1, wrapping after the SA==0 row.
struct OwnSA {
    unsigned rate = 100;
    bool full = false;
    std::vector<unsigned int> sa_full;        // used when full
    std::vector<unsigned long long> sample;   // else: sample[j] = SA at BWT pos j*rate
    unsigned long long tot_len = 0;
    uint64_t zero_row = 0;                    // row whose SA == 0 (wrap marker)
    unsigned long long zero_pos = 0;          // BWT position of that row head

    void build(MoveStructure& mv, const std::string& cache_path = {}) {
        unsigned long long nrows = mv.num_rows();
        std::vector<unsigned long long> starts(nrows);
        unsigned long long acc = 0;
        for (unsigned long long i = 0; i < nrows; ++i) {
            starts[i] = acc;
            acc += mv.get_run_len(i);
        }
        tot_len = acc;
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
        // Walk the cycle once, recording SA for every BWT position.
        std::vector<unsigned int> table(std::min<unsigned long long>(tot_len, ~0u));
        uint64_t idx = 0, off = 0;
        unsigned long long sa = tot_len;
        for (unsigned long long step = 0; step < tot_len; ++step) {
            --sa;
            unsigned long long p = starts[idx] + off;
            if (sa == 0) { zero_row = idx; zero_pos = p; }
            table[p] = static_cast<unsigned int>(sa);
            mv.LF_move(off, idx);
        }
        if (idx != 0 || off != 0)
            throw std::runtime_error("LF cycle did not close; index inconsistent");
        // Sanity: every SA value in [0, tot_len) exactly once.
        std::vector<char> seen(tot_len, 0);
        for (auto v : table) {
            if (v >= tot_len || seen[v])
                throw std::runtime_error("SA table not a permutation; index inconsistent");
            seen[v] = 1;
        }
        if (tot_len <= 4200000000ULL) {         // <= ~16 GB: keep the full table (u32-indexable)
            full = true;
            sa_full = std::move(table);
            if (!cache_path.empty()) save(cache_path, true);
            return;
        }
        // Sampled fallback: every rate-th BWT position, wrap-aware locate.
        sample.assign(static_cast<size_t>(tot_len / rate) + 1, 0);
        for (unsigned long long p = 0; p < tot_len; ++p)
            if (p % rate == 0) sample[p / rate] = table[p];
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
        unsigned long long p = mv.row_bwt_start(row) + off;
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

struct Search {
    MoveStructure& mv;
    const OwnSA& sa;
    const std::vector<unsigned long long>& ends;  // doc end offsets
    std::vector<Seq>& ref;                        // raw reference (emit recheck)
    std::string name, guide, requested_pam; char strand;
    long long states = 0; int maxmm, maxgap; double fraction;
    std::map<std::tuple<std::string, char, size_t>, Hit> hits;
    // instrumentation
    long long terminals = 0, cells = 0, rechecks = 0;
    double emit_enum_ns = 0, locate_ns = 0, verify_ns = 0, output_ns = 0;
    std::unordered_set<uint64_t>* seen_states = nullptr;  // optional dedup study
    long long dup_visits = 0;
    int prox_exact = 0;
    int exact_lo = -1, exact_hi = -1;   // POC_MOVI_PART_EXACT=b:e: guide
                                        // chars [b,e) must match exactly

    bool passes_fraction(int matches) const {
        return (float(matches) / float(guide.size()) * 100.0f)
               >= (float(fraction) * 100.0f);
    }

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

    // Recheck one located concatenated-text position against the raw FASTA.
    void recheck(size_t contig, size_t q, int span, int ins, int del,
                 const std::string& ops) {
        ++rechecks;
        double t0 = now_ns();
        const Seq& s = ref[contig];
        int m = span + 3;
        do {
            if (q + static_cast<size_t>(m) > s.seq.size()) break;
            size_t start = strand == '+' ? q : q + 3,
                   end = strand == '+' ? q + span : q + 3 + span,
                   anchor = strand == '+' ? end : start;
            std::string pam = strand == '+' ? s.seq.substr(end, 3)
                                            : s.seq.substr(q, 3);
            if (pam.find_first_not_of("ACGT") != std::string::npos) break;
            if (strand == '-') {
                std::reverse(pam.begin(), pam.end());
                for (char& c : pam) c = comp(c);
            }
            if (pam.size() != 3 || pam[1] != requested_pam[0]
                || pam[2] != requested_pam[1]
                || std::string("ACGT").find(pam[0]) == std::string::npos)
                break;
            // The index holds substituted bytes at raw-N columns; recompute
            // every aligned column and both eligibility counters from the
            // raw FASTA, exactly like poc.cpp.
            std::string target = s.seq.substr(start, end - start);
            if (target.find_first_not_of("ACGTN") != std::string::npos) break;
            if (strand == '-') {
                std::reverse(target.begin(), target.end());
                for (char& c : target) c = comp(c);
            }
            size_t gi = 0, ti = 0; int true_mm = 0, true_matches = 0;
            bool valid = true; std::string true_ops;
            for (char op : ops) {
                if (op == 'I') {
                    if (gi >= guide.size()) { valid = false; break; }
                    ++gi; true_ops += 'I';
                } else if (op == 'D') {
                    if (ti >= target.size()) { valid = false; break; }
                    ++ti; true_ops += 'D';
                } else {
                    if (gi >= guide.size() || ti >= target.size()) { valid = false; break; }
                    bool same = guide[gi] == target[ti];
                    true_ops += same ? '=' : 'X';
                    true_matches += same ? 1 : 0;
                    true_mm += same ? 0 : 1;
                    ++gi; ++ti;
                }
            }
            if (!valid || gi != guide.size() || ti != target.size()
                || true_mm > maxmm || true_matches == 0
                || !passes_fraction(true_matches))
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

    void emit(const MoveInterval& iv, int span, int ins, int del,
              std::string ops) {
        ++terminals;
        double t0 = now_ns();
        std::reverse(ops.begin(), ops.end());
        int m = span + 3;
        // Enumerate every BWT cell of the interval (inclusive ends), exactly
        // as MoveInterval::count() does.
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
        emit_enum_ns += now_ns() - t0;
        for (auto& cell : cells_v) {
            ++cells;
            double t1 = now_ns();
            unsigned long long p = sa.locate(mv, cell.first, cell.second);
            locate_ns += now_ns() - t1;
            // Map the concatenated-text position to (contig, in-contig
            // offset) via doc_ends (binary search; doc k spans
            // [ends[k-1], ends[k])).
            size_t lo = 0, hi = ends.size() - 1;
            while (lo < hi) {
                size_t mid = (lo + hi + 1) / 2;
                if (ends[mid - 1] <= p) lo = mid; else hi = mid - 1;
            }
            size_t doc_len = ends[lo] - (lo ? ends[lo - 1] : 0);
            size_t y = p - (lo ? ends[lo - 1] : 0);
            // A match whose window would extend past the record boundary is
            // not a valid single-document hit (reachable since the region
            // extractions shortened some records); skip instead of letting
            // the mirror conversion underflow.
            if (strand == '-' && y + static_cast<size_t>(m) > doc_len) continue;
            // Minus strand: the matched string is the reversed image of the
            // true forward window; mirror the offset within the document
            // (same conversion as the sxgc reverse container).
            size_t q = strand == '+' ? y
                                     : doc_len - (y + static_cast<size_t>(m));
            recheck(lo, q, span, ins, del, ops);
        }
    }

    // Prepend one text character (backward extension).
    bool extend(MoveInterval& state, char c, MoveInterval* out) {
        MoveInterval child = state;
        if (!mv.backward_search_step(c, child)) return false;
        *out = child;
        return true;
    }

    static uint64_t mix(uint64_t h, uint64_t x) {
        h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }

    // gap_state: 0 none, 1 in a contiguous I/D event, 2 event closed. Ported
    // verbatim from poc.cpp's walk; the only backend change is the extension
    // primitive (backward_search_step instead of addChar).
    void walk(MoveInterval state, int i, int mm, int gap_state,
              int gaplen, int ins, int del, int span, int matches,
              std::string ops) {
        ++states;
        if (seen_states) {
            uint64_t h = 1469598103934665603ULL;
            h = mix(h, state.run_start); h = mix(h, state.offset_start);
            h = mix(h, state.run_end);   h = mix(h, state.offset_end);
            h = mix(h, (uint64_t)i); h = mix(h, (uint64_t)mm);
            h = mix(h, (uint64_t)gap_state); h = mix(h, (uint64_t)gaplen);
            h = mix(h, (uint64_t)ins); h = mix(h, (uint64_t)del);
            h = mix(h, (uint64_t)span); h = mix(h, (uint64_t)matches);
            if (!seen_states->insert(h).second) { ++dup_visits; return; }
        }
        int mm_cap = (i >= static_cast<int>(guide.size()) - prox_exact
                      || (exact_lo >= 0 && i >= exact_lo && i < exact_hi))
                     ? 0 : maxmm;
        if (mm > mm_cap || !passes_fraction(matches + i + 1)) return;
        if (i < 0) emit(state, span, ins, del, ops);
        MoveInterval ch[4];
        bool present[4];
        for (int k = 0; k < 4; ++k)
            present[k] = extend(state, "ACGT"[k], &ch[k]);
        if (gap_state != 2 && gaplen < maxgap) {
            for (int k = 0; k < 4; ++k)
                if (present[k])
                    walk(ch[k], i, mm, 1, gaplen + 1, ins, del + 1, span + 1,
                         matches, ops + 'D');
        }
        if (i < 0) return;
        if (gap_state != 2 && gaplen < maxgap)
            walk(state, i - 1, mm, 1, gaplen + 1, ins + 1, del, span, matches,
                 ops + 'I');
        char expected = strand == '+' ? guide[i] : comp(guide[i]);
        for (int k = 0; k < 4; ++k) {
            if (present[k]) {
                char c = "ACGT"[k];
                int mch = (c != expected) ? 1 : 0;
                walk(ch[k], i - 1, mm + mch, gap_state ? 2 : 0, gaplen, ins,
                     del, span + 1, matches + !mch, ops + (mch ? 'X' : '='));
            }
        }
    }

    void run() {
        // The query string R is matched from its END leftward (prepend); the
        // seed order below matches poc.cpp's per-strand extend order.
        for (char n : std::string("ACGT")) {
            std::string R;
            if (strand == '+') {
                // fw image of the seed: n  PAM[0] PAM[1]
                R = std::string(1, n) + requested_pam[0] + requested_pam[1];
            } else {
                // reversed-corpus image: prepend 'C', 'C', comp(n) builds
                // comp(n)·C·C in reversed coords (poc_sxgc's exact extend
                // order; the matched string = R read left to right)
                R = std::string(1, comp(n)) + "CC";
            }
            MoveQuery mq(R);
            int32_t pos = static_cast<int32_t>(R.size()) - 1;
            uint64_t match_len = 0;
            MoveInterval iv = mv.initialize_backward_search(mq, pos, match_len);
            bool ok = !iv.is_empty();
            for (int k = static_cast<int>(R.size()) - 2; ok && k >= 0; --k)
                ok = mv.backward_search_step(R[k], iv);
            if (ok) walk(iv, static_cast<int>(guide.size()) - 1, 0, 0, 0, 0,
                         0, 0, 0, "");
        }
    }
};

static void load_strand(const std::string& dir, MoveStructure& mv,
                        double* deserialize_s, double* sa_s) {
    double t0 = now_ns();
    mv.deserialize();
    mv.deserialize_sampled_SA();
    double t1 = now_ns();
    *deserialize_s = (t1 - t0) / 1e9;
    *sa_s = 0.0;
}

int main(int argc, char** argv) {
    try {
        if (argc != 8 && argc != 10) {
            std::cerr << "usage: poc_movi FW_DIR REV_DIR REF.fa GUIDES.fa "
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
        if (ref.empty() || guides.empty())
            throw std::runtime_error("reference and guide FASTA must be nonempty");
        std::set<std::string> ref_names, guide_names;
        for (const auto& s : ref) {
            if (s.name.empty() || s.seq.empty()
                || s.seq.find_first_not_of("ACGTN") != std::string::npos)
                throw std::runtime_error("reference must be nonempty A/C/G/T/N");
            if (!ref_names.insert(s.name).second)
                throw std::runtime_error("duplicate reference name");
        }
        for (const auto& g : guides) {
            if (g.first.empty() || g.second.empty()
                || g.second.find_first_not_of("ACGT") != std::string::npos)
                throw std::runtime_error("guide must be nonempty ACGT");
            if (!guide_names.insert(g.first).second)
                throw std::runtime_error("duplicate guide name");
        }
        auto endsF = doc_ends(argv[1]);
        auto endsR = doc_ends(argv[2]);
        if (endsF.size() != ref.size() || endsR.size() != ref.size())
            throw std::runtime_error("doc count != reference record count; index/reference mismatch");

        // ---- hoisted per-strand loading: deserialize ONCE, share across
        // ---- all guides (the move structure is read-only during query).
        MoviOptions optF, optR;
        optF.set_index_dir(std::string(argv[1])); optF.set_ftab_k(1);
        optF.set_use_separators(false);
        optR.set_index_dir(std::string(argv[2])); optR.set_ftab_k(1);
        optR.set_use_separators(false);
        MoveStructure mvF(&optF), mvR(&optR);
        double desF = 0, saF_s = 0, desR = 0, saR_s = 0;
        double t0 = now_ns();
        mvF.deserialize(); mvF.deserialize_sampled_SA();
        double t1 = now_ns(); desF = (t1 - t0) / 1e9;
        OwnSA saF; saF.build(mvF, std::string(argv[1]) + "/ownsa.bin");
        double t2 = now_ns(); saF_s = (t2 - t1) / 1e9;
        mvR.deserialize(); mvR.deserialize_sampled_SA();
        double t3 = now_ns(); desR = (t3 - t2) / 1e9;
        OwnSA saR; saR.build(mvR, std::string(argv[2]) + "/ownsa.bin");
        double t4 = now_ns(); saR_s = (t4 - t3) / 1e9;
        std::cerr << "load: deserialize fwd=" << desF << "s sa=" << saF_s
                  << "s | rev=" << desR << "s sa=" << saR_s << "s\n";

        std::unordered_set<uint64_t> seenF, seenR;
        const bool dedup = getenv("POC_MOVI_DEDUP") != nullptr;
        const bool quiet = getenv("POC_MOVI_QUIET") != nullptr;

        long long states = 0; double search_seconds = 0;
        long long tot_cells = 0, tot_rechecks = 0, tot_terminals = 0, tot_dups = 0;
        double tot_enum = 0, tot_locate = 0, tot_verify = 0, tot_output = 0;
        std::cout << "guide\tcontig\tstrand\tstart\tend\tanchor\tpam\tcigar\t"
                     "mismatches\tinserted_guide_bases\tdeleted_guide_bases\t"
                     "bulge_events\tmatch_count\tmatch_fraction\n";
        int nthreads = 1;
        { const char* e = getenv("POC_MOVI_THREADS"); if (e) nthreads = std::max(1, atoi(e)); }
        size_t nitems = guides.size() * 2;
        struct DFSResult { std::vector<std::string> lines; long long states = 0; double search_s = 0;
                           long long terminals = 0, cells = 0, rechecks = 0, dups = 0;
                           double enum_ns = 0, locate_ns = 0, verify_ns = 0, output_ns = 0; };
        std::vector<DFSResult> results(nitems);
        std::atomic<size_t> next_item(0);
        auto dworker = [&]() {
            for (;;) {
                size_t it = next_item.fetch_add(1);
                if (it >= nitems) break;
                size_t gidx = it / 2;
                char strand = (it % 2) ? '-' : '+';
                auto& g = guides[gidx];
                MoveStructure& mv = strand == '+' ? mvF : mvR;
                const OwnSA& sa = strand == '+' ? saF : saR;
                const auto& ends = strand == '+' ? endsF : endsR;
                Search s{mv, sa, ends, ref, g.first, g.second, pam, strand, 0,
                         maxmm, maxgap, fraction, {}};
                { const char* e = getenv("POC_MOVI_PROX_EXACT"); s.prox_exact = e ? atoi(e) : 0;
                  e = getenv("POC_MOVI_PART_EXACT"); if (e) { std::string t = e; auto c = t.find(':'); s.exact_lo = atoi(t.substr(0, c).c_str()); s.exact_hi = atoi(t.substr(c + 1).c_str()); } }
                std::unordered_set<uint64_t> local_seen;
                if (dedup) s.seen_states = &local_seen;
                auto started = std::chrono::steady_clock::now();
                s.run();
                DFSResult& r = results[it];
                r.search_s = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - started).count();
                r.states = s.states; r.terminals = s.terminals;
                r.cells = s.cells; r.rechecks = s.rechecks; r.dups = s.dup_visits;
                r.enum_ns = s.emit_enum_ns; r.locate_ns = s.locate_ns;
                r.verify_ns = s.verify_ns; r.output_ns = s.output_ns;
                for (auto& kv : s.hits) {
                    auto& h = kv.second;
                    std::ostringstream line;
                    line << h.guide << '\t' << h.contig << '\t' << h.strand
                         << '\t' << h.start << '\t' << h.end << '\t'
                         << h.anchor << '\t' << h.pam << '\t' << h.cigar
                         << '\t' << h.mm << '\t' << h.ins << '\t' << h.del
                         << '\t' << ((h.ins || h.del) ? 1 : 0) << '\t'
                         << h.matches << '\t'
                         << (double(h.matches) / g.second.size());
                    r.lines.push_back(line.str());
                }
                if (!quiet)
                    std::cerr << "per-guide " << g.first << ' ' << strand
                              << " states=" << s.states
                              << " terminals=" << s.terminals
                              << " cells=" << s.cells
                              << " rechecks=" << s.rechecks
                              << " hits=" << s.hits.size()
                              << " search_s=" << r.search_s
                              << (dedup ? (" dups=" + std::to_string(s.dup_visits)) : "")
                              << '\n';
            }
        };
        std::vector<std::thread> pool;
        for (int ti = 1; ti < nthreads; ++ti) pool.emplace_back(dworker);
        dworker();
        for (auto& th : pool) th.join();
        size_t k = 0;
        for (auto& g : guides) {
            for (char strand : std::string("+-")) {
                DFSResult& r = results[k++];
                search_seconds += r.search_s; states += r.states;
                tot_cells += r.cells; tot_rechecks += r.rechecks;
                tot_terminals += r.terminals; tot_dups += r.dups;
                tot_enum += r.enum_ns; tot_locate += r.locate_ns;
                tot_verify += r.verify_ns; tot_output += r.output_ns;
                for (auto& line : r.lines) std::cout << line << '\n';
            }
        }
        struct rusage ru; getrusage(RUSAGE_SELF, &ru);
        std::cerr << "states=" << states
                  << " search_wall_seconds=" << search_seconds
                  << " terminals=" << tot_terminals
                  << " cells=" << tot_cells
                  << " rechecks=" << tot_rechecks
                  << " enum_s=" << tot_enum / 1e9
                  << " locate_s=" << tot_locate / 1e9
                  << " verify_s=" << tot_verify / 1e9
                  << " out_s=" << tot_output / 1e9
                  << " maxrss_mb=" << ru.ru_maxrss / 1024
                  << (dedup ? (" dup_visits=" + std::to_string(tot_dups)) : "")
                  << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
