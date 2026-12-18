// PAM-anchored approximate search over Movi's move structure using a
// COMPOSITION-FAMILY search scheme (per-part cumulative error windows),
// following the search-scheme architecture of Columba (searchstrategy.h /
// search_schemes/) adapted to CRISPRapido's PAM-first, bulge-aware
// semantics and to our two-index (forward + byte-reversed corpus) Movi
// setup.
//
// Why this scheme family: our searches must stay PAM-rooted (the proximal
// anchor is the only tractable root at genome scale) and unidirectional
// (prepend-only backward extension -- the only Movi primitive validated
// against brute force).  For unidirectional search the complete scheme
// family is: one search per ops distribution d = (d_0..d_{p-1}) over the
// parts, where the search for d prunes unless the cumulative op count
// after leaving part j equals the suffix sum of d.  Every DFS alignment
// path has exactly one such distribution, so the union of searches is
// provably exhaustive (no pigeonhole gap), and each search is heavily
// pruned at part boundaries.  This mirrors what Columba's Search objects
// express ({order, L, U} with cumulative windows); the composition family
// is the unidirectional-restricted complete set (Columba's own fallback
// for patterns too short for its bidirectional schemes -- our 20-mers are
// exactly that case at pangenome scale, where distal anchors are too weak
// to root a search).
//
// Semantics preserved verbatim from the validated poc.cpp / poc_movi.cpp:
//   - PAM seed root (anchor base + 2-char PAM, exact), both strands,
//   - the walk's op machine: '=' 'X' 'I' (RNA bulge) 'D' (DNA bulge),
//     gap_state 0/1/2 single contiguous bulge event of length < maxgap,
//   - mm cap, match-fraction prune, emit recheck against the raw FASTA,
//   - the representative rule (min by (mm+ins+del, mm, cigar, start)).
// Ops are attributed, at application time, to the part containing the next
// guide char to be consumed ('D' ops thus sit at the left edge of that
// part); trailing 'D' ops after the last guide char form a virtual extra
// part.  The union over distributions therefore covers every path the DFS
// generates, and outputs are expected byte-identical (differential-gated).
//
// Usage:
//   poc_movi_scheme FW_DIR REV_DIR REF.fa GUIDES.fa MAXMM MAXGAP
//                   MIN_MATCH_FRACTION [PAM MAX_BULGE_EVENTS [NPARTS]]
// Env: POC_SCHEME_MAXSEARCHES (safety cap), POC_SCHEME_QUIET=1 (no per-guide
//      lines).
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
#include <functional>
#include <tuple>
#include <vector>

#include <sys/resource.h>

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

struct Hit { std::string guide, contig, cigar, pam; char strand;
             size_t start, end, anchor; int mm, ins, del, matches; };

// ---------------------------------------------------------------------------
// OwnSA: identical to poc_movi.cpp (LF-cycle walk, self-validated, disk
// cache). See the baseline POC for the rationale (upstream get_SA_entries
// wrap bug).
// ---------------------------------------------------------------------------
struct OwnSA {
    unsigned rate = 100;
    bool full = false;
    std::vector<unsigned int> sa_full;
    std::vector<unsigned long long> sample;
    unsigned long long tot_len = 0;
    uint64_t zero_row = 0;
    unsigned long long zero_pos = 0;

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
        std::vector<char> seen(tot_len, 0);
        for (auto v : table) {
            if (v >= tot_len || seen[v])
                throw std::runtime_error("SA table not a permutation; index inconsistent");
            seen[v] = 1;
        }
        if (tot_len <= 4200000000ULL) {
            full = true;
            sa_full = std::move(table);
            if (!cache_path.empty()) save(cache_path, true);
            return;
        }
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

// ---------------------------------------------------------------------------
// Scheme search: PAM-rooted composition-family walk.
// ---------------------------------------------------------------------------
// Exact backward match of a short string R (PAM seed) in corpus mv.
static MoveInterval seed_interval(MoveStructure& mv, const std::string& R) {
    MoveQuery mq(R);
    int32_t pos = static_cast<int32_t>(R.size()) - 1;
    uint64_t match_len = 0;
    MoveInterval iv = mv.initialize_backward_search(mq, pos, match_len);
    bool ok = !MoveInterval(iv).is_empty();
    for (int k = static_cast<int>(R.size()) - 2; ok && k >= 0; --k)
        ok = mv.backward_search_step(R[k], iv);
    if (!ok) { MoveInterval e; e.make_empty(); return e; }
    return iv;
}

struct SchemeSearch {
    MoveStructure& mv;
    const OwnSA& sa;
    const std::vector<unsigned long long>& ends;
    std::vector<Seq>& ref;
    std::string name, guide, requested_pam; char strand;
    int maxmm, maxgap; double fraction;

    // parts: part 0 = distal (guide start) ... part p-1 = proximal (PAM side)
    int p = 0;
    std::vector<int> pbegin;              // size p+1: begin of each part; pbegin[p] = m
    std::vector<int> partof;              // per guide index
    std::vector<int> target;              // size p+1: target[j] = cumulative op
                                          // count required when leaving part j
                                          // (index p = virtual trailing part)
    std::vector<int> dcur;                // current distribution (scratch)

    // instrumentation
    long long states = 0, terminals = 0, cells = 0, rechecks = 0;
    long long searches = 0;
    double emit_enum_ns = 0, locate_ns = 0, verify_ns = 0, output_ns = 0;
    std::map<std::tuple<std::string, char, size_t>, Hit> hits;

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

    // Recheck one candidate against the raw FASTA.  wstart = window start
    // (0-based, doc coordinates); window = [wstart, wstart+span).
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

    // Locate every BWT cell of the terminal interval and recheck.
    // The terminal interval lives in this strand's primary corpus (pure
    // backward searches only in this version).  wstart conversion:
    //   '+' : matched string = [window][anchor+PAM]  -> wstart = y
    //   '-' : matched string (in the reversed corpus) starts at
    //         doc_len - end, so wstart = doc_len - y - span
    void emit(const MoveInterval& iv, int span, int ins, int del,
              std::string ops) {
        ++terminals;
        double t0 = now_ns();
        std::reverse(ops.begin(), ops.end());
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
            size_t lo = 0, hi = ends.size() - 1;
            while (lo < hi) {
                size_t mid = (lo + hi + 1) / 2;
                if (ends[mid - 1] <= p) lo = mid; else hi = mid - 1;
            }
            size_t doc_len = ends[lo] - (lo ? ends[lo - 1] : 0);
            size_t y = p - (lo ? ends[lo - 1] : 0);
            size_t wstart = strand == '+'
                ? y
                : doc_len - (y + static_cast<size_t>(span));
            recheck(lo, wstart, span, ins, del, ops);
        }
    }

    bool extend(MoveInterval& state, char c, MoveInterval* out) {
        MoveInterval child = state;
        if (!mv.backward_search_step(c, child)) return false;
        *out = child;
        return true;
    }

    // The scheme walk: identical transition machine to the DFS walk, plus
    // per-part cumulative op windows.  total = mm + ins + del.
    // jcur = the part the current guide index i belongs to (p = trailing
    // virtual part when i < 0).
    void walk(MoveInterval state, int i, int mm, int gap_state,
              int gaplen, int ins, int del, int span, int matches,
              std::string ops, int jcur) {
        ++states;
        int total = mm + ins + del;
        if (getenv("POC_SCHEME_TRACE"))
            fprintf(stderr, "TRACE i=%d jcur=%d total=%d target=%d span=%d mm=%d ins=%d del=%d gs=%d gl=%d iv=[%llu,%llu|%llu,%llu]\n",
                    i, jcur, total, target[jcur], span, mm, ins, del, gap_state, gaplen,
                    (unsigned long long)state.run_start, (unsigned long long)state.offset_start,
                    (unsigned long long)state.run_end, (unsigned long long)state.offset_end);
        if (total > target[jcur]) return;
        if (mm > maxmm || !passes_fraction(matches + i + 1)) return;
        if (i < 0) {
            if (total == target[jcur]) emit(state, span, ins, del, ops);
            // trailing DNA-bulge ops only (all must be 'D', attributed to
            // the virtual trailing part)
            if (total < target[jcur] && gap_state != 2 && gaplen < maxgap) {
                MoveInterval ch[4]; bool present[4];
                for (int k = 0; k < 4; ++k)
                    present[k] = extend(state, "ACGT"[k], &ch[k]);
                for (int k = 0; k < 4; ++k)
                    if (present[k])
                        walk(ch[k], i, mm, 1, gaplen + 1, ins, del + 1,
                             span + 1, matches, ops + 'D', jcur);
            }
            return;
        }
        // 'D': extra text char, no guide char consumed (DNA bulge).
        // i does not move: the op stays inside part jcur.
        int jnext = (i - 1 >= 0) ? partof[i - 1] : p;
        MoveInterval ch[4];
        bool present[4];
        for (int k = 0; k < 4; ++k)
            present[k] = extend(state, "ACGT"[k], &ch[k]);
        if (gap_state != 2 && gaplen < maxgap) {
            for (int k = 0; k < 4; ++k)
                if (present[k])
                    walk(ch[k], i, mm, 1, gaplen + 1, ins, del + 1, span + 1,
                         matches, ops + 'D', jcur);
        }
        // 'I': guide char consumed, no text (RNA bulge).  The op belongs to
        // part jcur; if consuming char i leaves part jcur, the exit window
        // must hold with this op included.
        if (gap_state != 2 && gaplen < maxgap) {
            int jj = jnext;
            int total_child = total + 1;
            if (jj != jcur ? total_child == target[jcur]
                           : total_child <= target[jcur])
                walk(state, i - 1, mm, 1, gaplen + 1, ins + 1, del, span,
                     matches, ops + 'I', jj);
        }
        char expected = strand == '+' ? guide[i] : comp(guide[i]);
        for (int k = 0; k < 4; ++k) {
            if (present[k]) {
                char c = "ACGT"[k];
                int mch = (c != expected) ? 1 : 0;
                int total_child = total + mch;
                if (jnext != jcur ? total_child == target[jcur]
                                  : total_child <= target[jcur])
                    walk(ch[k], i - 1, mm + mch, gap_state ? 2 : 0, gaplen,
                         ins, del, span + 1, matches + !mch,
                         ops + (mch ? 'X' : '='), jnext);
            }
        }
    }

    void run_search(const MoveInterval* roots, int nroots, long long maxsearches) {
        if (maxsearches >= 0 && searches >= maxsearches) return;
        ++searches;
        for (int r = 0; r < nroots; ++r) {
            if (MoveInterval(roots[r]).is_empty()) continue;
            walk(roots[r], static_cast<int>(guide.size()) - 1, 0, 0, 0, 0,
                 0, 0, 0, "", p - 1);
        }
    }

    // Enumerate distributions (d_trailing, d_0..d_{p-1} with d_{p-1} chosen
    // first) and run one search per distribution.
    long long maxsearches = -1;   // safety cap (set from env in main)

    void run(const MoveInterval* roots, int nroots, int K) {
        dcur.assign(p + 1, 0);
        // Enumerate distributions over parts p-1 (proximal) down to 0, then
        // the virtual trailing part; one search per distribution.
        std::function<void(int, int)> enum_rec = [&](int j, int rem) {
            if (j < 0) {
                // trailing ops: enumerate 0..min(rem, maxgap) (the event
                // machine caps trailing 'D' ops at one event of < maxgap)
                int cap = std::min(rem, maxgap);
                for (int v = 0; v <= cap; ++v) {
                    dcur[p] = v;
                    // target[j] = suffix sum over real parts (ops
                    // attributed to parts j..p-1); the trailing part's
                    // target = the full sum (checked at emit).
                    int suf = 0;
                    for (int t = p - 1; t >= 0; --t) { suf += dcur[t]; target[t] = suf; }
                    target[p] = suf + dcur[p];
                    run_search(roots, nroots, maxsearches);
                }
                return;
            }
            int cap = std::min(rem, (pbegin[j + 1] - pbegin[j]) + maxgap);
            for (int v = 0; v <= cap; ++v) {
                dcur[j] = v;
                enum_rec(j - 1, rem - v);
            }
        };
        enum_rec(p - 1, K);
    }
};

// ---------------------------------------------------------------------------
// Split-budget two-sided scheme ("pigeon with split budgets"):
//   search (j, e_l, e_r): part j must match EXACTLY (the anchor); the guide
//   chars left of the anchor carry <= e_l ops, the chars right of it (plus
//   the PAM, matched exactly at the end) carry <= e_r ops, e_l + e_r <= K.
//   Completeness: any alignment with <= K ops has an op-free part j*
//   (K < number of parts); the search (j*, its left-op sum, its right-op
//   sum) covers it.  Per-search cost = two half-tries around a shared exact
//   anchor instead of one full-pattern neighborhood.
//
//   Bidirectional extension on the two-index setup: the anchor interval is
//   materialized in BOTH corpora (primary = fw for '+', rev-corpus for '-';
//   secondary = the mirror corpus; the two occurrence sets correspond 1:1
//   via the per-record byte reversal).  The left phase extends the primary
//   interval by prepending (validated backward_search_step); at the single
//   direction switch the secondary interval is rebuilt for each surviving
//   state by re-matching the byte-reversed matched string (O(|w|), once per
//   survivor); the right phase then extends the secondary interval by
//   prepending in the mirrored corpus = appending on the original text.
// ---------------------------------------------------------------------------
struct SplitSearch {
    MoveStructure& mvP;                    // primary corpus structure
    MoveStructure& mvS;                    // secondary (mirror) corpus structure
    const OwnSA& saP;
    const OwnSA& saS;
    const std::vector<unsigned long long>& endsP;
    const std::vector<unsigned long long>& endsS;
    std::vector<Seq>& ref;
    std::string name, guide, requested_pam; char strand;
    int maxmm, maxgap; double fraction;

    int p = 0;
    std::vector<int> pbegin;
    long long searches = 0, states = 0, terminals = 0, cells = 0, rechecks = 0;
    double emit_enum_ns = 0, locate_ns = 0, verify_ns = 0, output_ns = 0;
    std::map<std::tuple<std::string, char, size_t>, Hit> hits;

    bool fraction_ok(int matches) const {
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

    char expected(int i) const {
        return strand == '+' ? guide[i] : comp(guide[i]);
    }

    // Recheck one candidate (wstart = window start, doc coordinates).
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

    // Locate all BWT cells of a terminal interval and recheck.
    // side 0 = primary corpus row; side 1 = secondary corpus row.
    void emit(const MoveInterval& iv, int side, int span, int ins, int del,
              const std::string& ops_window_order) {
        ++terminals;
        double t0 = now_ns();
        MoveStructure& mv = side == 0 ? mvP : mvS;
        const OwnSA& sa = side == 0 ? saP : saS;
        const auto& ends = side == 0 ? endsP : endsS;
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
            unsigned long long pos = sa.locate(mv, cell.first, cell.second);
            locate_ns += now_ns() - t1;
            size_t lo = 0, hi = ends.size() - 1;
            while (lo < hi) {
                size_t mid = (lo + hi + 1) / 2;
                if (ends[mid - 1] <= pos) lo = mid; else hi = mid - 1;
            }
            size_t doc_len = ends[lo] - (lo ? ends[lo - 1] : 0);
            size_t y = pos - (lo ? ends[lo - 1] : 0);
            size_t wstart;
            if (side == 0) {
                // primary row: matched string = [window][PAM image];
                // '+' : matched string starts at the window start
                // '-' : matched string (mirrored corpus) starts at
                //       doc_len - end  =>  wstart = doc_len - y - span
                wstart = strand == '+' ? y : doc_len - (y + static_cast<size_t>(span));
            } else {
                // secondary row: matched string = byte-reverse of
                // [window][PAM image];
                // '+' : starts at doc_len - (wstart+span+3)
                // '-' : starts at wstart - 3
                wstart = strand == '+'
                    ? doc_len - (y + static_cast<size_t>(span) + 3)
                    : y + 3;
            }
            recheck(lo, wstart, span, ins, del, ops_window_order);
        }
    }

    bool extend(MoveStructure& mv, MoveInterval state, char c,
                MoveInterval* out) {
        MoveInterval child = state;
        if (!mv.backward_search_step(c, child)) return false;
        *out = child;
        return true;
    }

    // Exact backward match of string R in corpus mv; empty interval on
    // failure.
    MoveInterval match_exact(MoveStructure& mv, const std::string& R) {
        MoveQuery mq(R);
        int32_t pos = static_cast<int32_t>(R.size()) - 1;
        uint64_t match_len = 0;
        MoveInterval iv = mv.initialize_backward_search(mq, pos, match_len);
        bool ok = !MoveInterval(iv).is_empty();
        for (int k = static_cast<int>(R.size()) - 2; ok && k >= 0; --k)
            ok = mv.backward_search_step(R[k], iv);
        if (!ok) { MoveInterval e; e.make_empty(); return e; }
        return iv;
    }

    // ---- left phase: primary corpus, guide indices hi..0 consumed by
    // prepending (i descends).  Terminal states (i<0) continue with the
    // right phase (via the switch) and/or trailing DNA-bulge ops.
    // lops = ops used inside the left phase (window: <= e_l).
    // opsL = left-phase ops in consumption order (= reverse window order).
    // w = matched string so far in primary coordinates ([left ext][anchor]).
    // janchor = the anchor part index; right0 = first guide index of the
    // right region; e_r = right budget.  final = true when this left phase
    // is the LAST phase (anchor = most proximal part: emit at i<0).
    void walkL(MoveInterval iv, int i, int mm, int gs, int gl, int ins,
               int del, int span, int matches, int lops, int e_l,
               const std::string& opsL, const std::string& w, int janchor,
               int e_r, bool final, const std::string& anchor_ops) {
        ++states;
        if (getenv("POC_SCHEME_TRACE"))
            fprintf(stderr, "L i=%d lops=%d w=%s iv=[%llu,%llu|%llu,%llu] span=%d\n",
                    i, lops, w.c_str(), (unsigned long long)iv.run_start,
                    (unsigned long long)iv.offset_start, (unsigned long long)iv.run_end,
                    (unsigned long long)iv.offset_end, span);
        if (lops > e_l) return;
        size_t m = guide.size();
        int remaining = i + 1 + (final ? 0
                            : static_cast<int>(m) - pbegin[janchor + 1]);
        if (mm > maxmm || !fraction_ok(matches + remaining))
            return;
        if (i < 0) {
            std::string ops_fwd = opsL;
            std::reverse(ops_fwd.begin(), ops_fwd.end());
            if (final) {
                emit(iv, 0, span, ins, del, ops_fwd + anchor_ops);
            } else {
                // switch: close an open event at the anchor (matched chars
                // were consumed before this phase started, so an event open
                // at the left terminal is closed by them)
                int gs2 = gs != 0 ? 2 : 0;
                std::string ops = ops_fwd + anchor_ops;
                std::string rw(w.rbegin(), w.rend());
                MoveInterval sec = match_exact(mvS, rw);
                if (MoveInterval(sec).is_empty()) {
                    // w occurs only across a document boundary in the
                    // concatenated primary text; such states have no mirror
                    // occurrence in the per-record-reversed corpus and can
                    // never yield a valid (single-document) hit.  Drop.
                    if (getenv("POC_SCHEME_TRACE"))
                        fprintf(stderr, "REBUILD DROP strand=%c w=%s\n", strand, w.c_str());
                } else {
                    walkR(sec, pbegin[janchor + 1], mm, gs2, gl, ins, del, span,
                          matches, 0, e_r, ops);
                }
            }
            // trailing DNA-bulge ops (left side)
            if (gs != 2 && gl < maxgap) {
                MoveInterval ch[4]; bool present[4];
                for (int k = 0; k < 4; ++k)
                    present[k] = extend(mvP, iv, "ACGT"[k], &ch[k]);
                for (int k = 0; k < 4; ++k)
                    if (present[k])
                        walkL(ch[k], i, mm, 1, gl + 1, ins, del + 1, span + 1,
                              matches, lops + 1, e_l, opsL + 'D',
                              std::string(1, "ACGT"[k]) + w, janchor, e_r,
                              final, anchor_ops);
            }
            return;
        }
        MoveInterval ch[4]; bool present[4];
        for (int k = 0; k < 4; ++k)
            present[k] = extend(mvP, iv, "ACGT"[k], &ch[k]);
        if (gs != 2 && gl < maxgap) {
            for (int k = 0; k < 4; ++k)
                if (present[k])
                    walkL(ch[k], i, mm, 1, gl + 1, ins, del + 1, span + 1,
                          matches, lops + 1, e_l, opsL + 'D',
                          std::string(1, "ACGT"[k]) + w, janchor, e_r, final,
                          anchor_ops);
        }
        if (gs != 2 && gl < maxgap) {
            walkL(iv, i - 1, mm, 1, gl + 1, ins + 1, del, span, matches,
                  lops + 1, e_l, opsL + 'I', w, janchor, e_r, final,
                  anchor_ops);
        }
        char exp = expected(i);
        for (int k = 0; k < 4; ++k) {
            if (present[k]) {
                char c = "ACGT"[k];
                int mch = (c != exp) ? 1 : 0;
                walkL(ch[k], i - 1, mm + mch, gs ? 2 : 0, gl, ins, del,
                      span + 1, matches + !mch, lops + mch, e_l,
                      opsL + (mch ? 'X' : '='), std::string(1, c) + w,
                      janchor, e_r, final, anchor_ops);
            }
        }
    }

    // ---- right phase: secondary corpus, guide indices t..m-1 consumed by
    // appending (t ascends; the BS step prepends in the mirrored corpus).
    // rops = ops used inside the right phase (window: <= e_r).  At t == m
    // the PAM image is appended exactly (4 anchor-base branches) and the
    // candidate is emitted.
    void walkR(MoveInterval iv, int t, int mm, int gs, int gl, int ins,
               int del, int span, int matches, int rops, int e_r,
               const std::string& ops) {
        ++states;
        if (rops > e_r) return;
        if (mm > maxmm || !fraction_ok(matches + static_cast<int>(guide.size()) - t))
            return;
        size_t m = guide.size();
        if (t == static_cast<int>(m)) {
            // PAM: anchor base (4 branches) + the two requested bases,
            // mirrored into the secondary corpus exactly as the seed does.
            for (char n : std::string("ACGT")) {
                char c1 = strand == '+' ? n : comp(n);
                MoveInterval a, b, c2;
                if (!extend(mvS, iv, c1, &a)) continue;
                char cP0 = strand == '+' ? requested_pam[0] : comp(requested_pam[0]);
                char cP1 = strand == '+' ? requested_pam[1] : comp(requested_pam[1]);
                if (!extend(mvS, a, cP0, &b)) continue;
                if (!extend(mvS, b, cP1, &c2)) continue;
                emit(c2, 1, span, ins, del, ops);
            }
            return;
        }
        MoveInterval ch[4]; bool present[4];
        for (int k = 0; k < 4; ++k)
            present[k] = extend(mvS, iv, "ACGT"[k], &ch[k]);
        if (gs != 2 && gl < maxgap) {
            for (int k = 0; k < 4; ++k)
                if (present[k])
                    walkR(ch[k], t, mm, 1, gl + 1, ins, del + 1, span + 1,
                          matches, rops + 1, e_r, ops + 'D');
        }
        if (gs != 2 && gl < maxgap) {
            walkR(iv, t + 1, mm, 1, gl + 1, ins + 1, del, span, matches,
                  rops + 1, e_r, ops + 'I');
        }
        char exp = expected(t);
        for (int k = 0; k < 4; ++k) {
            if (present[k]) {
                char c = "ACGT"[k];
                int mch = (c != exp) ? 1 : 0;
                walkR(ch[k], t + 1, mm + mch, gs ? 2 : 0, gl, ins, del,
                      span + 1, matches + !mch, rops + mch, e_r,
                      ops + (mch ? 'X' : '='));
            }
        }
    }

    // Run one search: anchor part janchor exact, left budget e_l, right
    // budget e_r.  seeds = the PAM seed intervals (primary corpus) for the
    // j == p-1 case.
    void run_one(int janchor, int e_l, int e_r,
                 const std::vector<MoveInterval>& seeds) {
        ++searches;
        int lo = pbegin[janchor], hi = pbegin[janchor + 1];
        std::string anchor_str;
        for (int x = lo; x < hi; ++x) anchor_str += expected(x);
        std::string anchor_ops(hi - lo, '=');
        if (janchor == p - 1) {
            // root = PAM seed + exact anchor part (primary corpus); the
            // seed already matched [anchor base][PAM] and the anchor part's
            // chars are prepended deterministically (guide index hi-1 .. lo).
            for (auto& seed : seeds) {
                MoveInterval iv = seed;
                bool ok = !MoveInterval(iv).is_empty();
                std::string w = anchor_str;
                for (int x = hi - 1; ok && x >= lo; --x) {
                    MoveInterval nxt;
                    ok = extend(mvP, iv, expected(x), &nxt);
                    if (ok) {
                        iv = nxt;
                        w = expected(x) + w;
                    }
                }
                if (!ok) continue;
                // left phase: guide indices lo-1 .. 0
                walkL(iv, lo - 1, 0, 0, 0, 0, 0, hi - lo, hi - lo, 0, e_l,
                      "", w, janchor, e_r, true, anchor_ops);
            }
        } else {
            MoveInterval root = match_exact(mvP, anchor_str);
            if (MoveInterval(root).is_empty()) return;
            std::string w = anchor_str;
            walkL(root, lo - 1, 0, 0, 0, 0, 0, hi - lo, hi - lo, 0, e_l,
                  "", w, janchor, e_r, false, anchor_ops);
        }
    }

    void run(const std::vector<MoveInterval>& seeds, int K) {
        // anchor = most proximal part: left-only searches
        for (int e_l = 0; e_l <= K; ++e_l)
            run_one(p - 1, e_l, 0, seeds);
        // anchor = any other part: two-sided searches
        for (int j = p - 2; j >= 0; --j)
            for (int e_l = 0; e_l <= K; ++e_l)
                for (int e_r = 0; e_l + e_r <= K; ++e_r)
                    run_one(j, e_l, e_r, seeds);
    }
};

static void print_hit(const Hit& h, size_t glen) {
    std::cout << h.guide << '\t' << h.contig << '\t' << h.strand
              << '\t' << h.start << '\t' << h.end << '\t'
              << h.anchor << '\t' << h.pam << '\t' << h.cigar
              << '\t' << h.mm << '\t' << h.ins << '\t' << h.del
              << '\t' << ((h.ins || h.del) ? 1 : 0) << '\t'
              << h.matches << '\t'
              << (double(h.matches) / glen) << '\n';
}

int main(int argc, char** argv) {
    try {
        if (argc != 8 && argc != 10 && argc != 11) {
            std::cerr << "usage: poc_movi_scheme FW_DIR REV_DIR REF.fa GUIDES.fa "
                         "MAX_MISMATCH MAX_GAP MIN_MATCH_FRACTION "
                         "[PAM MAX_BULGE_EVENTS [NPARTS]]\n";
            return 2;
        }
        auto number = [](const char* x) {
            size_t p = 0; int n = std::stoi(x, &p);
            if (x[p] || n < 0) throw std::runtime_error("limits must be non-negative integers");
            return n;
        };
        int maxmm = number(argv[5]), maxgap = number(argv[6]), maxbulges = argc >= 10 ? number(argv[9]) : 1;
        size_t parsed = 0;
        double fraction = std::stod(argv[7], &parsed);
        if (argv[7][parsed] || !(fraction >= 0.0 && fraction <= 1.0))
            throw std::runtime_error("match fraction must be between 0 and 1");
        std::string pam = argc >= 10 ? argv[8] : "GG";
        for (char& c : pam) c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
        if (pam.size() != 2 || pam.find_first_not_of("ACGT") != std::string::npos)
            throw std::runtime_error("PAM must be exactly two A/C/G/T bases");
        if (maxbulges > 1) throw std::runtime_error("unsupported maximum bulge events: prototype supports only 0 or 1");
        if (maxgap > 2) throw std::runtime_error("unsupported maximum bulge size: prototype supports 0, 1 or 2");
        if (maxbulges == 0) maxgap = 0;
        int nparts = argc == 11 ? number(argv[10]) : 0;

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
        mvF.deserialize(); mvF.deserialize_sampled_SA();
        double t1 = now_ns();
        OwnSA saF; saF.build(mvF, std::string(argv[1]) + "/ownsa.bin");
        double t2 = now_ns();
        mvR.deserialize(); mvR.deserialize_sampled_SA();
        double t3 = now_ns();
        OwnSA saR; saR.build(mvR, std::string(argv[2]) + "/ownsa.bin");
        t2 = now_ns();
        std::cerr << "load: fwd=" << (t1 - t0) / 1e9 << "s rev=" << (t2 - t3) / 1e9 << "s\n";

        bool quiet = getenv("POC_SCHEME_QUIET") != nullptr;
        long long maxsearches = -1;
        { const char* e = getenv("POC_SCHEME_MAXSEARCHES"); if (e) maxsearches = atoll(e); }

        std::cout << "guide\tcontig\tstrand\tstart\tend\tanchor\tpam\tcigar\t"
                     "mismatches\tinserted_guide_bases\tdeleted_guide_bases\t"
                     "bulge_events\tmatch_count\tmatch_fraction\n";

        double search_seconds = 0;
        long long tot_states = 0, tot_terminals = 0, tot_cells = 0, tot_rechecks = 0, tot_searches = 0;
        double tot_enum = 0, tot_locate = 0, tot_verify = 0, tot_output = 0;

        for (auto& g : guides) {
            for (char strand : std::string("+-")) {
                MoveStructure& mv = strand == '+' ? mvF : mvR;
                const OwnSA& sa = strand == '+' ? saF : saR;
                const auto& ends = strand == '+' ? endsF : endsR;
                MoveStructure& mvS2 = strand == '+' ? mvR : mvF;
                const OwnSA& saS2 = strand == '+' ? saR : saF;
                const auto& endsS2 = strand == '+' ? endsR : endsF;
                size_t m = g.second.size();
                int K = maxmm + (maxgap > 0 ? maxgap : 0);
                int pp = nparts > 0 ? nparts : K + 1;
                if (pp > static_cast<int>(m)) pp = static_cast<int>(m);
                if (pp < 1) pp = 1;

                std::vector<MoveInterval> seeds;
                for (char n : std::string("ACGT")) {
                    std::string R;
                    if (strand == '+') R = std::string(1, n) + pam[0] + pam[1];
                    else R = std::string(1, comp(n)) + "CC";
                    MoveInterval iv = seed_interval(mv, R);
                    if (!MoveInterval(iv).is_empty()) seeds.push_back(iv);
                }

                const char* mode = getenv("POC_SCHEME_MODE");
                std::string modestr = mode ? mode : "split";
                double st = now_ns();
                long long st_ = 0, tm_ = 0, ce_ = 0, rc_ = 0, se_count = 0;
                double en_ = 0, lo_ = 0, ve_ = 0, ou_ = 0;
                size_t nhits = 0;
                if (modestr == "comp") {
                    SchemeSearch s{mv, sa, ends, ref, g.first, g.second, pam,
                                   strand, maxmm, maxgap, fraction};
                    { const char* e = getenv("POC_SCHEME_MAXSEARCHES"); if (e) s.maxsearches = atoll(e); }
                    s.p = pp;
                    s.pbegin.assign(pp + 1, 0);
                    for (int j = 0; j < pp; ++j)
                        s.pbegin[j] = static_cast<int>(m * j / pp);
                    s.pbegin[pp] = static_cast<int>(m);
                    s.partof.assign(m, 0);
                    for (int j = 0; j < pp; ++j)
                        for (int x = s.pbegin[j]; x < s.pbegin[j + 1]; ++x)
                            s.partof[x] = j;
                    s.target.assign(pp + 1, 0);
                    s.run(seeds.data(), static_cast<int>(seeds.size()), K);
                    st_ = s.states; tm_ = s.terminals; ce_ = s.cells;
                    rc_ = s.rechecks; se_count = s.searches;
                    en_ = s.emit_enum_ns; lo_ = s.locate_ns;
                    ve_ = s.verify_ns; ou_ = s.output_ns;
                    nhits = s.hits.size();
                    for (auto& kv : s.hits) print_hit(kv.second, m);
                } else {
                    SplitSearch s{mv, mvS2, sa, saS2, ends, endsS2, ref,
                                  g.first, g.second, pam, strand,
                                  maxmm, maxgap, fraction};
                    s.p = pp;
                    s.pbegin.assign(pp + 1, 0);
                    for (int j = 0; j < pp; ++j)
                        s.pbegin[j] = static_cast<int>(m * j / pp);
                    s.pbegin[pp] = static_cast<int>(m);
                    s.run(seeds, K);
                    st_ = s.states; tm_ = s.terminals; ce_ = s.cells;
                    rc_ = s.rechecks; se_count = s.searches;
                    en_ = s.emit_enum_ns; lo_ = s.locate_ns;
                    ve_ = s.verify_ns; ou_ = s.output_ns;
                    nhits = s.hits.size();
                    for (auto& kv : s.hits) print_hit(kv.second, m);
                }
                double se = now_ns() - st;
                search_seconds += se / 1e9;
                tot_states += st_; tot_terminals += tm_; tot_cells += ce_;
                tot_rechecks += rc_; tot_searches += se_count;
                tot_enum += en_; tot_locate += lo_; tot_verify += ve_;
                tot_output += ou_;
                if (!quiet)
                    std::cerr << "per-guide " << g.first << ' ' << strand
                              << " states=" << st_
                              << " searches=" << se_count
                              << " terminals=" << tm_
                              << " cells=" << ce_
                              << " rechecks=" << rc_
                              << " hits=" << nhits
                              << " search_s=" << se / 1e9 << '\n';
            }
        }
        struct rusage ru; getrusage(RUSAGE_SELF, &ru);
        std::cerr << "states=" << tot_states
                  << " searches=" << tot_searches
                  << " search_wall_seconds=" << search_seconds
                  << " terminals=" << tot_terminals
                  << " cells=" << tot_cells
                  << " rechecks=" << tot_rechecks
                  << " enum_s=" << tot_enum / 1e9
                  << " locate_s=" << tot_locate / 1e9
                  << " verify_s=" << tot_verify / 1e9
                  << " out_s=" << tot_output / 1e9
                  << " maxrss_mb=" << ru.ru_maxrss / 1024 << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
