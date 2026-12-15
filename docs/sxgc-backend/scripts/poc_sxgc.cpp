// PAM-first DFS over the sxlib C ABI (sxgc's compressed BWT), ported from
// research/pam_anchored_poc/poc.cpp with the search logic unchanged:
// same seeds, same walk transitions, same emit recheck and representative rule.
//
// Strand mapping (validated in Addendum E/F of first_report.md):
//   plus  -> forward container, prepend extension
//   minus -> reversed-reference container, prepend extension; positions
//            converted with p = L - (q + m), m = span + 3.
//
// Differences from poc.cpp are all backend-level:
//   - FMIndex (Columba) is replaced by the two sxgc containers via sxlib;
//   - extension is sx_extend_left (rank move) instead of addChar;
//   - location is sx_locate (sampled-SA LF walk) instead of findSA;
//   - documents come from sx_doc_of/sx_doc_name; the raw reference still
//     comes from the FASTA file (emit's recheck), as in poc.cpp.
//
// Usage: poc_sxgc FORWARD.sxi2 REVERSE.sxi2 REF.fa GUIDES.fa MAXMM MAXGAP
//                 MIN_MATCH_FRACTION [PAM MAXBULGES]
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

extern "C" {
struct SxIndex;
struct SxCtx;
struct SxMat;
SxIndex* sx_open(const char* path);
void sx_free(SxIndex* idx);
unsigned long long sx_corpus_len(SxIndex* idx);
const unsigned char* sx_sigma(SxIndex* idx);
const unsigned long long* sx_c_table(SxIndex* idx);
unsigned long long sx_n(SxIndex* idx);
unsigned long long sx_docs(SxIndex* idx);
long long sx_doc_name(SxIndex* idx, unsigned long long doc, char* buf, size_t cap);
SxCtx* sx_ctx_new(SxIndex* idx);
void sx_ctx_free(SxCtx* ctx);
int sx_extend_left(SxCtx* ctx, unsigned long long l, unsigned long long r,
                   unsigned char raw, unsigned long long* out_l,
                   unsigned long long* out_r);
int sx_extend_all(SxCtx* ctx, unsigned long long l, unsigned long long r,
                  unsigned long long* out /* 8 u64s: (l,r) x A,C,G,T */);
unsigned long long sx_locate(SxCtx* ctx, unsigned long long row);
int sx_search(SxCtx* ctx, const unsigned char* pattern, size_t len,
              unsigned long long* out_l, unsigned long long* out_r);
SxMat* sx_materialize(SxIndex* idx);
void sx_free_mat(SxMat* mat);
int sx_mat_parts(const SxMat* mat, const unsigned char** heads,
                 const unsigned int** lens, const unsigned long long** starts,
                 const unsigned long long** counts, unsigned long long* runs,
                 unsigned long long* nsuper, const unsigned int** counts_full);
int sx_extend_all_mat(SxCtx* ctx, const SxMat* mat, unsigned long long l,
                      unsigned long long r, unsigned long long* out);
void sx_last_error(char* buf, size_t cap);
}

static std::string sx_error() {
    char buf[512];
    sx_last_error(buf, sizeof buf);
    return buf;
}

static bool extend(SxCtx* ctx, unsigned long long l, unsigned long long r,
                   char c, unsigned long long* nl, unsigned long long* nr) {
    return sx_extend_left(ctx, l, r, static_cast<unsigned char>(c), nl, nr) == 0
           && *nl != *nr;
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

struct Hit { std::string guide, contig, cigar, pam; char strand;
             size_t start, end, anchor; int mm, ins, del, matches; };

struct MatParts {
    const unsigned char* heads;
    const unsigned int* lens;
    const unsigned long long* starts;
    const unsigned long long* counts;
    unsigned long long runs, nsuper;
    const unsigned int* counts_full = nullptr;  // per-run per-symbol, if built
    unsigned long long runs_plus1 = 0;
    // C table and sigma for the container, copied once.
    unsigned long long c[256];
    unsigned char sigma[256];
    unsigned long long n;      // BWT rows
    unsigned long long total[256];
    unsigned long long L;      // corpus length
};

// In-C++ batched extension on the materialized columns: one bisect + one
// superblock pass per endpoint, zero FFI in the hot loop.
inline void mat_children(const MatParts& m, unsigned long long l,
                         unsigned long long r, unsigned long long* out) {
    if (l == r) {
        for (int k = 0; k < 4; ++k) out[2*k] = out[2*k+1] = l;
        return;
    }
    auto endpoint = [&](unsigned long long row, unsigned long long acc_out[4]) {
        if (row == 0) { acc_out[0] = acc_out[1] = acc_out[2] = acc_out[3] = 0; return; }
        if (row >= m.n) {
            for (int i = 0; i < 4; ++i) acc_out[i] = m.total[m.sigma["ACGT"[i]]];
            return;
        }
        // bisect starts
        unsigned long long a = 0, b = m.runs + 1;
        while (a + 1 < b) {
            unsigned long long mid = (a + b) / 2;
            if (m.starts[mid] <= row) a = mid; else b = mid;
        }
        unsigned long long run = a, s = m.starts[run];
        unsigned long long sb = run / 64, sb_start = sb * 64;
        unsigned long long acc[4] = {0, 0, 0, 0};
        static const char DNA[5] = "ACGT";
        unsigned long long symidx[4];
        for (int i = 0; i < 4; ++i) symidx[i] = m.sigma[(unsigned char)DNA[i]];
        if (m.counts_full) {
            // O(1): per-symbol cumulative before this run, plus this run's
            // rows before `row`.
            for (int i = 0; i < 4; ++i)
                acc[i] = m.counts_full[i * m.runs_plus1 + run];
            unsigned char hr = m.heads[run];
            unsigned long long inrun = row - s;
            for (int i = 0; i < 4; ++i)
                if (hr == symidx[i]) acc[i] += inrun;
            for (int i = 0; i < 4; ++i) acc_out[i] = acc[i];
            return;
        }
        for (unsigned long long k = sb_start; k < run; ++k) {
            unsigned char h = m.heads[k];
            unsigned long long len = m.lens[k];
            if (h == symidx[0]) acc[0] += len;
            if (h == symidx[1]) acc[1] += len;
            if (h == symidx[2]) acc[2] += len;
            if (h == symidx[3]) acc[3] += len;
        }
        unsigned char hr = m.heads[run];
        unsigned long long inrun = row - s;
        for (int i = 0; i < 4; ++i) {
            if (hr == symidx[i]) acc[i] += inrun;
            acc[i] += m.counts[symidx[i] * m.nsuper + sb];
        }
        for (int i = 0; i < 4; ++i) acc_out[i] = acc[i];
    };
    unsigned long long cl[4], cr[4];
    endpoint(l, cl);
    endpoint(r, cr);
    for (int i = 0; i < 4; ++i) {
        unsigned long long sym = m.sigma[(unsigned char)("ACGT"[i])];
        if (sym == 0) { out[2*i] = out[2*i+1] = ~0ULL; continue; }
        out[2*i] = m.c[sym] + cl[i];
        out[2*i+1] = m.c[sym] + cr[i];
    }
}

struct Search {
    SxCtx* ctx;                  // context on THIS strand's container
    SxIndex* idx;                // this strand's container (for corpus length)
    unsigned long long L;        // corpus length of this strand's container
    std::vector<Seq>& ref;       // raw reference (emit recheck)
    std::string name, guide, requested_pam; char strand;
    long long states = 0; int maxmm, maxgap; double fraction;
    std::map<std::tuple<std::string, char, size_t>, Hit> hits;
    const SxMat* mat = nullptr;      // materialized overlay handle (lifetime)
    const MatParts* mp = nullptr;    // raw parts for the C++ hot loop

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

    void emit(unsigned long long l, unsigned long long r, int span, int ins,
              int del, std::string ops) {
        std::reverse(ops.begin(), ops.end());
        int m = span + 3;
        for (unsigned long long row = l; row < r; ++row) {
            unsigned long long located = sx_locate(ctx, row);
            if (located == ~0ULL) throw std::runtime_error("sx_locate: " + sx_error());
            // reverse container: convert to forward-corpus coordinates
            size_t p = strand == '+' ? static_cast<size_t>(located)
                                     : static_cast<size_t>(L - (located + m));
            for (const auto& s : ref) {
                if (p < s.offset || p - s.offset + span + 3 > s.seq.size()) continue;
                size_t q = p - s.offset,
                       start = strand == '+' ? q : q + 3,
                       end = strand == '+' ? q + span : q + 3 + span,
                       anchor = strand == '+' ? end : start;
                std::string pam = strand == '+' ? s.seq.substr(end, 3)
                                                : s.seq.substr(q, 3);
                if (pam.find_first_not_of("ACGT") != std::string::npos) continue;
                if (strand == '-') {
                    std::reverse(pam.begin(), pam.end());
                    for (char& c : pam) c = comp(c);
                }
                if (pam.size() != 3 || pam[1] != requested_pam[0]
                    || pam[2] != requested_pam[1]
                    || std::string("ACGT").find(pam[0]) == std::string::npos)
                    continue;
                // The index holds substituted bytes at raw-N columns; recompute
                // every aligned column and both eligibility counters from the
                // raw FASTA, exactly like poc.cpp.
                std::string target = s.seq.substr(start, end - start);
                if (target.find_first_not_of("ACGTN") != std::string::npos) continue;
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
                    continue;
                Hit h{name, s.name, runlen(true_ops), pam, strand, start, end,
                      anchor, true_mm, ins, del, true_matches};
                auto key = std::make_tuple(s.name, strand, anchor);
                auto it = hits.find(key);
                if (it == hits.end()
                    || std::make_tuple(true_mm + ins + del, true_mm, h.cigar, start)
                       < std::make_tuple(it->second.mm + it->second.ins + it->second.del,
                                         it->second.mm, it->second.cigar, it->second.start))
                    hits[key] = h;
            }
        }
    }

    // Batched child intervals for one state: children[2k], children[2k+1] are
    // the (l, r) of the child for A, C, G, T. One FFI call per state.
    void children(unsigned long long l, unsigned long long r,
                  unsigned long long* out) {
        if (mp) {
            mat_children(*mp, l, r, out);
            return;
        }
        if (sx_extend_all(ctx, l, r, out) != 0)
            throw std::runtime_error("sx_extend_all: " + sx_error());
    }

    // gap_state: 0 none, 1 in a contiguous I/D event, 2 event closed. Ported
    // verbatim from poc.cpp's walk; the only backend change is that all four
    // child intervals are fetched with ONE batched call per state.
    void walk(std::pair<unsigned long long, unsigned long long> state, int i,
              int mm, int gap_state, int gaplen, int ins, int del, int span,
              int matches, std::string ops) {
        ++states;
        if (mm > maxmm || !passes_fraction(matches + i + 1)) return;
        unsigned long long l = state.first, r = state.second;
        if (i < 0) emit(l, r, span, ins, del, ops);
        unsigned long long ch[8];
        children(l, r, ch);
        if (gap_state != 2 && gaplen < maxgap) {
            for (int k = 0; k < 4; ++k) {
                if (ch[2 * k] != ch[2 * k + 1])
                    walk({ch[2 * k], ch[2 * k + 1]}, i, mm, 1, gaplen + 1, ins,
                         del + 1, span + 1, matches, ops + 'D');
            }
        }
        if (i < 0) return;
        if (gap_state != 2 && gaplen < maxgap)
            walk(state, i - 1, mm, 1, gaplen + 1, ins + 1, del, span, matches,
                 ops + 'I');
        char expected = strand == '+' ? guide[i] : comp(guide[i]);
        for (int k = 0; k < 4; ++k) {
            if (ch[2 * k] != ch[2 * k + 1]) {
                char c = "ACGT"[k];
                int mch = (c != expected) ? 1 : 0;
                walk({ch[2 * k], ch[2 * k + 1]}, i - 1, mm + mch,
                     gap_state ? 2 : 0, gaplen, ins, del, span + 1,
                     matches + !mch, ops + (mch ? 'X' : '='));
            }
        }
    }

    void run() {
        unsigned long long l = 0, r = sx_corpus_len(idx) + 1;  // BWT rows [0, n)
        for (char n : std::string("ACGT")) {
            std::string seed;
            if (strand == '+') {
                seed = std::string(1, requested_pam[1]) + requested_pam[0] + n;
            } else {
                // reversed-corpus image: prepend R[-1]='C', R[-2]='C', R[-3]=comp(n)
                seed = std::string("CC") + comp(n);
            }
            unsigned long long sl = l, sr = r; bool ok = true;
            for (char c : seed)
                if (!extend(ctx, sl, sr, c, &sl, &sr)) { ok = false; break; }
            if (ok) walk({sl, sr}, static_cast<int>(guide.size()) - 1, 0, 0, 0,
                         0, 0, 0, 0, "");
        }
    }
};

int main(int argc, char** argv) {
    try {
        if (argc != 8 && argc != 10) {
            std::cerr << "usage: poc_sxgc FORWARD.sxi2 REVERSE.sxi2 REF.fa "
                         "GUIDES.fa MAX_MISMATCH MAX_GAP MIN_MATCH_FRACTION "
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
        SxIndex* idxF = sx_open(argv[1]);
        if (!idxF) throw std::runtime_error("sx_open forward: " + sx_error());
        SxIndex* idxR = sx_open(argv[2]);
        if (!idxR) throw std::runtime_error("sx_open reverse: " + sx_error());
        SxMat* matF = sx_materialize(idxF);
        SxMat* matR = sx_materialize(idxR);
        if (!matF || !matR)
            throw std::runtime_error("sx_materialize: " + sx_error());
        // Copy the raw parts once per strand; C++ reads columns directly.
        std::map<char, MatParts> parts;
        for (auto ch : std::string("+-")) {
            SxIndex* idx = ch == '+' ? idxF : idxR;
            SxMat* mat = ch == '+' ? matF : matR;
            MatParts mp{};
            if (sx_mat_parts(mat, &mp.heads, &mp.lens, &mp.starts, &mp.counts,
                             &mp.runs, &mp.nsuper, &mp.counts_full) != 0)
                throw std::runtime_error("sx_mat_parts: " + sx_error());
            const unsigned char* sig = reinterpret_cast<const unsigned char*>(sx_sigma(idx));
            for (int i = 0; i < 256; ++i) mp.sigma[i] = sig[i];
            const unsigned long long* c = sx_c_table(idx);
            for (int i = 0; i < 256; ++i) mp.c[i] = c[i];
            mp.n = sx_n(idx);
            mp.L = sx_corpus_len(idx);
            mp.runs_plus1 = mp.runs + 1;
            parts[ch] = mp;
        }
        long long states = 0; double search_seconds = 0;
        std::cout << "guide\tcontig\tstrand\tstart\tend\tanchor\tpam\tcigar\t"
                     "mismatches\tinserted_guide_bases\tdeleted_guide_bases\t"
                     "bulge_events\tmatch_count\tmatch_fraction\n";
        for (auto& g : guides) {
            for (char strand : std::string("+-")) {
                SxIndex* idx = strand == '+' ? idxF : idxR;
                SxCtx* ctx = sx_ctx_new(idx);
                if (!ctx) throw std::runtime_error("sx_ctx_new: " + sx_error());
                Search s{ctx, idx, sx_corpus_len(idx), ref, g.first, g.second,
                         pam, strand, 0, maxmm, maxgap, fraction, {},
                         strand == '+' ? matF : matR};
                s.mp = &parts[strand];
                auto started = std::chrono::steady_clock::now();
                s.run();
                search_seconds += std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - started).count();
                states += s.states;
                for (auto& kv : s.hits) {
                    auto& h = kv.second;
                    std::cout << h.guide << '\t' << h.contig << '\t' << h.strand
                              << '\t' << h.start << '\t' << h.end << '\t'
                              << h.anchor << '\t' << h.pam << '\t' << h.cigar
                              << '\t' << h.mm << '\t' << h.ins << '\t' << h.del
                              << '\t' << ((h.ins || h.del) ? 1 : 0) << '\t'
                              << h.matches << '\t'
                              << (double(h.matches) / g.second.size()) << '\n';
                }
                sx_ctx_free(ctx);
            }
        }
        sx_free_mat(matF);
        sx_free_mat(matR);
        sx_free(idxF);
        sx_free(idxR);
        std::cerr << "states=" << states
                  << " search_wall_seconds=" << search_seconds << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
