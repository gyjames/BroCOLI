// Structural read <-> transcript compatibility.
//
// BroCOLI 1.x/2.0 decided FSM/ISM/SE from the splice chain alone and then
// hard-assigned the read to one transcript (span distance, single-exon
// preference, or "the neighbour with the most FSM reads").  On a SIRV-like
// annotation, where many isoforms differ only in their first/last exon, that
// silently moves reads to the wrong transcript *before* EM ever runs.
//
// The predicate below is the standard "the read could have come from this
// transcript" test:
//   1. every read junction must be one of the transcript's junctions
//      (coordinate tolerance absorbs mapping noise at the junction),
//   2. the aligned span must sit inside the transcript (small overhang allowed),
//   3. no aligned block may run into one of the transcript's introns.
//
// A read that passes for several transcripts becomes an EM row, not a guess.
#pragma once

#include <algorithm>
#include <cstdlib>
#include <vector>

#include "common.hpp"
#include "gtf.hpp"

namespace brocoli {

struct CompatParams {
    int sj_tol    = 60;  // junction coordinate tolerance (bp)
    int edge      = 20;  // allowed overhang past the first/last exon (bp)
    int block_tol = 10;  // allowed intrusion of a block into an intron (bp)
};

// Blocks are the complement of the junctions inside the aligned span.
inline void compatBlocks(const Interval& span, const IntervalVec& sjs, IntervalVec& out) {
    out.clear();
    out.reserve(sjs.size() + 1);
    int cur = span[0];
    for (const auto& sj : sjs) {
        if (sj[0] - 1 >= cur) out.push_back(Interval{cur, sj[0] - 1});
        cur = sj[1] + 1;
    }
    if (span[1] >= cur) out.push_back(Interval{cur, span[1]});
}

inline bool junctionCompatible(const IntervalVec& tx_sjs, const Interval& q, int tol) {
    for (const auto& r : tx_sjs) {
        if (std::abs(q[0] - r[0]) <= tol && std::abs(q[1] - r[1]) <= tol) return true;
    }
    return false;
}

inline bool readCompatible(const Interval& span, const IntervalVec& sjs,
                           const IntervalVec& exons, const IntervalVec& tx_sjs,
                           const CompatParams& p) {
    if (exons.empty()) return false;

    // 2. the read must sit inside the transcript (allow a small overhang)
    if (span[0] < exons.front()[0] - p.edge) return false;
    if (span[1] > exons.back()[1] + p.edge) return false;

    // 1. every splice junction of the read must exist in the transcript
    for (const auto& q : sjs) {
        if (tx_sjs.empty() || !junctionCompatible(tx_sjs, q, p.sj_tol)) return false;
    }

    // 3. no block may cross one of the transcript's introns
    IntervalVec blocks;
    compatBlocks(span, sjs, blocks);
    for (const auto& b : blocks) {
        for (size_t i = 0; i + 1 < exons.size(); ++i) {
            const int is = exons[i][1] + 1;
            const int ie = exons[i + 1][0] - 1;
            const int ov = std::min(b[1], ie) - std::max(b[0], is) + 1;
            if (ov > p.block_tol) return false;
        }
    }
    return true;
}

// Exact splice-chain equality (used only to label the trace: FSM vs ISM).
inline bool sameChain(const IntervalVec& a, const IntervalVec& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i][0] != b[i][0] || a[i][1] != b[i][1]) return false;
    return true;
}

// Key ("gene|tx") based wrappers over the annotation.
inline bool compatKey(const ChromAnno& ca, const std::string& key,
                      const Interval& span, const IntervalVec& sjs,
                      const CompatParams& p) {
    auto ex = ca.tx_exons.find(key);
    if (ex == ca.tx_exons.end() || ex->second.empty()) return false;
    auto sj = ca.tx_sjs.find(key);
    static const IntervalVec kEmpty;
    return readCompatible(span, sjs, ex->second,
                          sj == ca.tx_sjs.end() ? kEmpty : sj->second, p);
}

inline void compatSet(const ChromAnno& ca, const std::vector<std::string>& txs,
                      const Interval& span, const IntervalVec& sjs,
                      const CompatParams& p, std::vector<std::string>& out) {
    out.clear();
    for (const auto& key : txs)
        if (compatKey(ca, key, span, sjs, p)) out.push_back(key);
}

}  // namespace brocoli
