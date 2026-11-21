// Quantification.
//
// Two changes relative to BroCOLI 1.x:
//
//  * Eigen is gone. The indicator matrix is 0/1 and extremely sparse, so it is
//    stored as one index list per row. The old code called
//    conservativeResize() once per row, i.e. it reallocated and copied the
//    whole dense matrix for every ISM cluster.
//
//  * The matrix is built once per read cluster and then reused for every
//    column. 1.x rebuilt it for every barcode, which is where most of the
//    single-cell runtime went.
#pragma once

#include <cmath>
#include <string>
#include <unordered_map>
#include <vector>

#include "common.hpp"
#include "detect.hpp"

namespace brocoli {

struct QuantModel {
    std::vector<std::string> tx;                 // matrix columns
    std::vector<std::string> gene;               // gene per tx
    std::vector<IntervalVec> chain;              // splice chain per tx
    std::vector<IntervalVec> exons;              // exon blocks per tx
    std::vector<char> is_novel;                  // 0 = annotated, 1 = novel model
    std::unordered_map<int, int> node_to_tx;     // graph node -> index into tx

    std::vector<std::vector<int>> rows;          // indicator rows (tx indices)
    // (read, trace tag) pairs carried by the row
    std::vector<std::vector<std::pair<std::string, std::string>>> row_reads;

    bool empty() const { return tx.empty(); }
};

// Rows coming from rejected ("false") candidate chains: their reads are
// redistributed over the accepted neighbours in the candidate graph.
inline void addFalseNodeRows(QuantModel& qm, const DistGraph& gph,
                             const DetectionResult& det, const ClusterSet& cs) {
    for (int fn : det.false_nodes) {
        std::vector<int> row;

        for (int nb : gph.adj[fn]) {
            auto it = qm.node_to_tx.find(nb);
            if (it != qm.node_to_tx.end() && det.true_nodes.count(nb)) row.push_back(it->second);
        }

        if (row.empty()) {                       // second ring
            for (int nb : gph.adj[fn])
                for (int nn : gph.adj[nb]) {
                    auto it = qm.node_to_tx.find(nn);
                    if (it != qm.node_to_tx.end() && det.true_nodes.count(nn))
                        row.push_back(it->second);
                }
        }

        if (row.empty() && !qm.tx.empty()) {     // fall back to the closest model
            const int cid = gph.cluster_of[fn];
            if (cid >= 0) {
                const IntervalVec& q = cs.chain[cid];
                int best = 0, bestD = INT_MAX;
                for (size_t j = 0; j < qm.chain.size(); ++j) {
                    const int d = intervalUnion(qm.chain[j], q) -
                                  intervalIntersection(qm.chain[j], q);
                    if (d < bestD) { bestD = d; best = static_cast<int>(j); }
                }
                row.push_back(best);
            }
        }
        if (row.empty()) continue;

        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
        {
            const int cid = gph.cluster_of[fn];
            std::vector<std::pair<std::string, std::string>> rr;
            if (cid >= 0) {
                rr.reserve(cs.reads[cid].size());
                for (const auto& r : cs.reads[cid]) rr.emplace_back(r, "simNovel");
            }
            qm.row_reads.push_back(std::move(rr));
        }
        qm.rows.push_back(std::move(row));
    }
}

// Standard EM over the compatibility matrix. `weights[i]` is how many reads
// row i carries in the current column, `prior[j]` the unambiguous (full-length)
// evidence already assigned to transcript j. `out[j]` receives the number of
// ambiguous reads apportioned to j.
inline void runEm(const std::vector<std::vector<int>>& rows,
                  const std::vector<double>& weights,
                  const std::vector<double>& prior,
                  std::vector<double>& out) {
    const size_t n = prior.size();
    out.assign(n, 0.0);
    if (rows.empty() || n == 0) return;

    double totalW = 0.0;
    for (double w : weights) totalW += w;
    if (totalW <= 0.0) return;

    std::vector<double> p(n, 1.0 / static_cast<double>(n));
    std::vector<double> next(n, 0.0);
    // 10 iterations / 5e-2 (BroCOLI 2.0) left the ambiguous fraction far from
    // its fixed point. The row count per group is small, so run to convergence.
    const int maxIter = 500;

    for (int iter = 0; iter < maxIter; ++iter) {
        std::fill(out.begin(), out.end(), 0.0);

        for (size_t i = 0; i < rows.size(); ++i) {
            const double w = weights[i];
            if (w <= 0.0 || rows[i].empty()) continue;
            double denom = 0.0;
            for (int j : rows[i]) denom += p[j];
            if (denom <= 0.0) continue;
            const double scale = w / denom;
            for (int j : rows[i]) out[j] += p[j] * scale;
        }

        double sum = 0.0;
        for (size_t j = 0; j < n; ++j) { next[j] = out[j] + prior[j]; sum += next[j]; }
        if (sum <= 0.0) break;

        double delta = 0.0;
        for (size_t j = 0; j < n; ++j) {
            next[j] /= sum;
            delta += std::fabs(next[j] - p[j]);
        }
        p.swap(next);
        if (delta <= 1e-7) break;
    }
}

}  // namespace brocoli
