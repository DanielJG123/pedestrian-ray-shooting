// Edge weights for the boomerang trees (Hershberger and Suri, Section 4).
//
// Parent-chain edges and the root's chains get the bay-size weight only. Child-chain
// edges get the average of three normalized weights: bay size, up-tangent and
// down-tangent. Tangent weights come from admissible outer common tangents (ACTs)
// between a child chain of a geodesic triangle and the chain C(tau', tau) of each
// ancestor tau': the j-th ancestor with an ACT (counted from the lowest) gives 2^-j to
// the tangent's vertex on the descendant's chain, and an ACT reaching j - i levels down
// gives 4^(i-j) to its vertex on the ancestor's chain. A vertex weight is split evenly
// between the chain edges incident to it.
//
// As in Section 6, tangents are computed only for the top floor(log n - 2 log log n)
// levels of the GDT, and every edge of a deeper geodesic triangle gets the same weight.
// The weights only shape the triangulation (any positive weights give a correct
// triangulation); they are what makes the walk O(log n).
//
// Interpretations, recorded in docs/implementation-notes.md: the root has two chains not
// leading to a descendant, and both are paired with it; when a pair of chains admits two
// outer common tangents, both are used; admissibility ("the edge lies completely inside
// P") is tested exactly with a ray-shooting query in a first, uniformly weighted
// triangulation, which is built only when some node is eligible for tangent queries
// (issue #11).
#pragma once

#include "steiner_triangulation.hpp"
#include "walk.hpp"

#include <cmath>
#include <functional>
#include <map>
#include <memory>

namespace prs {

struct WeightStats {
    int top_levels = 0;
    long tangent_pairs = 0;     // chain pairs examined
    long tangents_found = 0;    // outer common tangents found
    long tangents_admitted = 0; // of which inside P
};

namespace detail {

// Outer common tangent of chains A and B with both chains weakly on the right of the
// directed line A[ia] -> B[ib] (side = -1) or on its left (side = +1); returns false if
// none was found. With `accept`, the first such pair (in index order) that it also accepts:
// a side can have several supporting pairs (chains sharing a vertex), and the first found
// need not be the admissible one (review, issue #3).
inline bool outer_tangent(const SimplePolygon& P, const std::vector<int>& A, const std::vector<int>& B, int side,
                          int& ia, int& ib, const std::function<bool(int, int)>* accept = nullptr) {
    auto pt = [&](int i) -> const Point& { return P.vertex(i); };
    // x is on the wrong side when it lies strictly on the side opposite to `side`.
    auto wrong = [&](int u, int v, int x) { return orient(pt(u), pt(v), pt(x)) == -side; };
    auto valid = [&](int a, int b) {
        if (A[a] == B[b]) return false;
        for (int x : A)
            if (wrong(A[a], B[b], x)) return false;
        for (int x : B)
            if (wrong(A[a], B[b], x)) return false;
        return true;
    };
    if (accept) {  // every pair, without the size cutoff below (a rare retry)
        for (int x = 0; x < static_cast<int>(A.size()); ++x)
            for (int y = 0; y < static_cast<int>(B.size()); ++y)
                if (valid(x, y) && (*accept)(x, y)) {
                    ia = x;
                    ib = y;
                    return true;
                }
        return false;
    }
    // Local improvement from the chain starts; exact global check; brute force fallback.
    int a = 0, b = 0;
    const long cap = 4L * static_cast<long>(A.size() + B.size()) + 8;
    for (long it = 0; it < cap; ++it) {
        bool moved = false;
        for (int na : {a - 1, a + 1})
            if (na >= 0 && na < static_cast<int>(A.size()) && A[a] != B[b] && wrong(A[a], B[b], A[na])) {
                a = na;
                moved = true;
                break;
            }
        for (int nb : {b - 1, b + 1})
            if (nb >= 0 && nb < static_cast<int>(B.size()) && A[a] != B[b] && wrong(A[a], B[b], B[nb])) {
                b = nb;
                moved = true;
                break;
            }
        if (!moved) break;
    }
    if (valid(a, b)) {
        ia = a;
        ib = b;
        return true;
    }
    if (A.size() * B.size() > 4096) return false;
    for (int x = 0; x < static_cast<int>(A.size()); ++x)
        for (int y = 0; y < static_cast<int>(B.size()); ++y)
            if (valid(x, y)) {
                ia = x;
                ib = y;
                return true;
            }
    return false;
}

// Adds `w` to the edges of a chain with `m` edges incident to chain vertex i.
inline void add_vertex_weight(std::vector<double>& edge_w, int i, double w) {
    const int m = static_cast<int>(edge_w.size());
    if (i == 0) edge_w[0] += w;
    else if (i == m) edge_w[m - 1] += w;
    else {
        edge_w[i - 1] += w / 2;
        edge_w[i] += w / 2;
    }
}

inline void normalize(std::vector<double>& w) {
    double s = 0;
    for (double x : w) s += x;
    if (s > 0)
        for (double& x : w) x /= s;
}

// Number of top GDT levels that receive tangent weights (Section 6). Nodes at or
// below this depth get uniform weights and are never tested for tangents.
inline int tangent_top_levels(int n, bool all_levels) {
    if (all_levels) return 1 << 30;
    if (n >= 4) {
        const double lg = std::log2(static_cast<double>(n));
        const int top = static_cast<int>(std::floor(lg - 2 * std::log2(lg)));
        return top < 0 ? 0 : top;
    }
    return 0;
}

// Whether any GDT node is eligible for tangent queries: a non-root, non-empty node
// below `top` with at least one non-parent chain. When false, no bootstrap mesh is
// needed for the admissibility test (issue #11).
inline bool tangent_queries_needed(const GeodesicDecomposition& D, int top) {
    for (int d = 1; d < static_cast<int>(D.triangle.size()); ++d) {
        const GeodesicTriangle& tau = D.triangle[d];
        if (tau.empty || D.depth[d] >= top) continue;
        for (int k = 0; k < 3; ++k)
            if (k != tau.parent_chain) return true;
    }
    return false;
}

}  // namespace detail

namespace detail {

// Computes the paper's weights. `first_pass`, when non-null, is a triangulation of P
// (any weights) used for the exact admissibility test; it may be null when no node is
// eligible for tangent queries (issue #11). With `all_levels`, tangents are computed at
// every level instead of the top floor(log n - 2 log log n).
inline ChainWeights hershberger_suri_weights_nullable(const SimplePolygon& P, const GeodesicDecomposition& D,
                                                      const Mesh* first_pass, bool all_levels = false,
                                                      WeightStats* stats = nullptr) {
    const int n = P.size();
    const int nodes = static_cast<int>(D.triangle.size());
    const int top = detail::tangent_top_levels(n, all_levels);
    if (stats) stats->top_levels = top;
    // Per (node, chain): bay, up and down weights.
    std::map<std::pair<int, int>, std::vector<double>> up, down;
    auto edges_of = [&](int node, int k) { return static_cast<int>(D.triangle[node].chain[k].size()) - 1; };
    auto get = [&](std::map<std::pair<int, int>, std::vector<double>>& m, int node, int k) -> std::vector<double>& {
        auto it = m.find({node, k});
        if (it == m.end()) it = m.emplace(std::make_pair(node, k), std::vector<double>(edges_of(node, k), 0.0)).first;
        return it->second;
    };
    std::unique_ptr<MeshWalker<Rational>> walker;
    if (first_pass) walker = std::make_unique<MeshWalker<Rational>>(*first_pass);
    auto admissible = [&](int u, int v) -> bool {
        if (!walker) throw std::logic_error("prs: tangent query without a bootstrap mesh");
        const Point& a = P.vertex(u);
        const Point& b = P.vertex(v);
        const auto h = walker->from_vertex(u, a.x, a.y, Rational(b.x - a.x), Rational(b.y - a.y));
        return h.t_num >= h.t_den;
    };
    for (int d = 1; d < nodes; ++d) {
        const GeodesicTriangle& tau = D.triangle[d];
        if (tau.empty || D.depth[d] >= top) continue;
        for (int k = 0; k < 3; ++k) {
            if (k == tau.parent_chain) continue;
            const auto& C = tau.chain[k];
            // Ancestors with at least one ACT, lowest first: (ancestor, vertex index on C).
            std::vector<std::vector<int>> act_vertices;
            int child = d;
            for (int a = D.parent[d]; a >= 0; child = a, a = D.parent[a]) {
                const GeodesicTriangle& anc = D.triangle[a];
                if (anc.empty) continue;
                int slot = -1;
                for (int s = 0; s < 3; ++s)
                    if (anc.child[s] == child) slot = s;
                std::vector<int> here;
                for (int s = 0; s < 3; ++s) {
                    if (s == slot || s == anc.parent_chain) continue;
                    const auto& Cp = anc.chain[s];
                    for (int side : {-1, +1}) {
                        int ia = 0, ib = 0;
                        if (stats) ++stats->tangent_pairs;
                        if (!detail::outer_tangent(P, Cp, C, side, ia, ib)) continue;
                        if (stats) ++stats->tangents_found;
                        if (!admissible(Cp[ia], C[ib])) {
                            // Another supporting pair on this side may be admissible.
                            const std::function<bool(int, int)> ok = [&](int x, int y) { return admissible(Cp[x], C[y]); };
                            if (!detail::outer_tangent(P, Cp, C, side, ia, ib, &ok)) continue;
                        }
                        if (stats) ++stats->tangents_admitted;
                        here.push_back(ib);
                        if (a != 0) {  // down-tangent weight on the ancestor's child chain
                            const double w = std::pow(4.0, D.depth[a] - D.depth[d]);
                            detail::add_vertex_weight(get(down, a, s), ia, w);
                        }
                    }
                }
                if (!here.empty()) act_vertices.push_back(here);
            }
            for (size_t j = 0; j < act_vertices.size(); ++j)
                for (int ib : act_vertices[j])
                    detail::add_vertex_weight(get(up, d, k), ib, std::ldexp(1.0, -static_cast<int>(j + 1)));
        }
    }
    for (auto& [key, w] : up) detail::normalize(w);
    for (auto& [key, w] : down) detail::normalize(w);
    auto upw = std::make_shared<decltype(up)>(std::move(up));
    auto downw = std::make_shared<decltype(down)>(std::move(down));
    return [&P, &D, top, n, upw, downw](int node, int k) {
        const GeodesicTriangle& tau = D.triangle[node];
        const auto& c = tau.chain[k];
        const int m = static_cast<int>(c.size()) - 1;
        if (D.depth[node] >= top) return std::vector<double>(m, 1.0);
        std::vector<double> wb(m);
        for (int e = 0; e < m; ++e) wb[e] = static_cast<double>((c[e + 1] - c[e] + n) % n);  // bay sizes
        detail::normalize(wb);
        if (node == 0 || k == tau.parent_chain) return wb;
        std::vector<double> w(m);
        auto iu = upw->find({node, k});
        auto id = downw->find({node, k});
        for (int e = 0; e < m; ++e) {
            const double u = iu == upw->end() ? 0.0 : iu->second[e];
            const double dd = id == downw->end() ? 0.0 : id->second[e];
            w[e] = (wb[e] + u + dd) / 3;
        }
        return w;
    };
}

}  // namespace detail

// Public: the original reference signature, forwarded to the nullable detail form so that
// the nullable variant stays out of the public overload set (review, issue #11: taking the
// function's address must remain unambiguous).
inline ChainWeights hershberger_suri_weights(const SimplePolygon& P, const GeodesicDecomposition& D,
                                             const Mesh& first_pass, bool all_levels = false,
                                             WeightStats* stats = nullptr) {
    return detail::hershberger_suri_weights_nullable(P, D, &first_pass, all_levels, stats);
}

}  // namespace prs
