// Balanced geodesic triangulation and its decomposition tree (GDT).
//
// Hershberger and Suri, Section 2, after Chazelle et al. (1994): the first stage joins
// three equally spaced vertices x, y, z by geodesics; every later stage takes a
// boundary chain P(i, j) with at least two edges, its middle vertex m, and joins m to i
// and to j. Each stage forms a kite; the region bounded by the kite's three concave
// chains, without its tails, is the kite's geodesic triangle. The geodesic triangles
// partition the polygon.
#pragma once

#include "shortest_path.hpp"

#include <array>
#include <vector>

namespace prs {

struct GeodesicTriangle {
    int node = -1;      // GDT node (kite) this triangle belongs to
    bool empty = true;  // a kite whose three defining vertices are geodesically collinear
    // Apexes in counterclockwise order; chain[k] runs from apex[k] to apex[k+1] with the
    // triangle on its left, as a list of polygon vertex indices.
    std::array<int, 3> apex{-1, -1, -1};
    std::array<std::vector<int>, 3> chain;
    // Chain index shared with the parent kite (-1 for the root, whose chains are all child chains).
    int parent_chain = -1;
    // GDT child node across chain k (the pocket beyond it), -1 if none.
    std::array<int, 3> child{-1, -1, -1};
};

struct GeodesicDecomposition {
    // One node per kite; node 0 is the root. Depth of the root is 0.
    std::vector<int> parent, depth;
    std::vector<GeodesicTriangle> triangle;  // indexed by node
};

namespace detail {

inline int common_prefix_end(const std::vector<int>& a, const std::vector<int>& b) {
    size_t k = 0;
    while (k + 1 < a.size() && k + 1 < b.size() && a[k + 1] == b[k + 1]) ++k;
    return a[k];
}

inline std::vector<int> reversed(std::vector<int> v) {
    std::reverse(v.begin(), v.end());
    return v;
}

// Sub-path of `path` from vertex `from` to vertex `to` (both on it, from before to).
inline std::vector<int> subpath(const std::vector<int>& path, int from, int to) {
    size_t a = 0;
    while (path[a] != from) ++a;
    size_t b = a;
    while (path[b] != to) ++b;
    return std::vector<int>(path.begin() + static_cast<long>(a), path.begin() + static_cast<long>(b) + 1);
}

// Geodesic triangle of the kite with geodesics p01 (v0 to v1), p12, p20, listed so that
// the triangle lies to their left.
inline GeodesicTriangle make_triangle(const std::vector<int>& p01, const std::vector<int>& p12,
                                      const std::vector<int>& p20) {
    GeodesicTriangle t;
    const int a0 = common_prefix_end(p01, reversed(p20));
    const int a1 = common_prefix_end(p12, reversed(p01));
    const int a2 = common_prefix_end(p20, reversed(p12));
    t.apex = {a0, a1, a2};
    t.empty = (a0 == a1 || a1 == a2 || a2 == a0);
    if (!t.empty) {
        t.chain[0] = subpath(p01, a0, a1);
        t.chain[1] = subpath(p12, a1, a2);
        t.chain[2] = subpath(p20, a2, a0);
    }
    return t;
}

}  // namespace detail

inline GeodesicDecomposition build_geodesic_decomposition(const SimplePolygon& P, const GeodesicOracle& G) {
    const int n = P.size();
    GeodesicDecomposition D;
    auto new_node = [&](int parent) {
        D.parent.push_back(parent);
        D.depth.push_back(parent < 0 ? 0 : D.depth[parent] + 1);
        D.triangle.emplace_back();
        return static_cast<int>(D.parent.size()) - 1;
    };
    // Recursion on the pocket between boundary chain P(i, j) and its geodesic `pij`
    // (explicit stack to bound native recursion depth).
    struct Job {
        int i, j, parent, parent_chain_slot;
        std::vector<int> pij;
    };
    std::vector<Job> stack;
    const int x = 0, y = n / 3, z = (2 * n) / 3;
    {
        const int root = new_node(-1);
        auto pxy = G.path(x, y), pyz = G.path(y, z), pzx = G.path(z, x);
        D.triangle[root] = detail::make_triangle(pxy, pyz, pzx);
        D.triangle[root].node = root;
        stack.push_back({x, y, root, 0, pxy});
        stack.push_back({y, z, root, 1, pyz});
        stack.push_back({z, x, root, 2, pzx});
    }
    while (!stack.empty()) {
        Job job = std::move(stack.back());
        stack.pop_back();
        const int edges = (job.j - job.i + n) % n;
        if (edges <= 1) continue;
        const int m = (job.i + edges / 2) % n;
        const int node = new_node(job.parent);
        D.triangle[job.parent].child[job.parent_chain_slot] = node;
        auto pim = G.path(job.i, m), pmj = G.path(m, job.j);
        // Chains 0 and 1 face the pockets P(i, m) and P(m, j); chain 2 is shared with the parent.
        D.triangle[node] = detail::make_triangle(pim, pmj, detail::reversed(job.pij));
        D.triangle[node].node = node;
        D.triangle[node].parent_chain = 2;
        stack.push_back({job.i, m, node, 0, std::move(pim)});
        stack.push_back({m, job.j, node, 1, std::move(pmj)});
    }
    return D;
}

}  // namespace prs
