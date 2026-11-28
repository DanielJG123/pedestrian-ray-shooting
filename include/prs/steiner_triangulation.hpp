// Hershberger and Suri's Steiner triangulation (Sections 2.2 and 3): every geodesic
// triangle is cut into boomerangs and a constant number of triangles, and every
// boomerang is triangulated by recursively extending the chain edge at the root of an
// ordered binary tree over its chain.
#pragma once

#include "geodesic_decomposition.hpp"
#include "mesh.hpp"

#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <string>

namespace prs {

// Weights for the edges of chain k of the geodesic triangle at GDT node `node`, one per
// chain edge, all positive. The boomerang over that chain is triangulated along the
// ordered weight-balanced tree for these weights (Section 4.1).
using ChainWeights = std::function<std::vector<double>(int node, int k)>;

inline ChainWeights uniform_weights(const GeodesicDecomposition& D) {
    return [&D](int node, int k) {
        return std::vector<double>(D.triangle[node].chain[k].size() - 1, 1.0);
    };
}

namespace detail {

// The largest bit size of a coordinate's numerator plus denominator over P's vertices.
inline std::uint64_t coordinate_bits(const SimplePolygon& P) {
    std::uint64_t b = 0;
    for (int i = 0; i < P.size(); ++i)
        for (const Rational* c : {&P.vertex(i).x, &P.vertex(i).y})
            b = std::max<std::uint64_t>(b, mpz_sizeinbase(c->get_num_mpz_t(), 2) + mpz_sizeinbase(c->get_den_mpz_t(), 2));
    return b;
}

// The halving cap of the boomerang search for coordinates of `bits` bits: 80 + 8 bits, in 64
// bits and saturated just below the largest shift GMP takes (mp_bitcnt_t), so that the loop
// `q <= cap` ends. Both long and mp_bitcnt_t are 32 bits on Windows, where 8 bits overflowed a
// long from bits = 2^28 (review, issue #3).
inline std::uint64_t halving_cap(std::uint64_t bits) {
    constexpr std::uint64_t most = std::uint64_t{std::numeric_limits<mp_bitcnt_t>::max()} - 1;
    if (bits > (most - 80) / 8) return most;
    return 80 + 8 * bits;
}

// Root of the ordered weight-balanced tree on edges lo..hi (Section 4.1): the unique i
// with W(lo..i-1) <= W/2 < W(lo..i). Found by binary search on prefix sums (the paper's
// doubling search makes the whole tree linear-time; binary search costs O(log k) more).
inline int weight_balanced_root(const std::vector<double>& prefix, int lo, int hi) {
    const double base = prefix[lo - 1], half = (prefix[hi] - base) / 2;
    int a = lo, b = hi;
    while (a < b) {
        const int mid = a + (b - a) / 2;
        if (prefix[mid] - base <= half) a = mid + 1;
        else b = mid;
    }
    return a;
}

}  // namespace detail

struct SteinerTriangulation {
    Mesh mesh;
    // Mesh faces created for each GDT node, for inspection.
    std::vector<std::vector<int>> node_faces;
};

inline SteinerTriangulation build_steiner_triangulation(const SimplePolygon& P, const GeodesicDecomposition& D,
                                                        const ChainWeights& weights) {
    SteinerTriangulation S;
    Mesh& M = S.mesh;
    for (int i = 0; i < P.size(); ++i) M.add_point(P.vertex(i));
    S.node_faces.resize(D.triangle.size());

    // Ear clipping of a small polygon given by points; counterclockwise triangles of
    // positive area, or false if it gets stuck (the polygon is not simple, or collinear
    // points block every ear).
    auto clip = [](const std::vector<Point>& poly, std::vector<std::array<int, 3>>& ears) {
        std::vector<int> idx(poly.size());
        std::iota(idx.begin(), idx.end(), 0);
        while (idx.size() > 3) {
            bool clipped = false;
            for (size_t i = 0; i < idx.size() && !clipped; ++i) {
                const int a = idx[(i + idx.size() - 1) % idx.size()], b = idx[i], c = idx[(i + 1) % idx.size()];
                if (orient(poly[a], poly[b], poly[c]) <= 0) continue;
                bool empty = true;
                for (int o : idx) {
                    if (o == a || o == b || o == c) continue;
                    if (orient(poly[a], poly[b], poly[o]) >= 0 && orient(poly[b], poly[c], poly[o]) >= 0 &&
                        orient(poly[c], poly[a], poly[o]) >= 0)
                        empty = false;
                }
                if (!empty) continue;
                ears.push_back({a, b, c});
                idx.erase(idx.begin() + static_cast<long>(i));
                clipped = true;
            }
            if (!clipped) return false;
        }
        if (orient(poly[idx[0]], poly[idx[1]], poly[idx[2]]) <= 0) return false;
        ears.push_back({idx[0], idx[1], idx[2]});
        return true;
    };

    // The halving cap of the boomerang search (below), from P alone: computed once.
    const std::uint64_t halvings = detail::halving_cap(detail::coordinate_bits(P));
    for (int node = 0; node < static_cast<int>(D.triangle.size()); ++node) {
        const GeodesicTriangle& tau = D.triangle[node];
        if (tau.empty) continue;
        const size_t first_face = M.face.size();
        // A chain is curved if it has a turning vertex; otherwise it is a straight segment,
        // possibly through collinear polygon vertices, and needs no boomerang.
        bool curved[3];
        int count = 0;
        bool sides_are_edges = true;
        for (int k = 0; k < 3; ++k) {
            const auto& c = tau.chain[k];
            curved[k] = false;
            for (size_t i = 1; i + 1 < c.size(); ++i)
                if (orient(P.vertex(c[i - 1]), P.vertex(c[i]), P.vertex(c[i + 1])) != 0) curved[k] = true;
            count += curved[k];
        }
        for (int k = 0; k < 3; ++k)
            if (!curved[k] && tau.chain[k].size() > 2) sides_are_edges = false;

        int apex_of[3] = {-1, -1, -1};
        if (count == 1 && sides_are_edges) {
            // Already a boomerang: its apex is the opposite corner (Section 2.2).
            for (int k = 0; k < 3; ++k)
                if (curved[k]) apex_of[k] = tau.apex[(k + 2) % 3];
        } else {
            // Each boomerang apex must lie beyond both end tangents of its chain, i.e. in the
            // cone with vertex p_k where the lines of the chain's first and last edges meet.
            // Steiner points are placed inside these cones, moving toward the cone vertex until
            // the core polygon (apexes, Steiner points and the vertices of straight chains)
            // triangulates with counterclockwise triangles.
            Point p[3], w[3];
            Rational scale = 0;
            for (int k = 0; k < 3; ++k) {
                const Point& A = P.vertex(tau.apex[k]);
                const Point& B = P.vertex(tau.apex[(k + 1) % 3]);
                scale += abs(Rational(B.x - A.x)) + abs(Rational(B.y - A.y));
                if (!curved[k]) continue;
                const auto& c = tau.chain[k];
                const size_t m = c.size();
                const Point& c0 = P.vertex(c[0]);
                const Point& c1 = P.vertex(c[1]);
                const Point& d0 = P.vertex(c[m - 2]);
                const Point& d1 = P.vertex(c[m - 1]);
                if (sgn(Rational((c1.x - c0.x) * (d1.y - d0.y) - (c1.y - c0.y) * (d1.x - d0.x))) == 0)
                    throw DegenerateInput("geodesic chain with parallel end edges");
                p[k] = line_intersection(c0, c1, d0, d1);
                const Rational ax = c1.x - c0.x, ay = c1.y - c0.y, bx = d0.x - d1.x, by = d0.y - d1.y;
                const Rational na = abs(ax) + abs(ay), nb = abs(bx) + abs(by);
                w[k] = Point(ax / na + bx / nb, ay / na + by / nb);
            }
            bool done = false;
            // The Steiner points approach the cone vertices by halving. How close they must come
            // depends on the input's separation, which is at least 2^-O(B) for coordinates of B
            // bits; a fixed cap of 80 halvings rejected valid inputs with large denominators
            // (review, issue #3). The cap grows with the coordinates' size.
            for (std::uint64_t q = 1; q <= halvings && !done; ++q) {  // halvings <= mp_bitcnt_t's max
                Rational t = scale;
                t /= Rational(mpz_class(1) << static_cast<mp_bitcnt_t>(q));
                Point s[3];
                bool ok = true;
                for (int k = 0; k < 3 && ok; ++k) {
                    if (!curved[k]) continue;
                    s[k] = Point(p[k].x + t * w[k].x, p[k].y + t * w[k].y);
                    const auto& c = tau.chain[k];
                    for (size_t e = 0; e + 1 < c.size() && ok; ++e)
                        ok = orient(P.vertex(c[e]), P.vertex(c[e + 1]), s[k]) > 0;
                }
                if (!ok) continue;
                std::vector<Point> poly;
                std::vector<int> slot;  // polygon vertex id, or -1-k for the Steiner point of chain k
                for (int k = 0; k < 3; ++k) {
                    const auto& c = tau.chain[k];
                    if (curved[k]) {
                        poly.push_back(P.vertex(c[0]));
                        slot.push_back(c[0]);
                        poly.push_back(s[k]);
                        slot.push_back(-1 - k);
                    } else {
                        for (size_t i = 0; i + 1 < c.size(); ++i) {
                            poly.push_back(P.vertex(c[i]));
                            slot.push_back(c[i]);
                        }
                    }
                }
                std::vector<std::array<int, 3>> ears;
                if (!clip(poly, ears)) {
                    if (count == 0) break;  // no Steiner point to move
                    continue;
                }
                std::vector<int> vid(poly.size());
                for (size_t i = 0; i < poly.size(); ++i) {
                    if (slot[i] >= 0) vid[i] = slot[i];
                    else {
                        vid[i] = M.add_point(poly[i]);
                        apex_of[-1 - slot[i]] = vid[i];
                    }
                }
                for (const auto& e : ears) M.add_face(vid[e[0]], vid[e[1]], vid[e[2]]);
                done = true;
            }
            if (!done)
                throw DegenerateInput("no boomerang decomposition found for the geodesic triangle of node " +
                                      std::to_string(node));
        }

        // Triangulate each boomerang along its weight-balanced tree. Maximal runs of
        // collinear chain edges act as one edge of the tree (its weight is their sum).
        for (int k = 0; k < 3; ++k) {
            if (!curved[k]) continue;
            const auto& c = tau.chain[k];
            const int kedges = static_cast<int>(c.size()) - 1;
            const std::vector<double> w = weights(node, k);
            if (static_cast<int>(w.size()) != kedges) throw std::logic_error("prs: wrong number of chain weights");
            std::vector<int> brk{0};  // chain indices where runs start and end
            for (int i = 1; i < kedges; ++i)
                if (orient(P.vertex(c[i - 1]), P.vertex(c[i]), P.vertex(c[i + 1])) != 0) brk.push_back(i);
            brk.push_back(kedges);
            const int runs = static_cast<int>(brk.size()) - 1;
            std::vector<double> prefix(runs + 1, 0.0);
            for (int r = 1; r <= runs; ++r) {
                double sum = 0;
                for (int e = brk[r - 1]; e < brk[r]; ++e) {
                    if (!(w[e] > 0)) throw std::logic_error("prs: chain weights must be positive");
                    sum += w[e];
                }
                prefix[r] = prefix[r - 1] + sum;
            }
            struct Job {
                int lo, hi, X, Y, Z;
                int l1, l2, r1, r2;  // side lines: through l1, l2 (left) and r1, r2 (right)
            };
            const int Z0 = apex_of[k];
            std::vector<Job> jobs{{1, runs, c[0], c[kedges], Z0, c[0], Z0, c[kedges], Z0}};
            while (!jobs.empty()) {
                const Job J = jobs.back();
                jobs.pop_back();
                const int r = detail::weight_balanced_root(prefix, J.lo, J.hi);
                const int u = c[brk[r - 1]], v = c[brk[r]];
                if (r != J.lo) {
                    const int a = M.add_point(line_intersection(M.point[u], M.point[v], M.point[J.l1], M.point[J.l2]));
                    M.add_face(J.X, a, J.Z);  // flat
                    M.add_face(a, u, J.Z);
                    jobs.push_back({J.lo, r - 1, J.X, u, a, J.l1, J.l2, u, v});
                }
                for (int i = brk[r - 1]; i < brk[r]; ++i) M.add_face(c[i], c[i + 1], J.Z);
                if (r != J.hi) {
                    const int b = M.add_point(line_intersection(M.point[u], M.point[v], M.point[J.r1], M.point[J.r2]));
                    M.add_face(v, b, J.Z);
                    M.add_face(b, J.Y, J.Z);  // flat
                    jobs.push_back({r + 1, J.hi, v, J.Y, b, u, v, J.r1, J.r2});
                }
            }
        }
        for (size_t f = first_face; f < M.face.size(); ++f) S.node_faces[node].push_back(static_cast<int>(f));
    }
    M.finalize(P);
    return S;
}

}  // namespace prs
