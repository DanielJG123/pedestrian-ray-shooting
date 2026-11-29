// Visibility polygons from every vertex against brute force: the set of visible vertices,
// and, along random directions and directions through every vertex, the first point of the
// polygon boundary seen from the viewpoint. Viewpoints where V0 fails (collinear vertices:
// histogram, lattice and floor-plan polygons) use the general algorithm; where V0 holds, the
// general algorithm must give exactly Joe and Simpson's chain.
#include "check.hpp"
#include "prs/visibility.hpp"

#include <set>

using namespace prs;
using prs_test::check;

// v visible from z: the open segment (z v) lies in the open interior (closed segments, so a
// vertex on (z v) blocks it).
static bool visible_brute(const SimplePolygon& P, int z, int v) {
    const int n = P.size();
    if (v == P.next(z) || v == P.prev(z)) return false;  // (z v) is a boundary edge
    for (int i = 0; i < n; ++i) {
        const int j = P.next(i);
        if (i == z || j == z || i == v || j == v) continue;
        if (segments_intersect(P.vertex(z), P.vertex(v), P.vertex(i), P.vertex(j))) return false;
    }
    const Point m((P.vertex(z).x + P.vertex(v).x) / 2, (P.vertex(z).y + P.vertex(v).y) / 2);
    return contains_closed(P, m);
}

// Smallest t > 0 with z + t d on one of the closed segments (a_k, b_k), or -1.
static Rational first_hit(const Point& z, const Point& d, const std::vector<std::pair<Point, Point>>& segs) {
    Rational best = -1;
    for (const auto& [a, b] : segs) {
        const Rational ex = b.x - a.x, ey = b.y - a.y;
        const Rational den = d.x * ey - d.y * ex;
        if (den == 0) continue;  // parallel: generic directions never run along a segment
        const Rational t = ((a.x - z.x) * ey - (a.y - z.y) * ex) / den;
        const Rational u = ((a.x - z.x) * d.y - (a.y - z.y) * d.x) / den;
        if (t > 0 && u >= 0 && u <= 1 && (best < 0 || t < best)) best = t;
    }
    return best;
}

int main() {
    std::mt19937_64 g(17);
    std::uniform_real_distribution<double> U(-1, 1);
    long viewpoints = 0, degenerate = 0, scanned = 0, size = 0, hidden = 0;
    auto polygons = prs_test::corpus(50, 8, true);
    // Floor plans with four corners on one wall line (V0 fails at several vertices).
    polygons.push_back({"floor plan rebate",
                        {{0, 0}, {25.4, 0}, {25.4, 10.7}, {16.9, 10.7}, {16.9, 8.6}, {11.3, 8.6}, {11.3, 10.7}, {0, 10.7}}});
    polygons.push_back({"floor plan setbacks", {{0, 0}, {30, 0}, {30, 8}, {24, 8}, {24, 11}, {6, 11}, {6, 8}, {0, 8}}});
    // Regression: a convex viewpoint whose interior angle is smaller than the angle of v_1, so
    // that the first edge v_0 v_1 already crosses the ray z v_n (step V3 used to miss it and
    // stop with "RIGHT at the last vertex"). The pentagon is ProjectMIR's corpus case
    // G2-random5-s100 (viewpoint 4); small sharp stars hit the same case.
    polygons.push_back({"pentagon G2-random5-s100",
                        {{2.987930662503136, 3.885646171548308}, {-7.873534921834826, 2.2913898274714075},
                         {-1.5991069406576723, -5.57115605524375}, {-0.19471000244473166, -1.7103358631747825},
                         {0.6645674944426091, -5.060058722847344}}});
    for (int n = 4; n <= 8; ++n)
        for (unsigned seed = 0; seed < 80; ++seed)
            polygons.push_back({"sharp star(" + std::to_string(n) + ", " + std::to_string(seed) + ")", prs_test::star(n, seed, 0.02)});
    for (const auto& [name, ring] : polygons) {
        auto P = prs_test::polygon_or_null(ring);
        if (!P) continue;
        const int n = P->size();
        std::vector<std::pair<Point, Point>> edges;
        for (int i = 0; i < n; ++i) edges.emplace_back(P->vertex(i), P->vertex(P->next(i)));
        for (int z = 0; z < n; ++z) {
            const bool v0 = visibility_general_position(*P, z);
            ++viewpoints;
            degenerate += !v0;
            VisibilityPolygon V;
            try {
                V = visibility_from_vertex(*P, z);
            } catch (const std::exception& e) {
                check(false, name + ": viewpoint " + std::to_string(z) + ": " + e.what());
                continue;
            }
            check(V.chain.front().vertex == P->next(z) && V.chain.back().vertex == P->prev(z),
                  name + ": chain runs from the successor to the predecessor");
            if (v0) {
                scanned += V.edges_scanned;
                size += n;
                check(V.edges_scanned <= n, name + ": linear scan");
                // The general algorithm gives exactly Joe and Simpson's chain.
                const auto G = visibility_from_vertex(*P, z, VisibilityMode::General);
                bool same = G.chain.size() == V.chain.size();
                for (size_t k = 0; same && k < V.chain.size(); ++k)
                    same = G.chain[k].p == V.chain[k].p && G.chain[k].vertex == V.chain[k].vertex &&
                           G.chain[k].edge == V.chain[k].edge && G.chain[k].hidden == V.chain[k].hidden;
                check(same, name + ": general algorithm differs from Joe and Simpson at viewpoint " + std::to_string(z));
                bool none_hidden = true;
                for (const auto& s : V.chain) none_hidden = none_hidden && !s.hidden;
                check(none_hidden, name + ": a hidden chain point under V0");
            }
            for (const auto& s : V.chain) hidden += s.hidden;
            // Points are vertices or lie on their edge.
            bool labels = true;
            for (const auto& s : V.chain) {
                if (s.vertex >= 0) labels = labels && P->vertex(s.vertex) == s.p;
                else if (s.edge >= 0)
                    labels = labels && orient(P->vertex(s.edge), P->vertex(P->next(s.edge)), s.p) == 0 &&
                             strictly_between(P->vertex(s.edge), P->vertex(P->next(s.edge)), s.p);
                else labels = false;
            }
            check(labels, name + ": chain points labelled with their vertex or edge");
            // Order: the chain runs counterclockwise around z, its polar angle measured from
            // z->s_0 never decreasing (a segment along a sight line keeps it), and no point
            // repeats. Callers walk the chain in this order.
            {
                const Point& Zp = P->vertex(z);
                detail::AngleFrom cmp{detail::direction(Zp, V.chain.front().p)};
                bool ordered = true;
                for (size_t k = 0; k + 1 < V.chain.size(); ++k) {
                    const Point& a = V.chain[k].p;
                    const Point& b = V.chain[k + 1].p;
                    if (a == b || cmp.less(detail::direction(Zp, b), detail::direction(Zp, a))) ordered = false;
                }
                check(ordered, name + ": chain in counterclockwise order around " + std::to_string(z));
                // Along a sight line (consecutive points on one ray from z), the distance from
                // z changes monotonically: the chain runs straight out or straight back.
                bool monotone = true;
                auto same_ray = [](const Point& u, const Point& v) {
                    return sgn(Rational(u.x * v.y - u.y * v.x)) == 0 && sgn(Rational(u.x * v.x + u.y * v.y)) > 0;
                };
                for (size_t k = 0; k + 2 < V.chain.size(); ++k) {
                    const Point a = detail::direction(Zp, V.chain[k].p), b = detail::direction(Zp, V.chain[k + 1].p),
                                c = detail::direction(Zp, V.chain[k + 2].p);
                    if (!same_ray(a, b) || !same_ray(b, c)) continue;
                    const Rational ta = a.x * a.x + a.y * a.y, tb = b.x * b.x + b.y * b.y, tc = c.x * c.x + c.y * c.y;
                    if ((ta < tb) != (tb < tc)) monotone = false;
                }
                check(monotone, name + ": chain monotone along each sight line from " + std::to_string(z));
            }
            // Visible vertices.
            std::set<int> in_chain, brute;
            for (const auto& s : V.chain)
                if (s.vertex >= 0 && !s.hidden && s.vertex != P->next(z) && s.vertex != P->prev(z)) in_chain.insert(s.vertex);
            for (int v = 0; v < n; ++v)
                if (v != z && visible_brute(*P, z, v)) brute.insert(v);
            check(in_chain == brute, name + ": visible vertices from " + std::to_string(z));
            // Radial function.
            std::vector<std::pair<Point, Point>> vis;
            for (size_t k = 0; k + 1 < V.chain.size(); ++k) vis.emplace_back(V.chain[k].p, V.chain[k + 1].p);
            const Point& Z = P->vertex(z);
            const Point& a = P->vertex(P->next(z));
            const Point& b = P->vertex(P->prev(z));
            const bool reflex = P->is_reflex(z);
            auto in_wedge = [&](const Point& d) {  // strictly inside the interior angle at z
                const Point A(a.x - Z.x, a.y - Z.y), B(b.x - Z.x, b.y - Z.y);
                const int ca = sgn(Rational(A.x * d.y - A.y * d.x)), cb = sgn(Rational(d.x * B.y - d.y * B.x));
                return reflex ? !(ca <= 0 && cb <= 0) && ca != 0 && cb != 0 : (ca > 0 && cb > 0);
            };
            std::vector<Point> dirs;
            for (int k = 0; k < 20; ++k) dirs.emplace_back(exact(U(g)), exact(U(g)));
            for (int v = 0; v < n; ++v)
                if (v != z) dirs.emplace_back(P->vertex(v).x - Z.x, P->vertex(v).y - Z.y);
            for (const auto& d : dirs) {
                if (!in_wedge(d)) continue;
                std::vector<std::pair<Point, Point>> others;
                for (int i = 0; i < n; ++i)
                    if (i != z && P->next(i) != z) others.push_back(edges[i]);
                check(first_hit(Z, d, others) == first_hit(Z, d, vis), name + ": first boundary point");
            }
        }
    }
    std::cout << "viewpoints " << viewpoints << " (" << degenerate << " where V0 fails, general algorithm; " << hidden
              << " hidden chain points), Joe and Simpson's edges scanned " << scanned << " for total size " << size << "\n";
    // Issue #14: on strictly convex polygons Auto emits the boundary directly; it must equal
    // Joe and Simpson's chain (AssumeGeneralPosition: V0 holds there) and the general
    // algorithm's, in both windings, from a triangle to a large ring. Concave polygons are
    // never classified convex.
    {
        long convex_views = 0;
        std::vector<std::pair<std::string, prs_test::Ring>> rings{{"triangle", {{0, 0}, {3, 1}, {1, 2}}}};
        for (unsigned seed = 0; seed < 12; ++seed) rings.emplace_back("convex " + std::to_string(seed), prs_test::convex(4 + 5 * static_cast<int>(seed), seed));
        rings.emplace_back("convex 600", prs_test::convex(600, 99));
        auto same = [](const VisibilityPolygon& x, const VisibilityPolygon& y) {
            if (x.chain.size() != y.chain.size()) return false;
            for (size_t k = 0; k < x.chain.size(); ++k)
                if (!(x.chain[k].p == y.chain[k].p) || x.chain[k].vertex != y.chain[k].vertex ||
                    x.chain[k].edge != y.chain[k].edge || x.chain[k].hidden != y.chain[k].hidden)
                    return false;
            return true;
        };
        for (const auto& [name, ring0] : rings)
            for (bool clockwise : {false, true}) {
                prs_test::Ring ring = ring0;
                if (clockwise) std::reverse(ring.begin(), ring.end());
                auto P = prs_test::polygon_or_null(ring);
                if (!P) continue;
                check(P->strictly_convex(), name + ": classified strictly convex");
                const int n = P->size();
                for (int z = 0; z < n; z += (n > 60 ? 37 : 1)) {
                    const auto fast = visibility_from_vertex(*P, z);
                    check(same(fast, visibility_from_vertex(*P, z, VisibilityMode::AssumeGeneralPosition)),
                          name + ": the direct chain differs from Joe and Simpson's at " + std::to_string(z));
                    if (n <= 60)
                        check(same(fast, visibility_from_vertex(*P, z, VisibilityMode::General)),
                              name + ": the direct chain differs from the general algorithm's at " + std::to_string(z));
                    ++convex_views;
                }
            }
        long concave = 0;
        for (const auto& [name, ring] : prs_test::corpus(30, 4, true)) {
            auto P = prs_test::polygon_or_null(ring);
            if (!P) continue;
            bool reflex = false;
            for (int i = 0; i < P->size(); ++i) reflex = reflex || P->is_reflex(i);
            check(P->strictly_convex() == !reflex, name + ": convexity classification");
            concave += reflex;
        }
        std::cout << "convex: " << convex_views << " viewpoints compared; " << concave << " concave polygons classified" << std::endl;
    }
    return prs_test::report("test_visibility");
}
