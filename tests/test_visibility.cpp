// Joe-Simpson visibility polygons from every vertex against brute force: the set of
// visible vertices, and, along random directions and directions through every vertex,
// the first point of the polygon boundary seen from the viewpoint.
#include "check.hpp"
#include "prs/visibility.hpp"

#include <set>

using namespace prs;
using prs_test::check;

// v visible from z: the open segment (z v) lies in the open interior (general position).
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
    long viewpoints = 0, skipped = 0, scanned = 0, size = 0;
    auto polygons = prs_test::corpus(50, 8, false);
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
            if (!visibility_general_position(*P, z)) {
                ++skipped;
                continue;
            }
            ++viewpoints;
            VisibilityPolygon V;
            try {
                V = visibility_from_vertex(*P, z);
            } catch (const std::exception& e) {
                check(false, name + ": viewpoint " + std::to_string(z) + ": " + e.what());
                continue;
            }
            scanned += V.edges_scanned;
            size += n;
            check(V.chain.front().vertex == P->next(z) && V.chain.back().vertex == P->prev(z),
                  name + ": chain runs from the successor to the predecessor");
            check(V.edges_scanned <= n, name + ": linear scan");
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
            }
            // Visible vertices.
            std::set<int> in_chain, brute;
            for (const auto& s : V.chain)
                if (s.vertex >= 0 && s.vertex != P->next(z) && s.vertex != P->prev(z)) in_chain.insert(s.vertex);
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
    std::cout << "viewpoints " << viewpoints << " (skipped " << skipped << " not in general position), edges scanned "
              << scanned << " for total size " << size << "\n";
    return prs_test::report("test_visibility");
}
