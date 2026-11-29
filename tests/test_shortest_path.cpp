// Funnel geodesics against Dijkstra on the exact visibility graph: equal lengths, every
// hop a visible segment that passes through no other vertex.
#include "check.hpp"
#include "prs/shortest_path.hpp"

#include <cmath>

using namespace prs;
using prs_test::check;

static bool visible(const SimplePolygon& P, int u, int v) {
    const int n = P.size();
    if (P.next(u) == v || P.next(v) == u) return true;
    for (int i = 0; i < n; ++i) {
        const int j = P.next(i);
        if (i == u || i == v || j == u || j == v) continue;
        if (segments_intersect(P.vertex(u), P.vertex(v), P.vertex(i), P.vertex(j))) return false;
    }
    // Edges at u or v may only touch the segment at u or v.
    for (int w : {u, v})
        for (int x : {P.prev(w), P.next(w)}) {
            if (x == u || x == v) continue;
            if (orient(P.vertex(u), P.vertex(v), P.vertex(x)) == 0 &&
                strictly_between(P.vertex(u), P.vertex(v), P.vertex(x)))
                return false;
        }
    const Point m((P.vertex(u).x + P.vertex(v).x) / 2, (P.vertex(u).y + P.vertex(v).y) / 2);
    return contains_closed(P, m);
}

static double len(const SimplePolygon& P, int a, int b) {
    return std::hypot(Rational(P.vertex(a).x - P.vertex(b).x).get_d(), Rational(P.vertex(a).y - P.vertex(b).y).get_d());
}

int main() {
    for (const auto& [name, ring] : prs_test::corpus(40, 10)) {
        auto P = prs_test::polygon_or_null(ring);
        if (!P || P->size() > 48) continue;
        const Triangulation T = triangulate(*P);
        const GeodesicOracle G(*P, T);
        const int n = P->size();
        std::vector<std::vector<double>> w(n, std::vector<double>(n, 1e300));
        for (int a = 0; a < n; ++a)
            for (int b = a + 1; b < n; ++b)
                if (visible(*P, a, b)) w[a][b] = w[b][a] = len(*P, a, b);
        for (int src = 0; src < n; ++src) {
            std::vector<double> d(n, 1e300);
            std::vector<char> done(n, 0);
            d[src] = 0;
            for (int it = 0; it < n; ++it) {
                int x = -1;
                for (int i = 0; i < n; ++i)
                    if (!done[i] && (x < 0 || d[i] < d[x])) x = i;
                done[x] = 1;
                for (int y = 0; y < n; ++y)
                    if (w[x][y] < 1e299) d[y] = std::min(d[y], d[x] + w[x][y]);
            }
            for (int dst = 0; dst < n; ++dst) {
                const auto p = G.path(src, dst);
                // Issue #14: the direct paths (adjacent vertices, strictly convex polygons) are
                // the funnel's.
                check(p == G.funnel_path(src, dst), name + ": path differs from the funnel's");
                double L = 0;
                bool hops = p.front() == src && p.back() == dst;
                for (size_t i = 0; i + 1 < p.size(); ++i) {
                    L += len(*P, p[i], p[i + 1]);
                    hops = hops && visible(*P, p[i], p[i + 1]);
                }
                check(hops, name + ": path hops visible");
                check(std::fabs(L - d[dst]) <= 1e-9 * (1 + d[dst]), name + ": path length");
            }
        }
    }
    return prs_test::report("test_shortest_path");
}
