// The walk against the brute-force oracle: rays from every vertex (random directions,
// toward other vertices, along both incident edges) and from points on every edge
// (random, along, into and out of the polygon), with both weight schemes.
#include "check.hpp"
#include "prs/weights.hpp"

using namespace prs;
using prs_test::check;

int main() {
    std::mt19937_64 g(7);
    std::uniform_real_distribution<double> U(-1, 1), H(0, 1);
    for (const auto& [name, ring] : prs_test::corpus(80, 10)) {
        auto P = prs_test::polygon_or_null(ring);
        if (!P) continue;
        const Triangulation T = triangulate(*P);
        const GeodesicOracle G(*P, T);
        const GeodesicDecomposition D = build_geodesic_decomposition(*P, G);
        const SteinerTriangulation U1 = build_steiner_triangulation(*P, D, uniform_weights(D));
        const ChainWeights W = hershberger_suri_weights(*P, D, &U1.mesh, true);
        const SteinerTriangulation S = build_steiner_triangulation(*P, D, W);
        const int n = P->size();
        for (const Mesh* M : {&U1.mesh, &S.mesh}) {
            const MeshWalker<Rational> walker(*M);
            auto compare = [&](const RayHit<Rational>& h, const Point& s, const Point& d, const char* what) {
                const auto bt = brute_force_foot(*P, s, d);
                check(bt && *bt == h.t_num / h.t_den, name + ": " + what);
            };
            for (int v = 0; v < n; ++v) {
                const Point& s = P->vertex(v);
                std::vector<Point> dirs{Point(exact(U(g)), exact(U(g))),
                                        Point(P->vertex(P->next(v)).x - s.x, P->vertex(P->next(v)).y - s.y),
                                        Point(P->vertex(P->prev(v)).x - s.x, P->vertex(P->prev(v)).y - s.y)};
                const int w = (v + 1 + static_cast<int>(g() % (n - 1))) % n;
                dirs.emplace_back(P->vertex(w).x - s.x, P->vertex(w).y - s.y);
                for (const auto& d : dirs) compare(walker.from_vertex(v, s.x, s.y, d.x, d.y), s, d, "vertex ray");
            }
            for (int e = 0; e < n; ++e) {
                const Point& a = P->vertex(e);
                const Point& b = P->vertex(P->next(e));
                const Rational u = exact(H(g));
                if (u == 0 || u == 1) continue;
                const Point s(a.x + u * (b.x - a.x), a.y + u * (b.y - a.y));
                const int h = M->fan[e][0];
                const std::vector<Point> dirs{Point(exact(U(g)), exact(U(g))), Point(b.x - a.x, b.y - a.y),
                                              Point(a.x - b.x, a.y - b.y), Point(a.y - b.y, b.x - a.x),
                                              Point(b.y - a.y, a.x - b.x)};
                for (const auto& d : dirs) compare(walker.from_edge(h, s.x, s.y, d.x, d.y), s, d, "edge ray");
            }
        }
    }
    return prs_test::report("test_walk");
}
