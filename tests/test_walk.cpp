// The walk against the brute-force oracle: rays from every vertex (random directions,
// toward other vertices, along both incident edges) and from points on every edge
// (random, along, into and out of the polygon), with both weight schemes. Issue #13: every
// query is also run by a reference walker that evaluates all three vertices of every face;
// the hits must be identical (feature, parameter, faces visited, located face or vertex),
// with at most as many side tests. Rays from faces and target-location walks are added.
#include "check.hpp"
#include "prs/weights.hpp"

using namespace prs;
using prs_test::check;

int main() {
    // Review of #27: RayHit's members keep their order, so positional aggregate initialization
    // written for the earlier layout means the same fields (side_tests comes last).
    {
        using H = RayHit<Rational>;
        const H hit{H::Edge, -1, 0, 1, 0, 7, -1, true};
        check(hit.located_face == 7 && hit.located_vertex == -1 && hit.aligned && hit.side_tests == 0,
              "RayHit: positional initialization of the earlier fields is unchanged");
    }
    long walks = 0, side_tests = 0, reference_tests = 0;
    std::mt19937_64 g(7);
    std::uniform_real_distribution<double> U(-1, 1), H(0, 1);
    for (const auto& [name, ring] : prs_test::corpus(80, 10)) {
        auto P = prs_test::polygon_or_null(ring);
        if (!P) continue;
        const std::string& where = name;  // lambdas capture this, not the structured binding (C++17)
        const Triangulation T = triangulate(*P);
        const GeodesicOracle G(*P, T);
        const GeodesicDecomposition D = build_geodesic_decomposition(*P, G);
        const SteinerTriangulation U1 = build_steiner_triangulation(*P, D, uniform_weights(D));
        const ChainWeights W = hershberger_suri_weights(*P, D, U1.mesh, true);
        const SteinerTriangulation S = build_steiner_triangulation(*P, D, W);
        const int n = P->size();
        for (const Mesh* M : {&U1.mesh, &S.mesh}) {
            const MeshWalker<Rational> walker(*M);
            MeshWalker<Rational> reference(*M);
            reference.set_reuse_sides(false);
            auto same = [&](const RayHit<Rational>& h, const RayHit<Rational>& r, const char* what) {
                check(h.kind == r.kind && h.feature == r.feature && h.t_num == r.t_num && h.t_den == r.t_den &&
                          h.faces_visited == r.faces_visited && h.located_face == r.located_face &&
                          h.located_vertex == r.located_vertex && h.aligned == r.aligned,
                      where + ": " + what + ": differs from the reference walk");
                check(h.side_tests <= r.side_tests, where + ": " + what + ": more side tests than the reference");
                side_tests += h.side_tests;
                reference_tests += r.side_tests;
                ++walks;
            };
            // The query `q` on both walkers; returns the hit of the one with reuse.
            auto both = [&](const char* what, const auto& q) {
                const RayHit<Rational> h = q(walker);
                same(h, q(reference), what);
                return h;
            };
            auto compare = [&](const RayHit<Rational>& h, const Point& s, const Point& d, const char* what) {
                const auto bt = brute_force_foot(*P, s, d);
                check(bt && *bt == h.t_num / h.t_den, where + ": " + what);
            };
            for (int v = 0; v < n; ++v) {
                const Point& s = P->vertex(v);
                std::vector<Point> dirs{Point(exact(U(g)), exact(U(g))),
                                        Point(P->vertex(P->next(v)).x - s.x, P->vertex(P->next(v)).y - s.y),
                                        Point(P->vertex(P->prev(v)).x - s.x, P->vertex(P->prev(v)).y - s.y)};
                const int w = (v + 1 + static_cast<int>(g() % (n - 1))) % n;
                dirs.emplace_back(P->vertex(w).x - s.x, P->vertex(w).y - s.y);
                for (const auto& d : dirs)
                    compare(both("vertex ray", [&](const auto& w) { return w.from_vertex(v, s.x, s.y, d.x, d.y); }), s, d, "vertex ray");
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
                for (const auto& d : dirs)
                    compare(both("edge ray", [&](const auto& w) { return w.from_edge(h, s.x, s.y, d.x, d.y); }), s, d, "edge ray");
                // Point location from the edge point to the centroid of the face on its inner side.
                const int f = h / 3;
                if (!M->flat[f]) {
                    const auto& F = M->face[f];
                    const Point c((M->point[F[0]].x + M->point[F[1]].x + M->point[F[2]].x) / 3,
                                  (M->point[F[0]].y + M->point[F[1]].y + M->point[F[2]].y) / 3);
                    if (c != s) both("location walk", [&](const auto& w) { return w.locate_from_edge(e, s, c); });
                }
            }
            // Rays from the centroids of some proper faces.
            for (int f = 0; f < static_cast<int>(M->face.size()); f += 7) {
                if (M->flat[f]) continue;
                const auto& F = M->face[f];
                const Point c((M->point[F[0]].x + M->point[F[1]].x + M->point[F[2]].x) / 3,
                              (M->point[F[0]].y + M->point[F[1]].y + M->point[F[2]].y) / 3);
                const Point d(exact(U(g)), exact(U(g)));
                if (d.x == 0 && d.y == 0) continue;
                compare(both("face ray", [&](const auto& w) { return w.from_face(f, c.x, c.y, d.x, d.y); }), c, d, "face ray");
            }
        }
    }
    std::cout << "walks " << walks << ", side tests " << side_tests << " (reference " << reference_tests << ")" << std::endl;
    return prs_test::report("test_walk");
}
