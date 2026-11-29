// Point location: the trapezoidal map classifies points as outside, on a vertex, on an
// edge, or above an edge, consistently with exact containment. Issue #15: the ray shooter's
// degenerate fallback with the face index gives the same rays as the exact scan.
#include "check.hpp"
#include "prs/point_location.hpp"
#include "prs/ray_shooter.hpp"

using namespace prs;
using prs_test::check;

int main() {
    std::mt19937_64 g(3);
    std::uniform_real_distribution<double> H(0, 1);
    for (const auto& [name, ring] : prs_test::corpus(150, 15)) {
        auto P = prs_test::polygon_or_null(ring);
        if (!P) continue;
        const PointLocator L(*P);
        Rational minx = P->vertex(0).x, maxx = minx, miny = P->vertex(0).y, maxy = miny;
        for (const auto& p : P->vertices()) {
            minx = std::min(minx, p.x);
            maxx = std::max(maxx, p.x);
            miny = std::min(miny, p.y);
            maxy = std::max(maxy, p.y);
        }
        std::vector<Point> qs;
        for (int i = 0; i < 300; ++i)
            qs.emplace_back(minx - 1 + (maxx - minx + 2) * exact(H(g)), miny - 1 + (maxy - miny + 2) * exact(H(g)));
        for (int i = 0; i < 40; ++i)  // grid points share coordinates with vertices
            qs.emplace_back(minx + (maxx - minx) * prs_test::frac(static_cast<long>(g() % 9), 8),
                            miny + (maxy - miny) * prs_test::frac(static_cast<long>(g() % 9), 8));
        for (const auto& p : P->vertices()) qs.push_back(p);
        for (int e = 0; e < P->size(); ++e) {
            const Point& a = P->vertex(e);
            const Point& b = P->vertex(P->next(e));
            qs.emplace_back((a.x + b.x) / 2, (a.y + b.y) / 2);
        }
        for (const auto& q : qs) {
            const auto r = L.locate(q);
            const bool in = contains_closed(*P, q);
            using R = PointLocator::Result;
            if (!in) {
                check(r.kind == R::Outside, name + ": outside point");
                continue;
            }
            switch (r.kind) {
                case R::Outside: check(false, name + ": inside point reported outside"); break;
                case R::AtVertex: check(P->vertex(r.index) == q, name + ": vertex"); break;
                case R::OnEdge: {
                    const Point& a = P->vertex(r.index);
                    const Point& b = P->vertex(P->next(r.index));
                    check(orient(a, b, q) == 0 && strictly_between(a, b, q), name + ": on edge");
                    break;
                }
                case R::AboveEdge: {
                    const Point& a = P->vertex(r.index);
                    const Point& b = P->vertex(P->next(r.index));
                    // The edge is below q (q is left of the edge's direction or above it in x-order)
                    // and the trapezoid's x-range contains q.
                    check(orient(a, b, q) > 0, name + ": interior side of the edge below");
                    check(r.left->x <= q.x && q.x <= r.right->x, name + ": trapezoid x-range");
                    break;
                }
            }
        }
    }
    // Issue #15: sources on the vertical lines through mesh points (where the fallback runs),
    // on rectilinear and grid polygons and the review's cross; rays from the indexed and the
    // scanning shooter must be identical, and the fallback must actually run.
    {
        long rays = 0;
        LocateStats with, without;
        std::vector<std::pair<std::string, std::vector<Point>>> rings;
        rings.emplace_back("cross", std::vector<Point>{{1, 0}, {2, 0}, {2, 1}, {3, 1}, {3, 2}, {2, 2},
                                                       {2, 3}, {1, 3}, {1, 2}, {0, 2}, {0, 1}, {1, 1}});
        for (unsigned seed = 1; seed <= 4; ++seed) {
            std::vector<Point> h, l;
            for (const auto& [x, y] : prs_test::histogram(10 + 3 * static_cast<int>(seed), seed)) h.emplace_back(exact(x), exact(y));
            for (const auto& [x, y] : prs_test::lattice(30, seed, 8)) l.emplace_back(exact(x), exact(y));
            rings.emplace_back("histogram " + std::to_string(seed), h);
            rings.emplace_back("lattice " + std::to_string(seed), l);
        }
        for (const auto& [name, ring] : rings) {
            std::unique_ptr<RayShooter> fast, scan;
            try {
                Options o;
                fast = std::make_unique<RayShooter>(ring, o);
                o.index_fallback = false;
                scan = std::make_unique<RayShooter>(ring, o);
            } catch (const std::exception&) {
                continue;  // not a valid input (the lattice generator can repeat a vertex)
            }
            const Mesh& M = fast->mesh();
            Rational miny = M.point[0].y, maxy = miny;
            for (const auto& p : M.point) miny = std::min(miny, p.y), maxy = std::max(maxy, p.y);
            std::vector<Point> qs;
            for (const auto& p : M.point) {
                qs.push_back(p);  // mesh vertices
                for (int k = 1; k <= 7; ++k) qs.emplace_back(p.x, miny + (maxy - miny) * Rational(k, 8));  // its vertical line
            }
            for (const auto& F : M.face)  // points on mesh edges
                for (int k = 0; k < 3; ++k) {
                    const Point& a = M.point[F[k]];
                    const Point& b = M.point[F[(k + 1) % 3]];
                    qs.emplace_back((a.x + b.x) / 2, (a.y + b.y) / 2);
                }
            for (const auto& q : qs) {
                if (!contains_closed(fast->polygon(), q)) continue;
                for (const Point& d : {Point(1, 0), Point(0, 1), Point(-1, 0), Point(0, -1), Point(exact(H(g) - 0.5), exact(H(g) - 0.5))}) {
                    if (d.x == 0 && d.y == 0) continue;
                    const Hit a = fast->shoot(q, d), b = scan->shoot(q, d);
                    check(a.kind == b.kind && a.index == b.index && a.t == b.t && a.foot == b.foot && a.faces_visited == b.faces_visited,
                          name + ": the indexed fallback gives another ray");
                    ++rays;
                }
            }
            const LocateStats x = fast->locate_stats(), y = scan->locate_stats();
            check(x.fallbacks == y.fallbacks, name + ": the same queries take the fallback");
            with.fallbacks += x.fallbacks, with.faces_tested += x.faces_tested;
            without.fallbacks += y.fallbacks, without.faces_tested += y.faces_tested;
        }
        std::cout << "fallback: " << rays << " rays, " << with.fallbacks << " fallbacks; faces tested " << with.faces_tested
                  << " with the index, " << without.faces_tested << " by the scan" << std::endl;
        check(with.fallbacks > 0, "the fallback was exercised");
        // Review of #28: a face-index build that fails (std::bad_alloc after a partial build)
        // publishes nothing; that query is answered by the scan, and the next one builds the
        // index and answers from it. On the review's cross, the source (1, 3/2) takes the
        // fallback (a zero-width trapezoid).
        {
            const std::vector<Point> cross{{1, 0}, {2, 0}, {2, 1}, {3, 1}, {3, 2}, {2, 2},
                                           {2, 3}, {1, 3}, {1, 2}, {0, 2}, {0, 1}, {1, 1}};
            Options o;
            o.index_fallback = false;
            const RayShooter scan(cross, o);
            const RayShooter fast(cross);
            const Point q(1, Rational(3, 2)), d(1, 0);
            const Hit want = scan.shoot(q, d);
            detail::face_index_faults() = 1;
            bool ok = true;
            for (int k = 0; k < 2; ++k) {
                try {
                    const Hit h = fast.shoot(q, d);
                    ok = ok && h.kind == want.kind && h.index == want.index && h.t == want.t && h.foot == want.foot;
                } catch (const std::exception& e) {
                    ok = false;
                    std::cout << "fallback after a failed index build: " << e.what() << std::endl;
                }
            }
            detail::face_index_faults() = 0;
            const LocateStats st = fast.locate_stats();
            check(ok, "a fallback query is answered correctly after a failed index build, and after the retry");
            check(st.failed_builds == 1 && st.fallbacks == 2, "one failed build, then a successful one");
        }
        check(with.faces_tested < without.faces_tested, "the index tests fewer faces");
    }
    return prs_test::report("test_point_location");
}
