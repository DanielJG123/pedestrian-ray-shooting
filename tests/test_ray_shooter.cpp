// End to end through the public RayShooter: sources anywhere (random points, mesh and
// polygon vertices, edge points, points sharing a coordinate with a vertex), outside
// sources rejected, both weight schemes, against the brute-force oracle.
#include "check.hpp"
#include "prs/ray_shooter.hpp"

using namespace prs;
using prs_test::check;

int main() {
    std::mt19937_64 g(11);
    std::uniform_real_distribution<double> H(0, 1), U(-1, 1);
    for (const auto& [name, ring] : prs_test::corpus(60, 8)) {
        if (!prs_test::polygon_or_null(ring)) continue;
        for (auto weights : {Options::Weights::Paper, Options::Weights::Uniform}) {
            Options opt;
            opt.weights = weights;
            std::unique_ptr<RayShooter> rs;
            try {
                rs = std::make_unique<RayShooter>(ring, opt);
            } catch (const std::exception& e) {
                check(false, name + ": build: " + e.what());
                continue;
            }
            const SimplePolygon& P = rs->polygon();
            const int n = P.size();
            Rational minx = P.vertex(0).x, maxx = minx, miny = P.vertex(0).y, maxy = miny;
            for (const auto& p : P.vertices()) {
                minx = std::min(minx, p.x);
                maxx = std::max(maxx, p.x);
                miny = std::min(miny, p.y);
                maxy = std::max(maxy, p.y);
            }
            std::vector<Point> src;
            for (int i = 0; i < 40; ++i) src.emplace_back(minx + (maxx - minx) * exact(H(g)), miny + (maxy - miny) * exact(H(g)));
            for (int i = 0; i < 10; ++i) {
                const Point& v = P.vertex(static_cast<int>(g() % n));
                src.emplace_back(v.x, miny + (maxy - miny) * exact(H(g)));
            }
            for (const auto& p : rs->mesh().point) src.push_back(p);
            for (int e = 0; e < n; ++e) {
                const Rational u = exact(H(g));
                const Point& a = P.vertex(e);
                const Point& b = P.vertex(P.next(e));
                src.emplace_back(a.x + u * (b.x - a.x), a.y + u * (b.y - a.y));
            }
            for (const auto& s : src) {
                const bool in = contains_closed(P, s);
                std::vector<Point> ds{Point(exact(U(g)), exact(U(g))), Point(1, 0), Point(0, 1), Point(-1, -1)};
                const Point& w = P.vertex(static_cast<int>(g() % n));
                if (w != s) ds.emplace_back(w.x - s.x, w.y - s.y);
                for (const auto& d : ds) {
                    if (!in) {
                        bool rejected = false;
                        try {
                            rs->shoot(s, d);
                        } catch (const std::invalid_argument&) {
                            rejected = true;
                        }
                        check(rejected, name + ": outside source rejected");
                        continue;
                    }
                    try {
                        const Hit h = rs->shoot(s, d);
                        const auto bt = brute_force_foot(P, s, d);
                        check(bt && *bt == h.t, name + ": foot parameter");
                        check(h.foot == Point(s.x + h.t * d.x, s.y + h.t * d.y), name + ": foot point");
                    } catch (const std::exception& e) {
                        check(false, name + ": query: " + e.what());
                    }
                }
            }
        }
    }
    return prs_test::report("test_ray_shooter");
}
