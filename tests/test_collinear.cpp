// Inputs with many collinear vertices (grid-snapped stars, rectilinear histograms, a
// cross, a staircase whose reflex vertices are aligned): build without error and answer
// axis-parallel, diagonal, random and vertex-directed rays exactly.
#include "check.hpp"
#include "prs/ray_shooter.hpp"

using namespace prs;
using prs_test::check;

int main() {
    std::mt19937_64 g(5);
    std::uniform_real_distribution<double> V(-1, 1);
    std::vector<std::pair<std::string, prs_test::Ring>> inputs;
    const int scale = prs_test::scale();
    for (int s = 0; s < 150 * scale; ++s)
        inputs.emplace_back("lattice/" + std::to_string(s), prs_test::lattice(5 + s % 40, s, 4 + s % 20));
    for (int s = 0; s < 30 * scale; ++s)
        inputs.emplace_back("histogram/" + std::to_string(s), prs_test::histogram(2 + s, s));
    for (const auto& [name, ring] : inputs) {
        if (!prs_test::polygon_or_null(ring)) continue;
        std::unique_ptr<RayShooter> rs;
        try {
            rs = std::make_unique<RayShooter>(ring);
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
        std::vector<Point> src(P.vertices());
        for (int i = 0; i < 20; ++i)  // sources on a fine grid: aligned with many vertices
            src.emplace_back(minx + (maxx - minx) * prs_test::frac(static_cast<long>(g() % 97), 96),
                             miny + (maxy - miny) * prs_test::frac(static_cast<long>(g() % 97), 96));
        for (const auto& s : src) {
            if (!contains_closed(P, s)) continue;
            std::vector<Point> ds{Point(1, 0),  Point(0, 1),  Point(-1, 0), Point(0, -1),
                                  Point(1, 1),  Point(1, -1), Point(exact(V(g)), exact(V(g)))};
            for (int k = 0; k < 2; ++k) {
                const Point& w = P.vertex(static_cast<int>(g() % n));
                if (w != s) ds.emplace_back(w.x - s.x, w.y - s.y);
            }
            for (const auto& d : ds) {
                try {
                    const Hit h = rs->shoot(s, d);
                    const auto bt = brute_force_foot(P, s, d);
                    check(bt && *bt == h.t, name + ": foot parameter");
                } catch (const std::exception& e) {
                    check(false, name + ": query: " + e.what());
                }
            }
        }
    }
    // Every ray between two vertices of hand-made rectilinear shapes.
    const std::vector<std::pair<std::string, prs_test::Ring>> shapes{
        {"rectangle", {{0, 0}, {4, 0}, {4, 3}, {0, 3}}},
        {"L", {{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 3}, {0, 3}}},
        {"U", {{0, 0}, {3, 0}, {3, 3}, {2, 3}, {2, 1}, {1, 1}, {1, 3}, {0, 3}}},
        {"cross", {{1, 0}, {2, 0}, {2, 1}, {3, 1}, {3, 2}, {2, 2}, {2, 3}, {1, 3}, {1, 2}, {0, 2}, {0, 1}, {1, 1}}},
        {"staircase", {{0, 0}, {3, 0}, {3, 1}, {2, 1}, {2, 2}, {1, 2}, {1, 3}, {0, 3}}},
        {"comb", {{0, 0}, {5, 0}, {5, 2}, {4, 2}, {4, 1}, {3, 1}, {3, 2}, {2, 2}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}}};
    for (const auto& [name, ring] : shapes) {
        const RayShooter rs(ring);
        const SimplePolygon& P = rs.polygon();
        for (int i = 0; i < P.size(); ++i)
            for (int j = 0; j < P.size(); ++j) {
                if (i == j) continue;
                const Point& a = P.vertex(i);
                const Point& b = P.vertex(j);
                const Point d(b.x - a.x, b.y - a.y);
                const auto bt = brute_force_foot(P, a, d);
                check(bt && *bt == rs.shoot(a, d).t, name + ": vertex-to-vertex ray");
            }
    }
    return prs_test::report("test_collinear");
}
