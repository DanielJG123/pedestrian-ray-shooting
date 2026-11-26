// Mirror and rotation invariance: mirroring the polygon, the source and the direction,
// or rotating them by the exact rational rotations of the 3-4-5 and 5-12-13 triangles or
// a quarter turn, must give the same foot parameter. These transformed inputs produce
// different triangulations, geodesics and Steiner points.
#include "check.hpp"
#include "prs/ray_shooter.hpp"

using namespace prs;
using prs_test::check;

int main() {
    std::mt19937_64 g(21);
    std::uniform_real_distribution<double> H(0, 1), U(-1, 1);
    struct Map {
        const char* name;
        Rational a, b, c, d;  // (x, y) -> (a x + b y, c x + d y)
    };
    const std::vector<Map> maps{{"mirror", -1, 0, 0, 1},
                                {"quarter", 0, -1, 1, 0},
                                {"r345", Rational(3, 5), Rational(-4, 5), Rational(4, 5), Rational(3, 5)},
                                {"r51213", Rational(5, 13), Rational(-12, 13), Rational(12, 13), Rational(5, 13)}};
    for (const auto& [name, ring] : prs_test::corpus(30, 6)) {
        auto base = prs_test::polygon_or_null(ring);
        if (!base) continue;
        std::vector<Point> pts;
        for (const auto& [x, y] : ring) pts.emplace_back(exact(x), exact(y));
        const RayShooter rs(pts);
        const SimplePolygon& P = rs.polygon();
        std::vector<std::pair<Point, Point>> queries;
        for (int v = 0; v < P.size(); v += std::max(1, P.size() / 12)) {
            const Point& s = P.vertex(v);
            queries.emplace_back(s, Point(exact(U(g)), exact(U(g))));
            const Point& w = P.vertex((v + P.size() / 2) % P.size());
            if (w != s) queries.emplace_back(s, Point(w.x - s.x, w.y - s.y));
        }
        for (const auto& m : maps) {
            std::vector<Point> q;
            for (const auto& p : pts) q.emplace_back(m.a * p.x + m.b * p.y, m.c * p.x + m.d * p.y);
            const RayShooter rt(q);
            for (const auto& [s, d] : queries) {
                const Hit h0 = rs.shoot(s, d);
                const Hit h1 = rt.shoot(Point(m.a * s.x + m.b * s.y, m.c * s.x + m.d * s.y),
                                        Point(m.a * d.x + m.b * d.y, m.c * d.x + m.d * d.y));
                check(h0.t == h1.t, name + ": " + m.name + " foot parameter");
                check(h0.kind == h1.kind && h0.index == h1.index, name + ": " + m.name + " feature");
            }
        }
    }
    return prs_test::report("test_invariance");
}
