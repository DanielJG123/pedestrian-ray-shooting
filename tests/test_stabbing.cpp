// The property the structure exists for: a ray crosses O(log n) triangles. In a convex
// polygon the Steiner triangulation is Dobkin and Kirkpatrick's hierarchy, and a chord
// crosses at most 2 log2(n) triangles, while an ordinary triangulation can force a
// linear number. Other families are checked against a generous c log2(n) bound.
#include "check.hpp"
#include "prs/ray_shooter.hpp"

#include <cmath>

using namespace prs;
using prs_test::check;

int main() {
    const int max_n = 1024 * prs_test::scale();
    for (int n = 16; n <= max_n; n *= 2) {
        for (const std::string family : {"convex", "star", "comb", "spiral"}) {
            prs_test::Ring ring;
            if (family == "convex") ring = prs_test::convex(n, 4000u + n);
            else if (family == "star") ring = prs_test::star(n, 1000u + n, 0.05);
            else if (family == "comb") ring = prs_test::comb(std::max(1, (n - 2) / 4), 2000u + n);
            else ring = prs_test::spiral(std::max(2, n / 2 - 1), 3000u + n);
            const RayShooter rs(ring);
            const SimplePolygon& P = rs.polygon();
            const double lg = std::log2(static_cast<double>(P.size()));
            std::mt19937_64 g(n);
            long worst = 0;
            for (int k = 0; k < 200; ++k) {
                const int v = static_cast<int>(g() % P.size());
                int w = static_cast<int>(g() % P.size());
                if (w == v) w = P.next(v);
                const Point d(P.vertex(w).x - P.vertex(v).x, P.vertex(w).y - P.vertex(v).y);
                worst = std::max(worst, rs.shoot_from_vertex(P.input_index(v), d).faces_visited);
            }
            const std::string what = family + "/" + std::to_string(P.size());
            if (family == "convex") check(worst <= 2 * lg + 1, what + ": convex chords cross at most 2 log n + 1 triangles");
            else check(worst <= 8 * lg + 8, what + ": walk within 8 log n + 8 triangles");
            check(rs.mesh().face.size() <= 20u * static_cast<size_t>(P.size()), what + ": linear size");
        }
    }
    return prs_test::report("test_stabbing");
}
