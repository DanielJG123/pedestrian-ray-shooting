// Point location: the trapezoidal map classifies points as outside, on a vertex, on an
// edge, or above an edge, consistently with exact containment.
#include "check.hpp"
#include "prs/point_location.hpp"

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
    return prs_test::report("test_point_location");
}
