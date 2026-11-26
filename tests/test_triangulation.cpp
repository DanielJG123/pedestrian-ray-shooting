// Monotone-partition triangulation: n-2 counterclockwise triangles whose areas sum to the
// polygon's, with consistent adjacency.
#include "check.hpp"
#include "prs/triangulation.hpp"

using namespace prs;
using prs_test::check;

int main() {
    for (const auto& [name, ring] : prs_test::corpus(300, 25)) {
        auto P = prs_test::polygon_or_null(ring);
        if (!P) continue;
        Triangulation T;
        try {
            T = triangulate(*P);
        } catch (const std::exception& e) {
            check(false, name + ": " + e.what());
            continue;
        }
        check(static_cast<int>(T.tri.size()) == P->size() - 2, name + ": triangle count");
        Rational area = 0;
        bool positive = true;
        for (const auto& t : T.tri) {
            const Rational a = cross3(P->vertex(t[0]), P->vertex(t[1]), P->vertex(t[2]));
            positive = positive && sgn(a) > 0;
            area += a;
        }
        check(positive, name + ": counterclockwise triangles");
        check(area == P->twice_area(), name + ": areas sum to the polygon area");
        bool adjacency = true;
        for (size_t t = 0; t < T.tri.size(); ++t)
            for (int k = 0; k < 3; ++k) {
                const int s = T.nbr[t][k];
                const int a = T.tri[t][k], b = T.tri[t][(k + 1) % 3];
                if (s < 0) {
                    adjacency = adjacency && b == P->next(a);
                    continue;
                }
                bool found = false;
                for (int j = 0; j < 3; ++j)
                    found = found || (T.tri[s][j] == b && T.tri[s][(j + 1) % 3] == a && T.nbr[s][j] == static_cast<int>(t));
                adjacency = adjacency && found;
            }
        check(adjacency, name + ": adjacency");
    }
    return prs_test::report("test_triangulation");
}
