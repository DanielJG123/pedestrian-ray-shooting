// Input validation: the O(n log n) simplicity sweep agrees with an O(n^2) check, and
// invalid inputs are rejected.
#include "check.hpp"

using namespace prs;
using prs_test::check;

static bool simple_brute(const SimplePolygon& P) {
    const int n = P.size();
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            if (j == i + 1 || (i == 0 && j == n - 1)) continue;
            if (segments_intersect(P.vertex(i), P.vertex(P.next(i)), P.vertex(j), P.vertex(P.next(j)))) return false;
        }
    return true;
}

int main() {
    // Random "polygons" from unsorted angles are often self-intersecting.
    std::mt19937_64 g(1);
    std::uniform_real_distribution<double> U(-1, 1);
    for (int s = 0; s < 3000 * prs_test::scale(); ++s) {
        prs_test::Ring r;
        const int n = 4 + s % 12;
        for (int i = 0; i < n; ++i) r.emplace_back(U(g), U(g));
        std::unique_ptr<SimplePolygon> unchecked;
        try {
            unchecked = std::make_unique<SimplePolygon>(r, false);
        } catch (const std::exception&) {
            continue;
        }
        bool sweep = true;
        try {
            SimplePolygon P(r);
        } catch (const InputError&) {
            sweep = false;
        }
        check(sweep == simple_brute(*unchecked), "simplicity sweep vs brute force, seed " + std::to_string(s));
    }
    // Lattice inputs exercise shared x and y coordinates.
    for (int s = 0; s < 500 * prs_test::scale(); ++s) {
        const auto r = prs_test::lattice(5 + s % 30, s, 3 + s % 8);
        std::unique_ptr<SimplePolygon> unchecked;
        try {
            unchecked = std::make_unique<SimplePolygon>(r, false);
        } catch (const std::exception&) {
            continue;
        }
        bool sweep = true;
        try {
            SimplePolygon P(r);
        } catch (const InputError&) {
            sweep = false;
        }
        check(sweep == simple_brute(*unchecked), "lattice simplicity, seed " + std::to_string(s));
    }
    auto rejects = [](const prs_test::Ring& r) {
        try {
            SimplePolygon P(r);
        } catch (const std::invalid_argument&) {
            return true;
        } catch (const DegenerateInput&) {
            return true;
        }
        return false;
    };
    check(rejects({{0, 0}, {1, 1}, {1, 0}, {0, 1}}), "bow tie rejected");
    check(rejects({{0, 0}, {1, 0}}), "two vertices rejected");
    check(rejects({{0, 0}, {1, 0}, {1, 0}, {0, 1}}), "repeated vertex rejected");
    check(rejects({{0, 0}, {1, 0}, {2, 0}, {0, 1}}), "straight vertex rejected");
    check(rejects({{0, 0}, {2, 0}, {2, 2}, {1, 0}, {0, 2}}), "touching boundary rejected");
    check(rejects({{0, 0}, {1, 0}, {std::nan(""), 1}}), "non-finite rejected");
    // Clockwise input is reversed and indices map back.
    SimplePolygon cw(prs_test::Ring{{0, 0}, {0, 1}, {1, 1}, {1, 0}});
    check(cw.reversed(), "clockwise input reversed");
    check(cw.vertex(0) == Point(1, 0) && cw.input_index(0) == 3, "clockwise vertex mapping");
    check(cw.input_edge(0) == 2, "clockwise edge mapping");  // stored (1,0)->(1,1) is input edge 2
    SimplePolygon closed(prs_test::Ring{{0, 0}, {1, 0}, {0, 1}, {0, 0}});
    check(closed.size() == 3, "closing duplicate dropped");
    return prs_test::report("test_polygon");
}
