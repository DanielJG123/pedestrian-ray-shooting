// Minimal test harness: CHECK records failures and prints the first few.
#pragma once

#include "prs/brute_force.hpp"
#include "polygons.hpp"

#include <cstdlib>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>

namespace prs_test {

inline long& failures() {
    static long f = 0;
    return f;
}
inline long& checks() {
    static long c = 0;
    return c;
}

inline void check(bool ok, const std::string& what) {
    ++checks();
    if (ok) return;
    if (++failures() <= 10) std::cerr << "FAILED: " << what << "\n";
}

// PRS_TEST_SCALE=k multiplies the number of random inputs (default 1) for longer runs.
// a / b in canonical form (GMP requires canonical operands; Rational(a, b) does not reduce).
inline prs::Rational frac(long a, long b) {
    prs::Rational r(a, b);
    r.canonicalize();
    return r;
}

inline int scale() {
    const char* v = std::getenv("PRS_TEST_SCALE");
    const int k = v ? std::atoi(v) : 1;
    return k > 0 ? k : 1;
}

inline int report(const char* name) {
    std::cout << name << ": " << checks() << " checks, " << failures() << " failures\n";
    return failures() == 0 ? 0 : 1;
}

// Polygon families used across tests, keyed by family name and seed.
inline std::vector<std::pair<std::string, Ring>> corpus(int stars, int others, bool collinear = true) {
    std::vector<std::pair<std::string, Ring>> out;
    stars *= scale();
    others *= scale();
    for (int s = 0; s < stars; ++s) out.emplace_back("star/" + std::to_string(s), star(3 + s % 60, s, 0.05));
    for (int s = 0; s < others; ++s) {
        out.emplace_back("comb/" + std::to_string(s), comb(1 + s, s));
        out.emplace_back("spiral/" + std::to_string(s), spiral(2 + s, s));
        out.emplace_back("convex/" + std::to_string(s), convex(3 + 2 * s, s));
        if (collinear) {
            out.emplace_back("histogram/" + std::to_string(s), histogram(2 + s, s));
            out.emplace_back("lattice/" + std::to_string(s), lattice(5 + 2 * s, s, 4 + s % 12));
        }
    }
    out.emplace_back("cross", Ring{{1, 0}, {2, 0}, {2, 1}, {3, 1}, {3, 2}, {2, 2}, {2, 3}, {1, 3}, {1, 2}, {0, 2},
                                   {0, 1}, {1, 1}});
    out.emplace_back("staircase", Ring{{0, 0}, {3, 0}, {3, 1}, {2, 1}, {2, 2}, {1, 2}, {1, 3}, {0, 3}});
    return out;
}

// The polygon, or null if the input is invalid (lattice snapping can produce such inputs).
inline std::unique_ptr<prs::SimplePolygon> polygon_or_null(const Ring& r) {
    try {
        return std::make_unique<prs::SimplePolygon>(r);
    } catch (const prs::InputError&) {
        return nullptr;
    } catch (const prs::DegenerateInput&) {
        return nullptr;
    }
}

}  // namespace prs_test
