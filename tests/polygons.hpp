// Test polygon generators. Coordinates are binary64 values; every generator returns a
// simple polygon, and the random ones are in general position with probability one.
#pragma once

#include <algorithm>
#include <cmath>
#include <random>
#include <utility>
#include <vector>

namespace prs_test {

using Ring = std::vector<std::pair<double, double>>;

// Star-shaped polygon around the origin: jittered angles (every gap below pi, so the
// origin is in the kernel and the polygon is simple), random radii.
inline Ring star(int n, unsigned seed, double rmin = 0.2) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> uj(0.0, 0.9), ur(rmin, 1.0);
    std::vector<double> ang(n);
    for (int i = 0; i < n; ++i) ang[i] = 2 * 3.14159265358979323846 * (i + uj(g)) / n;
    Ring r;
    for (int i = 0; i < n; ++i) {
        const double rad = ur(g);
        r.emplace_back(rad * std::cos(ang[i]), rad * std::sin(ang[i]));
    }
    return r;
}

// Comb: a base with `teeth` narrow vertical teeth; slightly perturbed for general position.
inline Ring comb(int teeth, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> jit(-0.01, 0.01);
    Ring r;
    r.emplace_back(0.0 + jit(g), 0.0 + jit(g));
    r.emplace_back(2.0 * teeth + jit(g), 0.0 + jit(g));
    for (int t = teeth - 1; t >= 0; --t) {
        const double x = 2.0 * t;
        r.emplace_back(x + 1.6 + jit(g), 1.0 + jit(g));
        r.emplace_back(x + 1.2 + jit(g), 10.0 + jit(g));
        r.emplace_back(x + 0.8 + jit(g), 10.0 + jit(g));
        r.emplace_back(x + 0.4 + jit(g), 1.0 + jit(g));
    }
    return r;
}

// Aligned rectilinear comb with 4 * teeth + 4 vertices and many same-ray ties.
inline Ring aligned_comb(int teeth) {
    Ring ring{{0, 0}, {2.0 * teeth + 2, 0}, {2.0 * teeth + 2, 4}};
    for (int t = teeth - 1; t >= 0; --t) {
        const double x = 2.0 * t;
        ring.emplace_back(x + 3, 4);
        ring.emplace_back(x + 3, 1);
        ring.emplace_back(x + 2, 1);
        ring.emplace_back(x + 2, 4);
    }
    ring.emplace_back(0, 4);
    return ring;
}

// Square spiral corridor with `turns` quarter turns; perturbed for general position.
inline Ring spiral(int turns, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> jit(-0.02, 0.02);
    // Build the centre line, then offset to an inner and outer wall.
    std::vector<std::pair<double, double>> c;
    double x = 0, y = 0, len = 1.0;
    const int dx[4] = {1, 0, -1, 0}, dy[4] = {0, 1, 0, -1};
    c.emplace_back(x, y);
    for (int k = 0; k < turns; ++k) {
        x += dx[k % 4] * len;
        y += dy[k % 4] * len;
        c.emplace_back(x, y);
        len += 1.0;
    }
    const double w = 0.25;
    Ring outer, inner;
    const int m = static_cast<int>(c.size());
    for (int i = 0; i < m; ++i) {
        // offset direction: average of left normals of adjacent segments (square corners)
        double nx = 0, ny = 0;
        auto addn = [&](int a, int b) {
            const double ux = c[b].first - c[a].first, uy = c[b].second - c[a].second;
            const double L = std::hypot(ux, uy);
            nx += -uy / L;
            ny += ux / L;
        };
        if (i > 0) addn(i - 1, i);
        if (i + 1 < m) addn(i, i + 1);
        outer.emplace_back(c[i].first - w * nx + jit(g), c[i].second - w * ny + jit(g));
        inner.emplace_back(c[i].first + w * nx + jit(g), c[i].second + w * ny + jit(g));
    }
    Ring r = outer;
    for (int i = m - 1; i >= 0; --i) r.push_back(inner[i]);
    return r;
}

// Regular-ish convex polygon.
inline Ring convex(int n, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> ua(0.0, 2 * 3.14159265358979323846);
    std::vector<double> ang(n);
    for (auto& a : ang) a = ua(g);
    std::sort(ang.begin(), ang.end());
    Ring r;
    for (int i = 0; i < n; ++i) r.emplace_back(std::cos(ang[i]), std::sin(ang[i]));
    return r;
}

// Star polygon snapped to a small integer grid: many collinear vertex triples. Snapping
// can create repeated or straight consecutive vertices, which are dropped; the result
// may still be invalid, so callers skip inputs the polygon constructor rejects.
inline Ring lattice(int n, unsigned seed, int grid = 12) {
    Ring s = star(n, seed, 0.15), r;
    for (auto& [x, y] : s) {
        const double gx = std::round(x * grid), gy = std::round(y * grid);
        if (!r.empty() && r.back().first == gx && r.back().second == gy) continue;
        r.emplace_back(gx, gy);
    }
    if (r.size() > 1 && r.front() == r.back()) r.pop_back();
    bool changed = true;
    while (changed && r.size() > 3) {
        changed = false;
        for (size_t i = 0; i < r.size() && r.size() > 3; ++i) {
            const auto& a = r[(i + r.size() - 1) % r.size()];
            const auto& b = r[i];
            const auto& c = r[(i + 1) % r.size()];
            if ((b.first - a.first) * (c.second - a.second) - (b.second - a.second) * (c.first - a.first) == 0) {
                r.erase(r.begin() + static_cast<long>(i));
                changed = true;
            }
        }
    }
    return r;
}

// Rectilinear histogram: unit-width bars of random integer heights (consecutive heights
// differ), standing on a common base.
inline Ring histogram(int bars, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_int_distribution<int> uh(1, 6);
    std::vector<int> h(bars);
    for (int i = 0; i < bars; ++i) {
        do h[i] = uh(g);
        while (i > 0 && h[i] == h[i - 1]);
    }
    Ring r;
    r.emplace_back(0.0, 0.0);
    r.emplace_back(static_cast<double>(bars), 0.0);
    for (int i = bars - 1; i >= 0; --i) {
        r.emplace_back(static_cast<double>(i + 1), static_cast<double>(h[i]));
        r.emplace_back(static_cast<double>(i), static_cast<double>(h[i]));
    }
    return r;
}

}  // namespace prs_test
