// Brute-force exact ray shooting, O(n^2) per query: an independent reference for tests.
// It shares no code with the walk beyond the exact number type.
#pragma once

#include "polygon.hpp"

#include <algorithm>
#include <optional>
#include <vector>

namespace prs {

// True when q lies in the closed polygon.
inline bool contains_closed(const SimplePolygon& P, const Point& q) {
    const int n = P.size();
    bool inside = false;
    for (int i = 0; i < n; ++i) {
        const Point& a = P.vertex(i);
        const Point& b = P.vertex(P.next(i));
        if (orient(a, b, q) == 0 && std::min(a.x, b.x) <= q.x && q.x <= std::max(a.x, b.x) &&
            std::min(a.y, b.y) <= q.y && q.y <= std::max(a.y, b.y))
            return true;
        if ((a.y > q.y) != (b.y > q.y)) {
            const Rational xi = a.x + (q.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if (q.x < xi) inside = !inside;
        }
    }
    return inside;
}

// t* for the ray s + t d (see walk.hpp for the semantics); nullopt if s is not in P.
inline std::optional<Rational> brute_force_foot(const SimplePolygon& P, const Point& s, const Point& d) {
    if (!contains_closed(P, s)) return std::nullopt;
    const int n = P.size();
    std::vector<Rational> ts{Rational(0)};
    const Rational dd = d.x * d.x + d.y * d.y;
    for (int i = 0; i < n; ++i) {
        const Point& a = P.vertex(i);
        const Point& b = P.vertex(P.next(i));
        const Rational ex = b.x - a.x, ey = b.y - a.y;
        const Rational den = d.x * ey - d.y * ex;
        if (den != 0) {
            const Rational t = ((a.x - s.x) * ey - (a.y - s.y) * ex) / den;
            const Rational u = ((a.x - s.x) * d.y - (a.y - s.y) * d.x) / den;
            if (t >= 0 && u >= 0 && u <= 1) ts.push_back(t);
        } else {
            for (const Point* p : {&a, &b}) {
                if (sgn(Rational(d.x * (p->y - s.y) - d.y * (p->x - s.x))) == 0) {
                    const Rational t = (d.x * (p->x - s.x) + d.y * (p->y - s.y)) / dd;
                    if (t >= 0) ts.push_back(t);
                }
            }
        }
    }
    std::sort(ts.begin(), ts.end());
    ts.erase(std::unique(ts.begin(), ts.end()), ts.end());
    for (size_t k = 0; k + 1 < ts.size(); ++k) {
        const Rational mid = (ts[k] + ts[k + 1]) / 2;
        if (!contains_closed(P, Point(s.x + mid * d.x, s.y + mid * d.y))) return ts[k];
    }
    return ts.back();
}

}  // namespace prs
