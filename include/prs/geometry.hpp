// Exact planar geometry on rational coordinates.
//
// Every geometric decision in the library is the sign of a polynomial in the
// input coordinates, evaluated exactly. Coordinates are GMP rationals; binary64
// input converts to them without rounding.
#pragma once

#include <gmpxx.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace prs {

using Rational = mpq_class;

// Exact coordinates, canonical (GMP's requirement for mpq_class operands). The constructor
// canonicalizes; code assigning x or y directly must assign canonical values.
struct Point {
    Rational x, y;
    Point() = default;
    Point(Rational x_, Rational y_) : x(std::move(x_)), y(std::move(y_)) { x.canonicalize(); y.canonicalize(); }
};

inline bool operator==(const Point& a, const Point& b) { return a.x == b.x && a.y == b.y; }
inline bool operator!=(const Point& a, const Point& b) { return !(a == b); }

inline Rational exact(double v) {
    if (!std::isfinite(v)) throw std::invalid_argument("prs: coordinate is not finite");
    return Rational(v);  // exact: every binary64 value is a dyadic rational
}

inline int sign(const Rational& v) { return sgn(v); }

// Twice the signed area of triangle (a, b, c): positive when counterclockwise.
inline Rational cross3(const Point& a, const Point& b, const Point& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

inline int orient(const Point& a, const Point& b, const Point& c) { return sgn(cross3(a, b, c)); }

// Lexicographic order (y descending, then x ascending): the sweep order used by
// the monotone partition. It is a symbolic rotation that removes ties in y.
inline bool sweep_before(const Point& a, const Point& b) {
    if (a.y != b.y) return a.y > b.y;
    return a.x < b.x;
}

// Lexicographic order (x ascending, then y ascending): the "left of" order of the
// trapezoidal map, a symbolic shear that removes ties in x.
inline bool xy_less(const Point& a, const Point& b) {
    if (a.x != b.x) return a.x < b.x;
    return a.y < b.y;
}

// Intersection of the lines through (p1, p2) and (q1, q2); the lines must not be parallel.
inline Point line_intersection(const Point& p1, const Point& p2, const Point& q1, const Point& q2) {
    const Rational dx1 = p2.x - p1.x, dy1 = p2.y - p1.y;
    const Rational dx2 = q2.x - q1.x, dy2 = q2.y - q1.y;
    const Rational den = dx1 * dy2 - dy1 * dx2;
    if (den == 0) throw std::logic_error("prs: intersection of parallel lines");
    const Rational t = ((q1.x - p1.x) * dy2 - (q1.y - p1.y) * dx2) / den;
    return Point(p1.x + t * dx1, p1.y + t * dy1);
}

// True when c lies strictly between a and b on segment ab (all three collinear assumed).
inline bool strictly_between(const Point& a, const Point& b, const Point& c) {
    const Rational d1 = (c.x - a.x) * (b.x - a.x) + (c.y - a.y) * (b.y - a.y);
    const Rational d2 = (c.x - b.x) * (a.x - b.x) + (c.y - b.y) * (a.y - b.y);
    return sgn(d1) > 0 && sgn(d2) > 0;
}

// True when segments ab and cd share a point (closed segments).
inline bool segments_intersect(const Point& a, const Point& b, const Point& c, const Point& d) {
    const int o1 = orient(a, b, c), o2 = orient(a, b, d), o3 = orient(c, d, a), o4 = orient(c, d, b);
    if (o1 * o2 < 0 && o3 * o4 < 0) return true;
    auto on = [](const Point& p, const Point& q, const Point& r) {  // r on closed segment pq, collinear
        return std::min(p.x, q.x) <= r.x && r.x <= std::max(p.x, q.x) && std::min(p.y, q.y) <= r.y &&
               r.y <= std::max(p.y, q.y);
    };
    if (o1 == 0 && on(a, b, c)) return true;
    if (o2 == 0 && on(a, b, d)) return true;
    if (o3 == 0 && on(c, d, a)) return true;
    if (o4 == 0 && on(c, d, b)) return true;
    return false;
}

class InputError : public std::invalid_argument {
   public:
    explicit InputError(const std::string& what) : std::invalid_argument("prs: " + what) {}
};

// Raised when the construction meets a configuration it does not handle (for example
// three collinear vertices). Never raised silently: the library fails loudly.
class DegenerateInput : public std::runtime_error {
   public:
    explicit DegenerateInput(const std::string& what) : std::runtime_error("prs: degenerate input: " + what) {}
};

}  // namespace prs
