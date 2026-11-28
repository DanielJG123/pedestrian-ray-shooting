// FieldRayShooter: ray shooting from a known edge or vertex with coordinates in an exact
// ordered field.
// - FT = Rational: every result equals RayShooter::shoot / shoot_from_vertex exactly
//   (kind, index, t), for sources inside edges, at their ends and at vertices, and for
//   random, axis and along-edge directions.
// - FT = Q(sqrt 2), a quadratic field defined here: irrational directions and sources on
//   edges, against an independent O(n) brute force over the polygon edges.
#include "check.hpp"
#include "prs/field_ray_shooter.hpp"

#include <random>

using namespace prs;
using prs_test::check;

// a + b sqrt(2), exact.
struct Q2 {
    Rational a, b;
    Q2() = default;
    Q2(const Rational& x) : a(x), b(0) {}
    Q2(const Rational& x, const Rational& y) : a(x), b(y) {}
    friend Q2 operator+(const Q2& x, const Q2& y) { return {x.a + y.a, x.b + y.b}; }
    friend Q2 operator-(const Q2& x, const Q2& y) { return {x.a - y.a, x.b - y.b}; }
    friend Q2 operator-(const Q2& x) { return {-x.a, -x.b}; }
    friend Q2 operator*(const Q2& x, const Q2& y) { return {x.a * y.a + 2 * x.b * y.b, x.a * y.b + x.b * y.a}; }
    friend Q2 operator/(const Q2& x, const Q2& y) {
        const Rational n = y.a * y.a - 2 * y.b * y.b;  // nonzero for y != 0
        const Q2 r = x * Q2(y.a, -y.b);
        return {r.a / n, r.b / n};
    }
    friend int sgn(const Q2& x) {
        const int sa = sgn(x.a), sb = sgn(x.b);
        if (sb == 0) return sa;
        if (sa == 0) return sb;
        if (sa == sb) return sa;
        // a and b sqrt 2 of opposite signs: compare a^2 with 2 b^2.
        const int c = sgn(Rational(x.a * x.a - 2 * x.b * x.b));
        return c > 0 ? sa : sb;  // c != 0: sqrt 2 is irrational
    }
    double approx() const { return a.get_d() + b.get_d() * 1.4142135623730951; }
};
static Q2 cross(const Q2& ax, const Q2& ay, const Q2& bx, const Q2& by) { return ax * by - ay * bx; }

// Brute force for a generic ray (no polygon vertex on it beyond the source): the least t > 0
// at which s + t d meets an edge not containing s, or 0 if d leaves P at once. Returns false
// if the ray is not generic.
static bool brute(const SimplePolygon& P, int src_edge, int src_vertex, const Q2& sx, const Q2& sy, const Q2& dx,
                  const Q2& dy, Q2& t_out) {
    const int n = P.size();
    auto X = [&](int i) { return Q2(P.vertex(i).x); };
    auto Y = [&](int i) { return Q2(P.vertex(i).y); };
    // Leaves at once? (stored numbering: counterclockwise, interior on the left)
    if (src_vertex >= 0) {
        const int v = src_vertex, nx = P.next(v), pv = (v + n - 1) % n;
        // Interior cone at v: from the direction to next(v), counterclockwise to the direction to prev(v).
        const Q2 ex = X(nx) - X(v), ey = Y(nx) - Y(v), fx = X(pv) - X(v), fy = Y(pv) - Y(v);
        auto half = [&](const Q2& x, const Q2& y) {  // 0: angle from e in [0, pi), 1: [pi, 2 pi)
            const int c = sgn(cross(ex, ey, x, y));
            if (c != 0) return c > 0 ? 0 : 1;
            return sgn(ex * x + ey * y) > 0 ? 0 : 1;
        };
        auto le = [&](const Q2& ax, const Q2& ay, const Q2& bx, const Q2& by) {  // angle(a) <= angle(b)
            const int ha = half(ax, ay), hb = half(bx, by);
            if (ha != hb) return ha < hb;
            return sgn(cross(ax, ay, bx, by)) >= 0;
        };
        if (!le(dx, dy, fx, fy)) {
            t_out = Q2(0);
            return true;
        }
    } else {
        const int e = src_edge;
        const int c = sgn(cross(X(P.next(e)) - X(e), Y(P.next(e)) - Y(e), dx, dy));
        if (c == 0) return false;
        if (c < 0) {
            t_out = Q2(0);
            return true;
        }
    }
    bool have = false;
    Q2 best;
    for (int i = 0; i < n; ++i) {
        const int j = P.next(i);
        if (i == src_edge || (src_vertex >= 0 && (i == src_vertex || j == src_vertex))) continue;
        // Polygon vertex i on the ray beyond s: not generic.
        const Q2 vx = X(i) - sx, vy = Y(i) - sy;
        if (sgn(cross(dx, dy, vx, vy)) == 0 && sgn(dx * vx + dy * vy) > 0) return false;
        const Q2 ex = X(j) - X(i), ey = Y(j) - Y(i);
        const Q2 den = cross(dx, dy, ex, ey);
        if (sgn(den) == 0) continue;
        const Q2 t = cross(vx, vy, ex, ey) / den, u = cross(vx, vy, dx, dy) / den;
        if (sgn(t) <= 0 || sgn(u) < 0 || sgn(u - Q2(1)) > 0) continue;
        if (!have || sgn(t - best) < 0) best = t, have = true;
    }
    if (!have) return false;
    t_out = best;
    return true;
}

int main() {
    std::mt19937_64 g(7);
    std::uniform_real_distribution<double> H(0.05, 0.95), U(-1, 1);
    long rational_queries = 0, field_queries = 0, field_skipped = 0, faces = 0;
    for (const auto& [name, ring] : prs_test::corpus(30, 8)) {  // corpus applies the scale (review, issue #3)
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
        const FieldRayShooter<Rational> fr(*rs);
        const FieldRayShooter<Q2> fq(*rs);
        auto stored = [&](int input_vertex) { return P.reversed() ? n - 1 - input_vertex : input_vertex; };
        for (int e = 0; e < n; ++e) {  // input edge e joins input vertices e and e + 1
            const Point& a = P.vertex(stored(e));
            const Point& b = P.vertex(stored((e + 1) % n));
            const Point ed(b.x - a.x, b.y - a.y);
            // --- FT = Rational, against RayShooter.
            const Rational u = exact(H(g));
            const std::vector<Point> sources{Point(a.x + u * ed.x, a.y + u * ed.y), a, b};
            std::vector<Point> dirs{Point(exact(U(g)), exact(U(g))), Point(1, 0), Point(0, 1), Point(-1, 0), Point(0, -1), ed,
                                    Point(-ed.x, -ed.y)};
            if (dirs[0] == Point(0, 0)) dirs[0] = Point(1, 1);
            for (const auto& s : sources)
                for (const auto& d : dirs) {
                    const Hit h = rs->shoot(s, d);
                    const FieldHit<Rational> f = fr.shoot_from_edge(e, s.x, s.y, d.x, d.y);
                    ++rational_queries;
                    check(f.kind == h.kind && f.index == h.index && f.t_num / f.t_den == h.t,
                          name + ": edge " + std::to_string(e) + ": FieldRayShooter<Rational> differs from shoot");
                }
            for (const auto& d : dirs) {
                const Hit h = rs->shoot_from_vertex(e, d);
                const FieldHit<Rational> f = fr.shoot_from_vertex(e, d.x, d.y);
                ++rational_queries;
                check(f.kind == h.kind && f.index == h.index && f.t_num / f.t_den == h.t,
                      name + ": vertex " + std::to_string(e) + ": FieldRayShooter<Rational> differs from shoot_from_vertex");
            }
            // A source off the edge is rejected.
            bool threw = false;
            try {
                fr.shoot_from_edge(e, a.x + ed.y, a.y - ed.x, Rational(1), Rational(0));
            } catch (const std::invalid_argument&) {
                threw = true;
            }
            check(threw, name + ": edge " + std::to_string(e) + ": a source off the edge was accepted");
            // --- FT = Q(sqrt 2), against the brute force.
            for (int k = 0; k < 4; ++k) {
                const Q2 dx(exact(U(g)), exact(U(g))), dy(exact(U(g)), exact(U(g)));
                if (sgn(dx) == 0 && sgn(dy) == 0) continue;
                // A source with an irrational parameter in (0, 1), or the edge's start.
                Q2 w(exact(H(g)), exact(U(g)) / 8);
                if (sgn(w) <= 0 || sgn(w - Q2(1)) >= 0) w = Q2(Rational(1, 2));
                const bool at_vertex = k == 3;
                const Q2 sx = at_vertex ? Q2(a.x) : Q2(a.x) + w * Q2(ed.x), sy = at_vertex ? Q2(a.y) : Q2(a.y) + w * Q2(ed.y);
                const int se = P.reversed() ? (2 * n - 2 - e) % n : e;
                Q2 t;
                if (!brute(P, at_vertex ? -1 : se, at_vertex ? stored(e) : -1, sx, sy, dx, dy, t)) {
                    ++field_skipped;
                    continue;
                }
                const FieldHit<Q2> f = at_vertex ? fq.shoot_from_vertex(e, dx, dy) : fq.shoot_from_edge(e, sx, sy, dx, dy);
                ++field_queries;
                faces += f.faces_visited;
                check(sgn(f.t_num - t * f.t_den) == 0, name + ": edge " + std::to_string(e) + (at_vertex ? " (vertex)" : "") +
                                                          ": Q(sqrt 2) foot differs: " + std::to_string((f.t_num / f.t_den).approx()) +
                                                          " vs " + std::to_string(t.approx()));
                check(f.reaches(t) && (sgn(t) == 0 || !f.reaches(t * Q2(Rational(1001, 1000)))),
                      name + ": reaches() inconsistent with the foot");
            }
        }
    }
    std::cout << "rational queries " << rational_queries << "; Q(sqrt 2) queries " << field_queries << " (non-generic skipped "
              << field_skipped << "), faces visited per query " << (field_queries ? double(faces) / field_queries : 0.0) << "\n";
    return prs_test::report("test_field_ray_shooter");
}
