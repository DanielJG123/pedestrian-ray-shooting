// Visibility polygon of a simple polygon from one of its vertices, in O(n) time:
// Algorithm 1 of B. Joe and R. B. Simpson, "Corrections to Lee's visibility polygon
// algorithm", BIT 27:458-473, 1987 (full version: "Algorithms and correctness proofs
// for visibility polygon computations", University of Waterloo report CS-87-03).
//
// The viewpoint z is a polygon vertex (their Section 5, "boundary viewpoint"): the
// vertices are relabelled v_0 = successor of z, ..., v_n = predecessor of z, polar
// angles are measured counterclockwise from z->v_0, and theta(v_n), the interior angle
// at z, plays the role of 2*pi. The procedures VISPOL, LEFT, RIGHT, SCANA, SCANB, SCANC
// and SCAND follow the report's pseudocode case by case (labels in comments). Angular
// displacements are kept exactly as (number of turns, direction).
//
// Visibility is the paper's: v is visible from z if the open segment (z v) lies in the
// open interior of P. The result is the visibility polygon z, s_0, ..., s_t, whose
// points are polygon vertices or points on polygon edges.
//
// The report's algorithm assumes V0: no two vertices other than z have the same polar angle
// around z (on one ray from z; two vertices on opposite sides of z, collinear with it, do not
// violate it). `visibility_general_position`
// checks it in O(n log n). Where V0 fails, a separate exact algorithm is used instead
// (`detail::visibility_general`, O(n^2)): a sweep over the directions from z to the vertices,
// with one first-hit query per angular gap. `VisibilityMode` chooses: by default the check
// decides per viewpoint.
//
// Without V0, several vertices can lie on one ray from z. Visibility stays strict: a vertex
// behind a nearer boundary point on its ray is not visible. The chain is the boundary of the
// closure of the visible region: a ray from z that grazes a vertex continues along the ray to
// the next boundary point, and the vertices met on that stretch are chain points marked
// `hidden` (on the region's boundary, but not visible). Under V0 no chain point is hidden.
#pragma once

#include "polygon.hpp"
#include "triangulation.hpp"  // detail::AngleFrom

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace prs {

struct VisibilityPoint {
    Point p;
    int vertex = -1;  // stored polygon vertex, or -1
    int edge = -1;    // stored polygon edge (i -> i+1) containing p when it is not a vertex
    // A vertex on the chain that is not visible from z: the open segment from z to it meets
    // the boundary first (a nearer vertex on the same ray). Only where V0 fails. z's two
    // neighbours are chain end points with hidden = false, although the open segments to
    // them are edges, not in the open interior.
    bool hidden = false;
};

// How visibility_from_vertex treats assumption V0.
enum class VisibilityMode {
    Auto,                   // check V0 at z: Joe and Simpson if it holds, the general algorithm if not
    AssumeGeneralPosition,  // Joe and Simpson without the check; unchecked: the caller guarantees V0
    General,                // the general algorithm always (any simple polygon, O(n^2))
};

struct VisibilityPolygon {
    int viewpoint = -1;
    // s_0, ..., s_t counterclockwise; s_0 and s_t are the viewpoint's neighbours. The
    // polygon is z, s_0, ..., s_t.
    std::vector<VisibilityPoint> chain;
    long edges_scanned = 0;
};

// True when no two vertices other than z have the same polar angle around z (assumption V0:
// the same direction from z, not only collinear with it).
inline bool visibility_general_position(const SimplePolygon& P, int z) {
    const Point& Z = P.vertex(z);
    std::vector<int> others;
    for (int i = 0; i < P.size(); ++i)
        if (i != z) others.push_back(i);
    detail::AngleFrom cmp{detail::direction(Z, P.vertex(P.next(z)))};
    std::sort(others.begin(), others.end(), [&](int a, int b) {
        return cmp.less(detail::direction(Z, P.vertex(a)), detail::direction(Z, P.vertex(b)));
    });
    for (size_t k = 0; k < others.size(); ++k) {
        const Point& a = P.vertex(others[k]);
        const Point& b = P.vertex(others[(k + 1) % others.size()]);
        if (others.size() > 1 && orient(Z, a, b) == 0 &&
            sgn(Rational((a.x - Z.x) * (b.x - Z.x) + (a.y - Z.y) * (b.y - Z.y))) > 0)
            return false;
    }
    return true;
}

namespace detail {

class JoeSimpson {
   public:
    JoeSimpson(const SimplePolygon& P, int z) : P_(P), z_(z), Z_(P.vertex(z)) {
        n_ = P.size() - 2;  // v_0 .. v_n
        ref_ = direction(Z_, v(0).p);
        theta_n_ = Alpha{0, direction(Z_, v(n_).p)};
    }

    VisibilityPolygon run() {
        // Stack S = s_0 ... s_t, with angular displacements.
        enum Proc { LEFT, RIGHT, SCANA, SCANB, SCANC, SCAND, FINISH };
        Proc proc;
        int i;
        Item w;
        S_.clear();
        // (V1), (V2)
        if (turn(Z_, v(0).p, v(1).p) > 0) {
            push(v(0));
            push(v(1));
            proc = LEFT;
            i = 1;
            w = S_.back();
        } else {
            push(v(0));
            proc = SCANA;
            i = 1;
            w = item(v(1));
        }
        const long limit = 8L * (n_ + 2) + 16;
        long steps = 0;
        while (proc != FINISH) {
            // (V3): whenever the state is LEFT (also right after V1/V2), if (s_{t-1} s_t) crosses the
            // ray z v_n, shorten s_t onto it and scan for v_n. Checking only after a step missed an
            // initial edge v_0 v_1 that already crosses that ray (interior angle at z smaller than
            // the angle of v_1).
            if (proc == LEFT && S_.size() >= 2) {
                const Item& a = S_[S_.size() - 2];
                const Item& b = S_.back();
                if (less(a.alpha, theta_n_) && less(theta_n_, b.alpha)) {
                    const Point x = line_intersection(a.p, b.p, Z_, v(n_).p);
                    Item r = on_segment_item(a, b, x);
                    r.alpha = theta_n_;
                    S_.back() = r;
                    proc = SCANB;
                }
            }
            if (proc == FINISH) break;
            if (++steps > limit) fail("does not terminate");
            const int t = static_cast<int>(S_.size()) - 1;
            switch (proc) {
                case LEFT: {  // (L0): z v_{i-1} v_i left turn, s_t = w = v_i, s_{t-1} in [v_{i-1} v_i)
                    if (i == n_) {  // (L1)
                        proc = FINISH;
                    } else if (turn(Z_, v(i).p, v(i + 1).p) > 0) {  // (L2)
                        push(v(i + 1));
                        ++i;
                        w = S_.back();
                        proc = LEFT;
                    } else if (turn(S_[t - 1].p, v(i).p, v(i + 1).p) < 0) {  // (L3)
                        ++i;
                        w = item(v(i));
                        proc = SCANA;
                    } else {  // (L4)
                        w = item(v(i));
                        ++i;
                        proc = RIGHT;
                    }
                    break;
                }
                case RIGHT: {  // (R0)
                    const Point& vi = v(i).p;
                    const Point& vim1 = v(i - 1).p;
                    int j = t;
                    bool ra = false;
                    for (; j >= 1; --j) {
                        const Point& sj = S_[j].p;
                        const Point& sjm1 = S_[j - 1].p;
                        if (turn(Z_, sj, vi) < 0 && turn(Z_, sjm1, vi) > 0) {  // (RA)
                            ra = true;
                            break;
                        }
                        if (forward(Z_, sjm1, sj) && open_segments_cross(vim1, vi, sjm1, sj)) break;  // (RB)
                    }
                    if (j < 1) fail("RIGHT: no stack edge found");
                    S_.resize(j + 1);  // delete s_t .. s_{j+1}
                    if (ra) {
                        // Replace s_j (shorten s_{j-1} s_j) by its intersection with the ray z v_i.
                        S_[j] = on_segment_item(S_[j - 1], S_[j], line_intersection(S_[j - 1].p, S_[j].p, Z_, vi));
                        if (i == n_) fail("RIGHT at the last vertex");
                        const Point& vip1 = v(i + 1).p;
                        if (turn(Z_, vi, vip1) < 0) {  // (R1)
                            w = item(v(i));
                            ++i;
                            proc = RIGHT;
                        } else if (turn(vim1, vi, vip1) < 0) {  // (R2)
                            push(v(i));
                            push(v(i + 1));
                            ++i;
                            w = S_.back();
                            proc = LEFT;
                        } else {  // (R3)
                            w = item(v(i));
                            ++i;
                            proc = SCANC;
                        }
                    } else {  // (R4): u = intersection of v_{i-1} v_i and (s_{j-1} s_j); delete s_j
                        const Point u = line_intersection(vim1, vi, S_[j - 1].p, S_[j].p);
                        S_.pop_back();
                        w = edge_item(u, i - 1);
                        proc = SCAND;
                    }
                    break;
                }
                case SCANA: {  // (A0): z v_{i-1} v_i right turn, s_t = v_{i-1}, w = v_i
                    const Point st = S_[t].p;
                    int k = i;
                    Point u;
                    for (;; ++k) {
                        if (k >= n_) fail("SCANA: no edge meets the ray");
                        ++scanned_;
                        if (edge_meets_ray(k, Z_, st, u)) break;
                    }
                    const int tk = turn(Z_, v(k).p, v(k + 1).p);
                    if (tk < 0 && backward(Z_, st, u)) {  // (A1)
                        w = edge_item(u, k);
                        i = k + 1;
                        proc = RIGHT;
                    } else if (tk < 0) {  // (A2)
                        w = edge_item(u, k);
                        i = k + 1;
                        proc = SCAND;
                    } else if (!backward(Z_, st, u)) {  // (A3)
                        push(edge_item(u, k));
                        push(v(k + 1));
                        i = k + 1;
                        w = S_.back();
                        proc = LEFT;
                    } else {
                        fail("SCANA: case (A4)");
                    }
                    break;
                }
                case SCANB: {  // (B0): s_t on the ray z v_n
                    const Point st = S_[t].p;
                    int k = i;
                    Point u;
                    for (;; ++k) {
                        if (k >= n_) fail("SCANB: no edge meets (s_t, v_n]");
                        ++scanned_;
                        if (edge_meets_segment(k, st, v(n_).p, true, u)) break;
                    }
                    if (u == v(n_).p && k + 1 == n_) {  // (B1)
                        push(v(n_));
                        proc = FINISH;
                    } else {  // (B2)
                        w = edge_item(u, k);
                        i = k + 1;
                        proc = RIGHT;
                    }
                    break;
                }
                case SCANC:
                case SCAND: {  // (C0)/(D0): first edge meeting (s_t, w)
                    const Point st = S_[t].p;
                    const Point wp = w.p;
                    int k = i;
                    Point u;
                    for (;; ++k) {
                        if (k >= n_) fail("SCANC/SCAND: no edge meets (s_t, w)");
                        ++scanned_;
                        if (edge_meets_segment(k, st, wp, false, u)) break;
                    }
                    if (proc == SCANC) {  // (C1)
                        w = edge_item(u, k);
                        i = k + 1;
                        proc = RIGHT;
                    } else {  // (D1)
                        push(edge_item(u, k));
                        push(v(k + 1));
                        i = k + 1;
                        w = S_.back();
                        proc = LEFT;
                    }
                    break;
                }
                case FINISH: break;
            }
        }
        VisibilityPolygon out;
        out.viewpoint = z_;
        out.edges_scanned = scanned_;
        for (const auto& s : S_) out.chain.push_back(VisibilityPoint{s.p, s.vertex, s.edge});
        return out;
    }

   private:
    // Angular displacement: polar angle theta (counterclockwise from z->v_0) plus 2*pi*turns.
    struct Alpha {
        int turns = 0;
        Point dir;
    };
    struct Item {
        Point p;
        int vertex = -1, edge = -1;
        Alpha alpha;
    };
    struct VRef {
        const Point& p;
        int stored;
    };

    VRef v(int j) const {
        const int s = (z_ + 1 + j) % P_.size();
        return VRef{P_.vertex(s), s};
    }
    Item item(const VRef& r) const {
        Item it;
        it.p = r.p;
        it.vertex = r.stored;
        return it;
    }
    // Point u on edge v_k v_{k+1} (relabelled index k).
    Item edge_item(const Point& u, int k) const {
        if (u == v(k).p) return item(v(k));
        if (u == v(k + 1).p) return item(v(k + 1));
        Item it;
        it.p = u;
        it.edge = v(k).stored;
        return it;
    }
    // Point x on the segment between stack items a and b; it lies on the boundary edge
    // they share, if any.
    Item on_segment_item(const Item& a, const Item& b, const Point& x) const {
        if (x == a.p) return a;
        if (x == b.p) return b;
        Item it;
        it.p = x;
        const int n = P_.size();
        auto edge_of = [&](const Item& q, int other_vertex) {
            if (q.edge >= 0) return q.edge;
            if (q.vertex >= 0 && other_vertex >= 0) {
                if ((q.vertex + 1) % n == other_vertex) return q.vertex;
                if ((other_vertex + 1) % n == q.vertex) return other_vertex;
            }
            return -1;
        };
        int e = edge_of(a, b.vertex);
        if (e < 0) e = edge_of(b, a.vertex);
        if (e >= 0 && orient(P_.vertex(e), P_.vertex((e + 1) % n), x) == 0) it.edge = e;
        return it;
    }

    int angle_half(const Point& d) const {
        const int c = sgn(Rational(ref_.x * d.y - ref_.y * d.x));
        if (c > 0) return 0;
        if (c < 0) return 1;
        return sgn(Rational(ref_.x * d.x + ref_.y * d.y)) > 0 ? 0 : 1;
    }
    // theta(a) < theta(b) for directions a, b.
    bool theta_less(const Point& a, const Point& b) const {
        const int ha = angle_half(a), hb = angle_half(b);
        if (ha != hb) return ha < hb;
        return sgn(Rational(a.x * b.y - a.y * b.x)) > 0;
    }
    bool less(const Alpha& a, const Alpha& b) const {
        if (a.turns != b.turns) return a.turns < b.turns;
        return theta_less(a.dir, b.dir);
    }
    // Angular displacement of q following p along the stack chain (formula (1.1)).
    Alpha next_alpha(const Alpha& a, const Point& p, const Point& q) const {
        Alpha r;
        r.dir = direction(Z_, q);
        r.turns = a.turns;
        const int o = orient(Z_, p, q);
        if (o > 0 && theta_less(r.dir, a.dir)) ++r.turns;
        if (o < 0 && theta_less(a.dir, r.dir)) --r.turns;
        return r;
    }
    void push(Item it) {
        if (S_.empty()) it.alpha = Alpha{0, direction(Z_, it.p)};
        else it.alpha = next_alpha(S_.back().alpha, S_.back().p, it.p);
        S_.push_back(std::move(it));
    }
    void push(const VRef& r) { push(item(r)); }

    static int turn(const Point& a, const Point& b, const Point& c) { return orient(a, b, c); }
    // z, s, w collinear and w beyond s (forward move) / between z and s (backward move).
    static bool forward(const Point& z, const Point& s, const Point& w) {
        return orient(z, s, w) == 0 && sgn(Rational((s.x - z.x) * (w.x - s.x) + (s.y - z.y) * (w.y - s.y))) > 0;
    }
    static bool backward(const Point& z, const Point& s, const Point& w) {
        return orient(z, s, w) == 0 && sgn(Rational((s.x - z.x) * (w.x - s.x) + (s.y - z.y) * (w.y - s.y))) < 0;
    }
    static bool open_segments_cross(const Point& a, const Point& b, const Point& c, const Point& d) {
        return orient(a, b, c) * orient(a, b, d) < 0 && orient(c, d, a) * orient(c, d, b) < 0;
    }
    // Edge v_k v_{k+1} meets the ray from z through s at u in (v_k v_{k+1}], u != z.
    bool edge_meets_ray(int k, const Point& z, const Point& s, Point& u) const {
        const Point& a = v(k).p;
        const Point& b = v(k + 1).p;
        const int oa = orient(z, s, a), ob = orient(z, s, b);
        if (oa == 0 && ob == 0) fail("edge collinear with the viewpoint");
        if (ob != 0 && (oa == 0 || oa == ob)) return false;  // b strictly on one side, a on it or same side
        const Point x = ob == 0 ? b : line_intersection(a, b, z, s);
        const Rational along = (x.x - z.x) * (s.x - z.x) + (x.y - z.y) * (s.y - z.y);
        if (sgn(along) <= 0) return false;
        u = x;
        return true;
    }
    // Edge v_k v_{k+1} meets the segment (p, q) (open; with `q_closed`, (p, q]) at u in
    // (v_k v_{k+1}].
    bool edge_meets_segment(int k, const Point& p, const Point& q, bool q_closed, Point& u) const {
        const Point& a = v(k).p;
        const Point& b = v(k + 1).p;
        const int oa = orient(p, q, a), ob = orient(p, q, b);
        if (oa == 0 && ob == 0) fail("edge collinear with a sight line");
        if (ob != 0 && (oa == 0 || oa == ob)) return false;
        const Point x = ob == 0 ? b : line_intersection(a, b, p, q);
        if (x == p) return false;
        if (x == q) {
            if (!q_closed) return false;
            u = x;
            return true;
        }
        if (!strictly_between(p, q, x)) return false;
        u = x;
        return true;
    }
    [[noreturn]] void fail(const std::string& why) const {
        throw DegenerateInput("visibility from vertex " + std::to_string(z_) + ": " + why);
    }

    const SimplePolygon& P_;
    int z_;
    const Point& Z_;
    int n_;
    Point ref_;
    Alpha theta_n_;
    std::vector<Item> S_;
    long scanned_ = 0;
};

// Visibility polygon from vertex z of any simple polygon, without V0 (O(n^2)). The
// directions from z to the other vertices in the closed interior angle at z are sorted
// counterclockwise from z->v_0, with equal directions merged. Between two consecutive
// directions no vertex is seen, so one edge is the first hit there: it is found with a ray
// along a direction strictly between them. At each direction, the first-hit edges of the gap
// before and of the gap after meet the ray at the points `before` and `after` (at the ends:
// v_0 and v_n themselves). If they coincide the boundary passes there (a chain point if it is
// a vertex); if not, the boundary of the visible region runs along the ray from one to the
// other, through any vertices on that stretch.
inline VisibilityPolygon visibility_general(const SimplePolygon& P, int z) {
    const int n = P.size();
    const Point& Z = P.vertex(z);
    const int first = P.next(z), last = P.prev(z);
    const AngleFrom cmp{direction(Z, P.vertex(first))};
    const Point d_last = direction(Z, P.vertex(last));
    // Explicit Rational results: an auto return would be a gmpxx expression over temporaries.
    auto cross = [](const Point& u, const Point& v) -> Rational { return u.x * v.y - u.y * v.x; };
    auto dot = [](const Point& u, const Point& v) -> Rational { return u.x * v.x + u.y * v.y; };
    auto same_direction = [&](const Point& u, const Point& v) { return sgn(cross(u, v)) == 0 && sgn(dot(u, v)) > 0; };
    VisibilityPolygon out;
    out.viewpoint = z;
    std::vector<Point> dirs;
    for (int w = 0; w < n; ++w)
        if (w != z) {
            const Point d = direction(Z, P.vertex(w));
            if (!cmp.less(d_last, d)) dirs.push_back(d);  // in the closed interior angle at z
        }
    std::sort(dirs.begin(), dirs.end(), [&](const Point& a, const Point& b) { return cmp.less(a, b); });
    std::vector<Point> D;
    for (const Point& d : dirs)
        if (D.empty() || !same_direction(D.back(), d)) D.push_back(d);
    // The nearest point of edge e on the ray from Z along d: its parameter t > 0 (the point is
    // Z + t d), or none. Edges at z are not considered.
    auto hit = [&](int e, const Point& d) -> std::optional<Rational> {
        if (e == z || P.next(e) == z) return std::nullopt;
        const Point& A = P.vertex(e);
        const Point E = direction(A, P.vertex(P.next(e)));
        const Point AZ = direction(Z, A);
        const Rational den = cross(d, E);
        if (sgn(den) == 0) {  // parallel: a contact only along the ray, at the nearer endpoint
            if (sgn(cross(AZ, d)) != 0) return std::nullopt;
            std::optional<Rational> best;
            for (const Point& q : {A, P.vertex(P.next(e))}) {
                const Rational t = dot(direction(Z, q), d) / dot(d, d);
                if (sgn(t) > 0 && (!best || t < *best)) best = t;
            }
            return best;
        }
        const Rational t = cross(AZ, E) / den, u = cross(AZ, d) / den;
        if (sgn(t) <= 0 || sgn(u) < 0 || u > 1) return std::nullopt;
        return t;
    };
    auto first_edge = [&](const Point& d) {
        int best = -1;
        Rational bt;
        for (int e = 0; e < n; ++e) {
            ++out.edges_scanned;
            if (const auto t = hit(e, d); t && (best < 0 || *t < bt)) best = e, bt = *t;
        }
        if (best < 0) throw DegenerateInput("visibility from vertex " + std::to_string(z) + ": no edge meets a ray");
        return best;
    };
    // The point of edge e's line on the ray along d (e meets the ray there, at the gap's end).
    auto on_ray = [&](int e, const Point& d) {
        const Point& A = P.vertex(e);
        const Point E = direction(A, P.vertex(P.next(e)));
        const Rational t = cross(direction(Z, A), E) / cross(d, E);
        return Point(Z.x + t * d.x, Z.y + t * d.y);
    };
    auto labelled = [&](const Point& q, int e) {
        VisibilityPoint s;
        s.p = q;
        if (q == P.vertex(e)) s.vertex = e;
        else if (q == P.vertex(P.next(e))) s.vertex = P.next(e);
        else s.edge = e;
        return s;
    };
    auto vertex_point = [&](int w) {
        VisibilityPoint s;
        s.p = P.vertex(w);
        s.vertex = w;
        return s;
    };
    std::vector<int> gap;  // the first edge hit between D[i] and D[i + 1]
    for (size_t i = 0; i + 1 < D.size(); ++i) {
        const Point &u = D[i], &v = D[i + 1];
        const Point mid = sgn(cross(u, v)) > 0 ? Point(u.x + v.x, u.y + v.y) : Point(-u.y, u.x);  // strictly between
        gap.push_back(first_edge(mid));
    }
    auto& chain = out.chain;
    auto emit = [&](const VisibilityPoint& s) {
        if (chain.empty() || !(chain.back().p == s.p)) chain.push_back(s);
    };
    for (size_t i = 0; i < D.size(); ++i) {
        const Point& d = D[i];
        const VisibilityPoint before = i == 0 ? vertex_point(first) : labelled(on_ray(gap[i - 1], d), gap[i - 1]);
        const VisibilityPoint after = i + 1 == D.size() ? vertex_point(last) : labelled(on_ray(gap[i], d), gap[i]);
        if (before.p == after.p) {  // the boundary passes here: a chain point only at a vertex
            if (before.vertex >= 0) emit(before);
            continue;
        }
        emit(before);
        // Along the ray from `before` to `after`: the vertices strictly between, in that order.
        const Rational t0 = dot(direction(Z, before.p), d), t1 = dot(direction(Z, after.p), d);
        std::vector<std::pair<Rational, int>> between;
        for (int w = 0; w < n; ++w) {
            if (w == z || !same_direction(direction(Z, P.vertex(w)), d)) continue;
            const Rational t = dot(direction(Z, P.vertex(w)), d);
            if ((t0 < t && t < t1) || (t1 < t && t < t0)) between.emplace_back(t, w);
        }
        std::sort(between.begin(), between.end());
        if (t1 < t0) std::reverse(between.begin(), between.end());
        for (const auto& [t, w] : between) emit(vertex_point(w));
        emit(after);
    }
    // Hidden vertices: a nearer contact with the boundary on the vertex's own ray.
    for (auto& s : chain) {
        if (s.vertex < 0 || s.vertex == first || s.vertex == last) continue;
        const Point d = direction(Z, s.p);  // the vertex is at t = 1 on this ray
        for (int e = 0; e < n && !s.hidden; ++e)
            if (const auto t = hit(e, d); t && *t < 1) s.hidden = true;
    }
    return out;
}

}  // namespace detail

// Visibility polygon from stored polygon vertex z: O(n) by Joe and Simpson where V0 holds,
// O(n^2) by the general algorithm where it does not (VisibilityMode). In Auto, a strictly
// convex polygon takes a direct O(n) path; Auto's V0 check costs O(n log n) otherwise.
inline VisibilityPolygon visibility_from_vertex(const SimplePolygon& P, int z, VisibilityMode mode = VisibilityMode::Auto) {
    if (z < 0 || z >= P.size()) throw std::out_of_range("prs: vertex index");
    // A strictly convex polygon (issue #14): every other vertex is visible, so the chain is the
    // boundary from z's successor to its predecessor, all vertices, none hidden. O(n), with no
    // sort; the same chain as Joe and Simpson's (V0 holds there). edges_scanned stays 0.
    if (mode == VisibilityMode::Auto && P.strictly_convex()) {
        VisibilityPolygon out;
        out.viewpoint = z;
        for (int w = P.next(z); w != z; w = P.next(w)) {
            VisibilityPoint s;
            s.p = P.vertex(w);
            s.vertex = w;
            out.chain.push_back(s);
        }
        return out;
    }
    if (mode == VisibilityMode::General || (mode == VisibilityMode::Auto && !visibility_general_position(P, z)))
        return detail::visibility_general(P, z);
    detail::JoeSimpson js(P, z);
    return js.run();
}

}  // namespace prs
