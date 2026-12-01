// Visibility polygon of a simple polygon from one of its vertices, in O(n) time:
// Algorithm 1 of B. Joe and R. B. Simpson, "Corrections to Lee's visibility polygon
// algorithm", BIT 27:458-473, 1987 (full version: "Algorithms and correctness proofs
// for visibility polygon computations", University of Waterloo report CS-87-03),
// extended to handle equal polar angles around the viewpoint (collinear vertices,
// dropping assumption V0) in the same O(n) pass.
//
// The viewpoint z is a polygon vertex (their Section 5, "boundary viewpoint"): the
// vertices are relabelled v_0 = successor of z, ..., v_n = predecessor of z, polar
// angles are measured counterclockwise from z->v_0, and theta(v_n), the interior angle
// at z, plays the role of 2*pi. The procedures VISPOL, LEFT, RIGHT, SCANA, SCANB, SCANC
// and SCAND follow the report's pseudocode case by case (labels in comments), with exact
// tie rules when vertices or edges fall on a sight line from z. Angular displacements are
// kept stack-aligned as (number of turns, direction).
//
// Visibility is the paper's: v is visible from z if the open segment (z v) lies in the
// open interior of P. The result is the visibility polygon z, s_0, ..., s_t, whose
// points are polygon vertices or points on polygon edges.
//
// Without V0, several vertices can lie on one ray from z. Visibility stays strict: a vertex
// behind a nearer boundary point on its ray is not visible. The chain is the boundary of the
// closure of the visible region: a ray from z that grazes a vertex continues along the ray to
// the next boundary point, and the vertices met on that stretch are chain points marked
// `hidden` (on the region's boundary, but not visible), identified in a final O(n) pass over
// maximal same-ray runs of the chain. Under V0 no chain point is hidden.
//
// `detail::visibility_general` (O(n^2), angular sweep with one first-hit query per gap) is
// retained as an independent exact oracle selectable via `VisibilityMode::General`.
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

// How visibility_from_vertex chooses an algorithm.
enum class VisibilityMode {
    Auto,                   // O(n): direct chain on strictly convex polygons, tie-safe Joe and Simpson otherwise
    AssumeGeneralPosition,  // O(n): tie-safe Joe and Simpson directly (skips the strictly-convex shortcut)
    General,                // O(n^2): independent angular-sweep oracle (any simple polygon)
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
        // Stack S = s_0 ... s_t, with stack-aligned angular displacements.
        enum Proc { LEFT, RIGHT, SCANA, SCANB, SCANC, SCAND, FINISH };
        Proc proc;
        int i;
        Item w;
        S_.clear();
        const Alpha a0{0, ref_};
        const Alpha a1 = next_alpha(a0, v(0).p, v(1).p);
        // (V1), (V2): z, v_0, v_1 are consecutive so turn(z, v_0, v_1) != 0.
        if (turn(Z_, v(0).p, v(1).p) > 0) {
            push(v(0), a0);
            push(v(1), a1);
            proc = LEFT;
            i = 1;
            w = S_.back();
        } else {
            push(v(0), a0);
            proc = SCANA;
            i = 1;
            w = item(v(1), a1);
        }
        const long limit = 16L * (n_ + 2) + 32;
        long steps = 0;
        while (proc != FINISH) {
            // (V3): whenever the state is LEFT (also right after V1/V2), if the top stack
            // edge stepped past the ray z v_n, clamp or pop onto theta_n_ and scan for v_n.
            if (proc == LEFT && S_.size() >= 2) {
                const Item& a = S_[S_.size() - 2];
                const Item& b = S_.back();
                if (less(theta_n_, b.alpha)) {
                    w = b;
                    if (less(a.alpha, theta_n_)) {
                        const Point x = line_intersection(a.p, b.p, Z_, v(n_).p);
                        S_.back() = on_segment_item(a, b, x, theta_n_);
                    } else {
                        // a already lies on theta_n_: keep a as s_t and scan from b.
                        S_.pop_back();
                    }
                    proc = SCANB;
                }
            }
            if (proc == FINISH) break;
            if (++steps > limit) fail("does not terminate");
            const int t = static_cast<int>(S_.size()) - 1;
            switch (proc) {
                case LEFT: {  // (L0): s_t = w = v_i
                    if (i == n_) {  // (L1)
                        proc = FINISH;
                        break;
                    }
                    const Alpha ai = S_[t].alpha;
                    const Alpha aip1 = next_alpha(ai, v(i).p, v(i + 1).p);
                    const int tv = turn(Z_, v(i).p, v(i + 1).p);
                    // (V3-eq): s_t = v_i lies on ray theta_n_ (strictly beyond v_n).
                    if (equal(ai, theta_n_)) {
                        if (tv == 0 && backward(Z_, v(i).p, v(i + 1).p)) {
                            push(v(i + 1), aip1);
                            ++i;
                            w = S_.back();
                            proc = LEFT;
                        } else if (tv < 0 && turn(S_[t - 1].p, v(i).p, v(i + 1).p) > 0) {
                            w = item(v(i), ai);
                            ++i;
                            proc = RIGHT;
                        } else {
                            // Enters alpha > theta_n_, moves outward along theta_n_, or turns
                            // behind s_t (L3): must return through (s_t, v_n].
                            w = S_[t];
                            proc = SCANB;
                        }
                        break;
                    }
                    if (tv > 0 || tv == 0) {  // (L2) and radial edge along ray ai
                        push(v(i + 1), aip1);
                        ++i;
                        w = S_.back();
                        proc = LEFT;
                    } else if (turn(S_[t - 1].p, v(i).p, v(i + 1).p) < 0) {  // (L3)
                        ++i;
                        w = item(v(i), aip1);
                        proc = SCANA;
                    } else {  // (L4)
                        w = item(v(i), ai);
                        ++i;
                        proc = RIGHT;
                    }
                    break;
                }
                case RIGHT: {  // (R0)
                    const Point& vi = v(i).p;
                    const Point& vim1 = v(i - 1).p;
                    const Alpha ai = next_alpha(w.alpha, w.p, vi);
                    int j = t;
                    enum HitKind { NONE, RA_STRICT, RA_TIE, RB_CROSS };
                    HitKind hk = NONE;
                    int tie_lo = -1, tie_hi = -1;
                    if (t == 0 && equal(ai, S_[0].alpha)) {
                        tie_lo = tie_hi = 0;
                        hk = RA_TIE;
                    }
                    for (; hk == NONE && j >= 1; --j) {
                        const Item& sj = S_[j];
                        const Item& sjm1 = S_[j - 1];
                        const int cj = cmp_alpha(ai, sj.alpha);
                        const int cjm1 = cmp_alpha(ai, sjm1.alpha);
                        if (cj < 0 && cjm1 > 0) {  // (RA) strict angular bracket
                            hk = RA_STRICT;
                            break;
                        }
                        if (cjm1 == 0) {  // (RA) tie: v_i falls on the ray of S_[j-1] (maximal run [tie_lo..tie_hi])
                            tie_hi = cj == 0 ? j : j - 1;
                            tie_lo = tie_hi;
                            while (tie_lo > 0 && equal(S_[tie_lo - 1].alpha, ai)) --tie_lo;
                            hk = RA_TIE;
                            break;
                        }
                        if (cj == 0 && j == t) {
                            tie_hi = t;
                            tie_lo = t;
                            while (tie_lo > 0 && equal(S_[tie_lo - 1].alpha, ai)) --tie_lo;
                            hk = RA_TIE;
                            break;
                        }
                        // (RB): forward radial stack edge crossed strictly by (w.p, v_i).
                        if (equal(sjm1.alpha, sj.alpha) && forward(Z_, sjm1.p, sj.p) &&
                            less(ai, sj.alpha) && open_segments_cross(w.p, vi, sjm1.p, sj.p)) {
                            hk = RB_CROSS;
                            break;
                        }
                    }
                    if (hk == NONE) fail("RIGHT: no stack edge found");

                    if (hk == RB_CROSS) {  // (R4): u = intersection of (w, v_i) and (s_{j-1}, s_j); delete s_j..s_t
                        const Point u = line_intersection(w.p, vi, S_[j - 1].p, S_[j].p);
                        S_.resize(j);
                        w = edge_item(u, i - 1, S_.back().alpha);
                        proc = SCAND;
                        break;
                    }

                    bool has_fwd_far = false;
                    Item fwd_far;
                    if (hk == RA_STRICT) {
                        // Replace s_j by its intersection with ray z v_i.
                        S_.resize(j + 1);
                        S_[j] = on_segment_item(S_[j - 1], S_[j], line_intersection(S_[j - 1].p, S_[j].p, Z_, vi), ai);
                    } else {  // RA_TIE on maximal same-ray run S_[tie_lo .. tie_hi]
                        const bool is_fwd = tie_lo < tie_hi && forward(Z_, S_[tie_lo].p, S_[tie_hi].p);
                        const bool is_bwd = tie_lo < tie_hi && backward(Z_, S_[tie_lo].p, S_[tie_hi].p);
                        if (is_bwd) {
                            // Keep full inward run S_[tie_lo..tie_hi]; v_i is closer than S_[tie_hi].
                            S_.resize(tie_hi + 1);
                        } else if (is_fwd) {
                            if (dist_cmp(vi, S_[tie_lo].p) < 0) {
                                // v_i hides the forward run beyond S_[tie_lo]; keep S_[tie_lo] as the ray anchor.
                                S_.resize(tie_lo + 1);
                            } else {
                                // v_i lies inside the forward run: keep the prefix strictly closer than v_i,
                                // and save the next farther item as the far endpoint if (R3)/SCANC follows.
                                int keep = tie_lo;
                                while (keep < tie_hi && dist_cmp(S_[keep + 1].p, vi) < 0) ++keep;
                                if (keep < tie_hi) {
                                    has_fwd_far = true;
                                    fwd_far = S_[keep + 1];
                                }
                                S_.resize(keep + 1);
                            }
                        } else {
                            S_.resize(tie_lo + 1);
                        }
                    }

                    if (i == n_) {
                        if (equal(ai, theta_n_)) {
                            push(v(n_), theta_n_);
                            proc = FINISH;
                            break;
                        }
                        fail("RIGHT at the last vertex");
                    }

                    const bool vi_closer = dist_cmp(vi, S_.back().p) < 0;
                    const Point& vip1 = v(i + 1).p;
                    const int tv = turn(Z_, vi, vip1);

                    if (vi_closer) {
                        if (tv < 0) {  // (R1)
                            w = item(v(i), ai);
                            ++i;
                            proc = RIGHT;
                        } else if (tv > 0) {
                            if (turn(vim1, vi, vip1) < 0) {  // (R2)
                                push(v(i), ai);
                                push(v(i + 1), next_alpha(ai, vi, vip1));
                                ++i;
                                w = S_.back();
                                proc = LEFT;
                            } else {  // (R3)
                                w = item(v(i), ai);
                                ++i;
                                proc = SCANC;
                            }
                        } else {  // radial tie along ray ai
                            if (backward(Z_, vi, vip1)) {
                                push(v(i), ai);
                                push(v(i + 1), ai);
                                ++i;
                                w = S_.back();
                                proc = LEFT;
                            } else {
                                w = item(v(i), ai);
                                ++i;
                                proc = SCANC;
                            }
                        }
                    } else {
                        // v_i is strictly farther than S_.back() on ray ai (inside forward window S_.back() -> fwd_far).
                        if (tv < 0) {  // crosses outward window at v_i into alpha < ai: (R4)
                            w = item(v(i), ai);
                            ++i;
                            proc = SCAND;
                        } else if (tv > 0) {
                            if (turn(vim1, vi, vip1) < 0) {  // (R2)
                                push(v(i), ai);
                                push(v(i + 1), next_alpha(ai, vi, vip1));
                                ++i;
                                w = S_.back();
                                proc = LEFT;
                            } else {  // (R3): return crosses (v_i, fwd_far)
                                if (has_fwd_far) S_.push_back(fwd_far);
                                w = item(v(i), ai);
                                ++i;
                                proc = SCANC;
                            }
                        } else {  // radial tie along ray ai
                            if (backward(Z_, vi, vip1)) {
                                if (has_fwd_far) S_.push_back(fwd_far);
                                w = item(v(i), ai);
                                ++i;
                                proc = RIGHT;
                            } else {
                                if (has_fwd_far) S_.push_back(fwd_far);
                                w = item(v(i), ai);
                                ++i;
                                proc = SCANC;
                            }
                        }
                    }
                    break;
                }
                case SCANA: {  // (A0): pocket in (ray_lo, ray_hi), ray_hi = s_t.alpha
                    const Alpha ray_hi = S_.back().alpha;
                    const Alpha ray_lo{ray_hi.turns - 1, ray_hi.dir};
                    int k = i;
                    Alpha ak = w.alpha;
                    bool done = false;
                    while (!done) {
                        if (k >= n_) fail("SCANA: no edge meets the ray");
                        ++scanned_;
                        const Alpha ak1 = next_alpha(ak, v(k).p, v(k + 1).p);
                        const int chi = cmp_alpha(ak1, ray_hi);
                        const int clo = cmp_alpha(ak1, ray_lo);
                        if (chi > 0) {  // (A3): strict crossing of ray_hi into > ray_hi
                            const Point u = line_intersection(v(k).p, v(k + 1).p, Z_, S_.back().p);
                            pop_ray_beyond(ray_hi, u);
                            push(edge_item(u, k, ray_hi));
                            push(v(k + 1), ak1);
                            i = k + 1;
                            w = S_.back();
                            proc = LEFT;
                            done = true;
                        } else if (clo < 0) {  // (A1)/(A2): strict crossing of ray_lo into < ray_lo
                            const Point u = line_intersection(v(k).p, v(k + 1).p, Z_, S_.back().p);
                            w = edge_item(u, k, ray_hi);  // re-anchor onto ray_hi for stack alignment
                            i = k + 1;
                            proc = dist_cmp(u, S_.back().p) < 0 ? RIGHT : SCAND;
                            done = true;
                        } else if (chi == 0) {  // vertex v(k+1) lands on ray_hi
                            const int m = k + 1;
                            if (m == n_) {
                                pop_ray_beyond(ray_hi, v(n_).p);
                                push(v(n_), ray_hi);
                                proc = FINISH;
                                done = true;
                                break;
                            }
                            const Alpha am1 = next_alpha(ak1, v(m).p, v(m + 1).p);
                            const int cnext = cmp_alpha(am1, ray_hi);
                            if (cnext > 0) {
                                pop_ray_beyond(ray_hi, v(m).p);
                                push(v(m), ray_hi);
                                push(v(m + 1), am1);
                                i = m + 1;
                                w = S_.back();
                                proc = LEFT;
                                done = true;
                            } else if (cnext == 0) {
                                if (forward(Z_, v(m).p, v(m + 1).p)) {
                                    pop_ray_beyond(ray_hi, v(m).p);
                                    push(v(m), ray_hi);
                                    push(v(m + 1), ray_hi);
                                    i = m + 1;
                                    w = S_.back();
                                    proc = LEFT;
                                    done = true;
                                } else {
                                    // Backward radial edge along ray_hi: step to m2 = m+1.
                                    ++scanned_;
                                    const int m2 = m + 1;
                                    if (m2 == n_) {
                                        pop_ray_beyond(ray_hi, v(n_).p);
                                        push(v(n_), ray_hi);
                                        proc = FINISH;
                                        done = true;
                                        break;
                                    }
                                    const Alpha am2_next = next_alpha(ray_hi, v(m2).p, v(m2 + 1).p);
                                    const int cnext2 = cmp_alpha(am2_next, ray_hi);
                                    if (cnext2 > 0) {
                                        pop_ray_beyond(ray_hi, v(m2).p);
                                        push(v(m2), ray_hi);
                                        push(v(m2 + 1), am2_next);
                                        i = m2 + 1;
                                        w = S_.back();
                                        proc = LEFT;
                                        done = true;
                                    } else {
                                        pop_ray_beyond(ray_hi, v(m2).p);
                                        w = item(v(m2), ray_hi);
                                        i = m2 + 1;
                                        proc = SCAND;
                                        done = true;
                                    }
                                }
                            } else {  // cnext < 0: bounce back into pocket < ray_hi
                                if (turn(v(m - 1).p, v(m).p, v(m + 1).p) < 0) {
                                    // Reflex grazing vertex on ray_hi: visible/hidden chain point.
                                    pop_ray_beyond(ray_hi, v(m).p);
                                    push(v(m), ray_hi);
                                    k = m;
                                    ak = ak1;
                                } else {
                                    // Convex bounce blocking ray_hi from pocket side -> SCAND.
                                    pop_ray_beyond(ray_hi, v(m).p);
                                    w = item(v(m), ray_hi);
                                    i = m + 1;
                                    proc = SCAND;
                                    done = true;
                                }
                            }
                        } else if (clo == 0) {  // vertex v(k+1) lands on ray_lo
                            const int m = k + 1;
                            if (m == n_) fail("SCANA: reached v_n on ray_lo");
                            const Alpha am1 = next_alpha(ak1, v(m).p, v(m + 1).p);
                            const int cnext = cmp_alpha(am1, ray_lo);
                            if (cnext < 0) {
                                w = item(v(m), ray_hi);
                                i = m + 1;
                                proc = dist_cmp(v(m).p, S_.back().p) < 0 ? RIGHT : SCAND;
                                done = true;
                            } else if (cnext == 0) {
                                if (backward(Z_, v(m).p, v(m + 1).p)) {
                                    ++scanned_;
                                    const int m2 = m + 1;
                                    if (m2 == n_) fail("SCANA: reached v_n on ray_lo");
                                    const Alpha am2_next = next_alpha(ray_lo, v(m2).p, v(m2 + 1).p);
                                    const int cnext2 = cmp_alpha(am2_next, ray_lo);
                                    if (cnext2 < 0) {
                                        w = item(v(m2), ray_hi);
                                        i = m2 + 1;
                                        proc = dist_cmp(v(m2).p, S_.back().p) < 0 ? RIGHT : SCAND;
                                        done = true;
                                    } else {
                                        k = m2;
                                        ak = ray_lo;
                                    }
                                } else {
                                    k = m;
                                    ak = ak1;
                                }
                            } else {
                                k = m;
                                ak = ak1;
                            }
                        } else {
                            ++k;
                            ak = ak1;
                        }
                    }
                    break;
                }
                case SCANB: {  // (B0): s_t on ray theta_n_, target (s_t, v_n]
                    int k = i;
                    Alpha ak = w.alpha;
                    bool done = false;
                    while (!done) {
                        if (k >= n_) fail("SCANB: no edge meets (s_t, v_n]");
                        ++scanned_;
                        const Point st = S_.back().p;
                        const Point& vn = v(n_).p;
                        const Alpha ak1 = next_alpha(ak, v(k).p, v(k + 1).p);
                        const int c0 = cmp_alpha(ak, theta_n_);
                        const int c1 = cmp_alpha(ak1, theta_n_);
                        if (c0 != 0 && c1 != 0 && (c0 > 0) != (c1 > 0)) {
                            const Point u = line_intersection(v(k).p, v(k + 1).p, Z_, vn);
                            if (strictly_between(st, vn, u) && c1 < 0) {  // (B2)
                                w = edge_item(u, k, theta_n_);
                                i = k + 1;
                                proc = RIGHT;
                                done = true;
                            } else {
                                ++k;
                                ak = ak1;
                            }
                        } else if (c1 == 0) {
                            const int m = k + 1;
                            if (m == n_) {  // (B1)
                                push(v(n_), theta_n_);
                                proc = FINISH;
                                done = true;
                            } else if (strictly_between(st, vn, v(m).p)) {
                                const Alpha am1 = next_alpha(ak1, v(m).p, v(m + 1).p);
                                const int cnext = cmp_alpha(am1, theta_n_);
                                if (cnext < 0) {
                                    w = item(v(m), theta_n_);
                                    i = m + 1;
                                    proc = RIGHT;
                                    done = true;
                                } else if (cnext == 0) {
                                    if (backward(Z_, v(m).p, v(m + 1).p)) push(v(m), theta_n_);
                                    k = m;
                                    ak = ak1;
                                } else {  // cnext > 0: bounce back into > theta_n_
                                    if (turn(v(m - 1).p, v(m).p, v(m + 1).p) < 0) push(v(m), theta_n_);
                                    k = m;
                                    ak = ak1;
                                }
                            } else {
                                ++k;
                                ak = ak1;
                            }
                        } else {
                            ++k;
                            ak = ak1;
                        }
                    }
                    break;
                }
                case SCANC: {  // (C0): target (w, s_t) on ray aseg, crossing into < aseg
                    const Alpha aseg = S_.back().alpha;
                    const Point st = S_.back().p;
                    const Point wp = w.p;
                    int k = i;
                    Alpha ak = next_alpha(w.alpha, w.p, v(k).p);
                    bool done = false;
                    auto exit_scanc = [&](Item hit, int next_i) {
                        w = std::move(hit);
                        i = next_i;
                        // If s_t is the far endpoint of a forward radial window (s_{t-1}, s_t)
                        // and the crossing u falls beyond s_{t-1}, crossing into < aseg is (R4) -> SCAND.
                        if (S_.size() >= 2 && equal(S_[S_.size() - 2].alpha, aseg) &&
                            forward(Z_, S_[S_.size() - 2].p, st) && dist_cmp(S_[S_.size() - 2].p, w.p) < 0) {
                            S_.pop_back();
                            proc = SCAND;
                        } else {
                            proc = RIGHT;  // (C1)
                        }
                        done = true;
                    };
                    while (!done) {
                        if (k >= n_) fail("SCANC: no edge meets (s_t, w)");
                        ++scanned_;
                        const Alpha ak1 = next_alpha(ak, v(k).p, v(k + 1).p);
                        const int c0 = cmp_alpha(ak, aseg);
                        const int c1 = cmp_alpha(ak1, aseg);
                        if (c0 > 0 && c1 < 0) {
                            const Point u = line_intersection(v(k).p, v(k + 1).p, Z_, st);
                            if (strictly_between(st, wp, u)) {
                                exit_scanc(edge_item(u, k, aseg), k + 1);
                            } else {
                                ++k;
                                ak = ak1;
                            }
                        } else if (c0 == 0 && c1 < 0 && strictly_between(st, wp, v(k).p)) {
                            exit_scanc(item(v(k), aseg), k + 1);
                        } else if (c1 == 0) {
                            const int m = k + 1;
                            if (strictly_between(st, wp, v(m).p) && m < n_) {
                                const Alpha am1 = next_alpha(ak1, v(m).p, v(m + 1).p);
                                if (cmp_alpha(am1, aseg) < 0) {
                                    exit_scanc(item(v(m), aseg), m + 1);
                                } else {
                                    ++k;
                                    ak = ak1;
                                }
                            } else if (m == n_ && equal(aseg, theta_n_)) {
                                pop_ray_beyond(theta_n_, v(n_).p);
                                push(v(n_), theta_n_);
                                proc = FINISH;
                                done = true;
                            } else {
                                ++k;
                                ak = ak1;
                            }
                        } else {
                            ++k;
                            ak = ak1;
                        }
                    }
                    break;
                }
                case SCAND: {  // (D0): target (s_t, w) outward on ray aseg, crossing into > aseg
                    const Alpha aseg = S_.back().alpha;
                    int k = i;
                    Alpha ak = next_alpha(w.alpha, w.p, v(k).p);
                    bool done = false;
                    while (!done) {
                        if (k >= n_) fail("SCAND: no edge meets (s_t, w)");
                        ++scanned_;
                        const Point st = S_.back().p;
                        const Point wp = w.p;
                        const Alpha ak1 = next_alpha(ak, v(k).p, v(k + 1).p);
                        const int c0 = cmp_alpha(ak, aseg);
                        const int c1 = cmp_alpha(ak1, aseg);
                        if (c0 < 0 && c1 > 0) {  // (D1)
                            const Point u = line_intersection(v(k).p, v(k + 1).p, Z_, st);
                            if (strictly_between(st, wp, u)) {
                                push(edge_item(u, k, aseg));
                                push(v(k + 1), ak1);
                                i = k + 1;
                                w = S_.back();
                                proc = LEFT;
                                done = true;
                            } else {
                                ++k;
                                ak = ak1;
                            }
                        } else if (c1 == 0) {
                            const int m = k + 1;
                            if (m == n_ && equal(aseg, theta_n_)) {
                                push(v(n_), theta_n_);
                                proc = FINISH;
                                done = true;
                            } else if (m < n_ && strictly_between(st, wp, v(m).p)) {
                                const Alpha am1 = next_alpha(ak1, v(m).p, v(m + 1).p);
                                const int cnext = cmp_alpha(am1, aseg);
                                if (cnext > 0) {
                                    push(v(m), aseg);
                                    push(v(m + 1), am1);
                                    i = m + 1;
                                    w = S_.back();
                                    proc = LEFT;
                                    done = true;
                                } else if (cnext == 0) {
                                    if (forward(Z_, v(m).p, v(m + 1).p)) {
                                        push(v(m), aseg);
                                        push(v(m + 1), aseg);
                                        i = m + 1;
                                        w = S_.back();
                                        proc = LEFT;
                                        done = true;
                                    } else {
                                        // Inward radial edge along (s_t, w): step to m2 = m+1.
                                        ++scanned_;
                                        const int m2 = m + 1;
                                        if (m2 >= n_) {
                                            if (equal(aseg, theta_n_)) {
                                                push(v(n_), theta_n_);
                                                proc = FINISH;
                                                done = true;
                                            } else {
                                                fail("SCAND: reached v_n off theta_n");
                                            }
                                        } else {
                                            const Alpha am2_next = next_alpha(aseg, v(m2).p, v(m2 + 1).p);
                                            if (cmp_alpha(am2_next, aseg) > 0) {
                                                push(v(m2), aseg);
                                                push(v(m2 + 1), am2_next);
                                                i = m2 + 1;
                                                w = S_.back();
                                                proc = LEFT;
                                                done = true;
                                            } else {
                                                // Convex bounce back into < aseg: shorten window to v(m2).
                                                w = item(v(m2), aseg);
                                                k = m2;
                                                ak = aseg;
                                            }
                                        }
                                    }
                                } else {  // cnext < 0: bounce back into < aseg
                                    if (turn(v(m - 1).p, v(m).p, v(m + 1).p) < 0) {
                                        push(v(m), aseg);  // reflex grazing vertex
                                    } else {
                                        w = item(v(m), aseg);  // convex bounce shortens window
                                    }
                                    k = m;
                                    ak = ak1;
                                }
                            } else {
                                ++k;
                                ak = ak1;
                            }
                        } else {
                            ++k;
                            ak = ak1;
                        }
                    }
                    break;
                }
                case FINISH: break;
            }
        }

        VisibilityPolygon out;
        out.viewpoint = z_;
        out.edges_scanned = scanned_;
        for (const auto& s : S_) {
            if (!out.chain.empty() && out.chain.back().p == s.p) continue;
            out.chain.push_back(VisibilityPoint{s.p, s.vertex, s.edge, false});
        }
        // Mark hidden vertices in O(n) from maximal runs along each ray from Z_.
        // A chain point isolated on its ray is always visible; along a multi-point ray
        // run (monotone in distance), only the nearest endpoint is visible and every other
        // polygon vertex on the run (excluding z's two neighbours) is strictly behind it.
        const int first = P_.next(z_), last = P_.prev(z_);
        auto same_ray = [&](const Point& a, const Point& b) {
            return orient(Z_, a, b) == 0 &&
                   sgn(Rational((a.x - Z_.x) * (b.x - Z_.x) + (a.y - Z_.y) * (b.y - Z_.y))) > 0;
        };
        for (size_t lo = 0; lo < out.chain.size();) {
            size_t hi = lo;
            while (hi + 1 < out.chain.size() && same_ray(out.chain[lo].p, out.chain[hi + 1].p)) ++hi;
            if (lo < hi) {
                const bool outward = dist_cmp(out.chain[lo].p, out.chain[hi].p) < 0;
                const size_t from = outward ? lo + 1 : lo;
                const size_t to = outward ? hi : hi - 1;
                for (size_t k = from; k <= to; ++k) {
                    const int vtx = out.chain[k].vertex;
                    if (vtx >= 0 && vtx != first && vtx != last) out.chain[k].hidden = true;
                }
            }
            lo = hi + 1;
        }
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
    Item item(const VRef& r, const Alpha& a) const {
        Item it;
        it.p = r.p;
        it.vertex = r.stored;
        it.alpha = a;
        return it;
    }
    // Point u on edge v_k v_{k+1} (relabelled index k).
    Item edge_item(const Point& u, int k, const Alpha& a) const {
        if (u == v(k).p) return item(v(k), a);
        if (u == v(k + 1).p) return item(v(k + 1), a);
        Item it;
        it.p = u;
        it.edge = v(k).stored;
        it.alpha = a;
        return it;
    }
    // Point x on the segment between stack items a and b; it lies on the boundary edge
    // they share, if any.
    Item on_segment_item(const Item& a, const Item& b, const Point& x, const Alpha& al) const {
        if (x == a.p) {
            Item r = a;
            r.alpha = al;
            return r;
        }
        if (x == b.p) {
            Item r = b;
            r.alpha = al;
            return r;
        }
        Item it;
        it.p = x;
        it.alpha = al;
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
    int theta_cmp(const Point& a, const Point& b) const {
        const int ha = angle_half(a), hb = angle_half(b);
        if (ha != hb) return ha < hb ? -1 : 1;
        const int c = sgn(Rational(a.x * b.y - a.y * b.x));
        return c > 0 ? -1 : (c < 0 ? 1 : 0);
    }
    int cmp_alpha(const Alpha& a, const Alpha& b) const {
        if (a.turns != b.turns) return a.turns < b.turns ? -1 : 1;
        return theta_cmp(a.dir, b.dir);
    }
    bool less(const Alpha& a, const Alpha& b) const { return cmp_alpha(a, b) < 0; }
    bool equal(const Alpha& a, const Alpha& b) const { return cmp_alpha(a, b) == 0; }
    // Angular displacement of q following p along the boundary (formula (1.1)).
    Alpha next_alpha(const Alpha& a, const Point& p, const Point& q) const {
        Alpha r;
        r.dir = direction(Z_, q);
        r.turns = a.turns;
        const int o = orient(Z_, p, q);
        if (o > 0 && theta_cmp(r.dir, a.dir) < 0) ++r.turns;
        if (o < 0 && theta_cmp(a.dir, r.dir) < 0) --r.turns;
        return r;
    }
    void push(Item it) {
        if (!S_.empty() && S_.back().p == it.p) return;
        S_.push_back(std::move(it));
    }
    void push(const VRef& r, const Alpha& a) { push(item(r, a)); }
    // When re-entering ray `ray` at u from a pocket, pop any trailing forward-run items on
    // `ray` strictly beyond u so distance along `ray` stays monotone.
    void pop_ray_beyond(const Alpha& ray, const Point& u) {
        while (S_.size() >= 2 && equal(S_.back().alpha, ray) && equal(S_[S_.size() - 2].alpha, ray) &&
               dist_cmp(S_.back().p, u) > 0)
            S_.pop_back();
    }

    // Sign of |a - Z|^2 - |b - Z|^2 for points a, b on the same ray from Z_.
    int dist_cmp(const Point& a, const Point& b) const {
        return sgn(Rational((a.x - b.x) * (a.x - Z_.x) + (a.y - b.y) * (a.y - Z_.y)));
    }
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

// Visibility polygon from stored polygon vertex z in O(n) time for any simple polygon
// (issue #2): a direct O(n) boundary emit on strictly convex polygons (issue #14), and
// tie-safe Joe and Simpson otherwise, without checking V0. `VisibilityMode::General` runs
// the independent O(n^2) sweep oracle for testing and comparison.
inline VisibilityPolygon visibility_from_vertex(const SimplePolygon& P, int z, VisibilityMode mode = VisibilityMode::Auto) {
    if (z < 0 || z >= P.size()) throw std::out_of_range("prs: vertex index");
    // A strictly convex polygon (issue #14): every other vertex is visible, so the chain is the
    // boundary from z's successor to its predecessor, all vertices, none hidden. O(n), with no
    // stack work; the same chain as Joe and Simpson's (V0 holds there). edges_scanned stays 0.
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
    if (mode == VisibilityMode::General) return detail::visibility_general(P, z);
    detail::JoeSimpson js(P, z);
    return js.run();
}

}  // namespace prs
