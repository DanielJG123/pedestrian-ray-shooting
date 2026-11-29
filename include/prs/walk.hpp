// Ray shooting by walking through the Steiner triangulation (Hershberger and Suri,
// Section 1: "locate the triangle containing the origin, then walk along the ray").
//
// Semantics. P is closed. For a source s in P and a direction d != 0, the foot of the
// ray is s + t* d with t* = sup{ t >= 0 : s + [0, t] d is contained in P }. A ray that
// runs along a polygon edge or grazes a reflex vertex stays inside; t* = 0 when the ray
// leaves P immediately.
//
// Every decision is the sign of a polynomial in s, d and mesh coordinates: the side of
// a mesh vertex p relative to the ray's line, sign(d x (p - s)), and its position
// along the ray, d . (p - s). The walk never forms intersection points; only the final
// answer is a quotient. FT is any exact ordered ring type constructible from Rational
// (Rational itself, or an exact algebraic number type).
#pragma once

#include "mesh.hpp"

#include <stdexcept>

namespace prs {

template <class FT>
struct RayHit {
    enum Kind { Edge, Vertex };
    Kind kind = Edge;
    // Stored (counterclockwise) polygon indices: the edge whose relative interior the
    // ray leaves through, or the polygon vertex at which it leaves.
    int feature = -1;
    // t* = t_num / t_den with t_den > 0.
    FT t_num, t_den;
    // Faces entered and mesh edges travelled along, for complexity measurement.
    long faces_visited = 0;
    // Set only by MeshWalker::locate_from_edge: a proper face whose closure contains the
    // target, or the mesh vertex equal to it; `aligned` when the walk met a mesh edge
    // collinear with it and gave up (the caller retries from another start).
    int located_face = -1, located_vertex = -1;
    bool aligned = false;
    // Exact side tests of face vertices against the ray (issue #13: a face entered through an
    // edge reuses its two endpoints' signs, so it needs one). Last, so that positional
    // initialization of the fields above is unchanged (review of #27).
    long side_tests = 0;
};

template <class FT>
class MeshWalker {
   public:
    explicit MeshWalker(const Mesh& M) : M_(M) {
        const int V = static_cast<int>(M.point.size());
        px_.resize(V);
        py_.resize(V);
        for (int v = 0; v < V; ++v) {
            px_[v] = FT(M.point[v].x);
            py_[v] = FT(M.point[v].y);
        }
    }

    // Ray from mesh vertex v.
    RayHit<FT> from_vertex(int v, const FT& sx, const FT& sy, const FT& dx, const FT& dy) const {
        State st{sx, sy, dx, dy};
        return run(st, Start{StartKind::AtVertex, v});
    }

    // Ray from a point in the relative interior of the segment of half-edge h.
    RayHit<FT> from_edge(int h, const FT& sx, const FT& sy, const FT& dx, const FT& dy) const {
        State st{sx, sy, dx, dy};
        return run(st, Start{StartKind::OnEdge, h});
    }

    // Ray from a point in the closed proper face f (as located by point location).
    RayHit<FT> from_face(int f, const FT& sx, const FT& sy, const FT& dx, const FT& dy) const {
        State st{sx, sy, dx, dy};
        if (M_.flat[f]) throw std::logic_error("prs: point location returned a flat face");
        int zero[3], nz = 0;
        for (int k = 0; k < 3; ++k) {
            const int a = M_.face[f][k], b = M_.face[f][(k + 1) % 3];
            const int o = orient_ft(a, b, sx, sy);
            if (o < 0) throw std::invalid_argument("prs: source is not in the located face");
            if (o == 0) zero[nz++] = k;
        }
        if (nz == 0) return run(st, Start{StartKind::InFace, f});
        if (nz >= 2) {  // at the vertex shared by the two edges
            const int k = (zero[0] + 1) % 3 == zero[1] ? zero[1] : zero[0];
            return run(st, Start{StartKind::AtVertex, M_.face[f][k]});
        }
        return run(st, Start{StartKind::OnEdge, 3 * f + zero[0]});
    }

    // Point location by walking: from `start` on polygon edge `edge` (stored index) toward
    // `target`, along a segment that must lie in P. FT must be Rational.
    RayHit<FT> locate_from_edge(int edge, const Point& start, const Point& target) const {
        State st{FT(start.x), FT(start.y), FT(target.x - start.x), FT(target.y - start.y)};
        const int a = edge, b = M_.to(M_.fan[edge][0]);
        if (start == M_.point[a]) return run(st, Start{StartKind::AtVertex, a}, &target);
        if (start == M_.point[b]) return run(st, Start{StartKind::AtVertex, b}, &target);
        return run(st, Start{StartKind::OnEdge, M_.fan[edge][0]}, &target);
    }

    // Reference mode for the tests: evaluate all three vertices of every face, as before
    // issue #13. Set before any query; queries never change it.
    void set_reuse_sides(bool reuse) { reuse_sides_ = reuse; }

   private:
    enum class StartKind { AtVertex, InFace, OnEdge };
    struct Start {
        StartKind kind;
        int id;
    };
    struct State {
        FT sx, sy, dx, dy;
    };

    int orient_ft(int a, int b, const FT& x, const FT& y) const {
        const FT v = (px_[b] - px_[a]) * (y - py_[a]) - (py_[b] - py_[a]) * (x - px_[a]);
        return sgn(v);
    }
    // Side of mesh vertex p relative to the ray's line: >0 left, <0 right.
    int side(const State& st, int p) const {
        const FT v = st.dx * (py_[p] - st.sy) - st.dy * (px_[p] - st.sx);
        return sgn(v);
    }
    FT along(const State& st, int p) const { return st.dx * (px_[p] - st.sx) + st.dy * (py_[p] - st.sy); }

    // Counterclockwise angle comparison of directions around a vertex, relative to ref.
    static int half(const FT& rx, const FT& ry, const FT& x, const FT& y) {
        const int c = sgn(FT(rx * y - ry * x));
        if (c > 0) return 0;
        if (c < 0) return 1;
        return sgn(FT(rx * x + ry * y)) > 0 ? 0 : 1;
    }
    // -1, 0, +1 for angle(a) <, ==, > angle(b), both measured counterclockwise from ref in [0, 2pi).
    static int angle_cmp(const FT& rx, const FT& ry, const FT& ax, const FT& ay, const FT& bx, const FT& by) {
        const int ha = half(rx, ry, ax, ay), hb = half(rx, ry, bx, by);
        if (ha != hb) return ha < hb ? -1 : 1;
        return -sgn(FT(ax * by - ay * bx));
    }

    RayHit<FT> escape_edge(const State& st, int h, long visits) const {
        RayHit<FT> r;
        r.kind = RayHit<FT>::Edge;
        const int a = M_.from(h), b = M_.to(h);
        r.feature = a;  // boundary half-edges run from polygon vertex i to i+1
        const FT ex = px_[b] - px_[a], ey = py_[b] - py_[a];
        r.t_num = (px_[a] - st.sx) * ey - (py_[a] - st.sy) * ex;
        r.t_den = st.dx * ey - st.dy * ex;
        if (sgn(r.t_den) < 0) {
            r.t_num = -r.t_num;
            r.t_den = -r.t_den;
        }
        r.faces_visited = visits;
        return r;
    }
    RayHit<FT> escape_vertex(const State& st, int v, long visits) const {
        RayHit<FT> r;
        r.kind = RayHit<FT>::Vertex;
        r.feature = v;
        r.t_num = along(st, v);
        r.t_den = st.dx * st.dx + st.dy * st.dy;
        r.faces_visited = visits;
        return r;
    }

    bool face_contains(int f, const Point& q) const {
        for (int k = 0; k < 3; ++k)
            if (orient(M_.point[M_.face[f][k]], M_.point[M_.face[f][(k + 1) % 3]], q) < 0) return false;
        return true;
    }

    RayHit<FT> run(const State& st, Start start, const Point* target = nullptr) const {
        long tests = 0;
        RayHit<FT> r = walk(st, start, target, tests);
        r.side_tests = tests;
        return r;
    }

    RayHit<FT> walk(const State& st, Start start, const Point* target, long& tests) const {
        auto found = [&](int f, int v) {
            RayHit<FT> r;
            r.located_face = f;
            r.located_vertex = v;
            return r;
        };
        // Walk state: either at a mesh vertex, or inside a face having entered through an
        // edge (or from the interior, entry = -1).
        enum class At { Vertex, Face };
        At at = At::Vertex;
        int vertex = -1, face = -1, entry_edge = -1, entry_vertex = -1;
        long visits = 0;
        // The side signs of the endpoints of the edge just crossed (issue #13): the same ray and
        // the same vertices, so the same exact signs. Unset (-1) after a vertex or a start.
        int known_v[2] = {-1, -1}, known_s[2] = {0, 0};
        switch (start.kind) {
            case StartKind::AtVertex: at = At::Vertex; vertex = start.id; break;
            case StartKind::InFace: at = At::Face; face = start.id; break;
            case StartKind::OnEdge: {
                const int h = start.id;
                const int a = M_.from(h), b = M_.to(h);
                const FT ex = px_[b] - px_[a], ey = py_[b] - py_[a];
                const int c = sgn(FT(ex * st.dy - ey * st.dx));
                if (c > 0) {  // into the face on the left of h
                    at = At::Face;
                    face = h / 3;
                    entry_edge = h;
                } else if (c < 0) {
                    if (M_.twin[h] == Mesh::none) return escape_edge(st, h, 0);
                    at = At::Face;
                    face = M_.twin[h] / 3;
                    entry_edge = M_.twin[h];
                } else {  // along the edge: continue from the endpoint ahead
                    if (target) {
                        RayHit<FT> r;
                        r.aligned = true;
                        return r;
                    }
                    at = At::Vertex;
                    vertex = sgn(FT(ex * st.dx + ey * st.dy)) > 0 ? b : a;
                    ++visits;  // the edge travelled along counts, as from a vertex (review, issue #3)
                }
                break;
            }
        }
        const long limit = 16L * static_cast<long>(M_.face.size()) + 64;
        while (visits <= limit) {
            if (at == At::Vertex) {
                const int v = vertex;
                if (target && M_.point[v] == *target) return found(-1, v);
                const auto& fan = M_.fan[v];
                const int m = static_cast<int>(fan.size());
                const bool boundary = M_.fan_closing[v] != Mesh::none;
                // Directions D_0..D_{m-1} of the fan's half-edges, plus D_m (closing) at the boundary.
                auto dir = [&](int i, FT& x, FT& y) {
                    const int w = (i < m) ? M_.to(fan[i]) : M_.from(M_.fan_closing[v]);
                    x = px_[w] - px_[v];
                    y = py_[w] - py_[v];
                };
                FT rx, ry;
                dir(0, rx, ry);
                const int last = boundary ? m : m - 1;
                // Largest i in [0, last] with angle(D_i) <= angle(d).
                int lo = 0, hi = last;
                while (lo < hi) {
                    const int mid = lo + (hi - lo + 1) / 2;
                    FT x, y;
                    dir(mid, x, y);
                    if (angle_cmp(rx, ry, x, y, st.dx, st.dy) <= 0) lo = mid;
                    else hi = mid - 1;
                }
                FT x, y;
                dir(lo, x, y);
                if (angle_cmp(rx, ry, x, y, st.dx, st.dy) == 0) {  // along a mesh edge
                    if (target) {
                        RayHit<FT> r;
                        r.aligned = true;
                        return r;
                    }
                    ++visits;
                    vertex = (lo < m) ? M_.to(fan[lo]) : M_.from(M_.fan_closing[v]);
                    continue;
                }
                if (boundary && lo == m) return escape_vertex(st, v, visits);  // outside the interior angle
                at = At::Face;
                face = fan[lo] / 3;
                entry_edge = -1;
                entry_vertex = v;
                continue;
            }
            // In face `face`.
            ++visits;
            if (target && !M_.flat[face] && face_contains(face, *target)) return found(face, -1);
            const auto& F = M_.face[face];
            int sd[3];
            for (int k = 0; k < 3; ++k) {
                if (reuse_sides_ && F[k] == known_v[0]) sd[k] = known_s[0];
                else if (reuse_sides_ && F[k] == known_v[1]) sd[k] = known_s[1];
                else sd[k] = side(st, F[k]), ++tests;
            }
            known_v[0] = known_v[1] = -1;
            int exit_edge = -1, exit_vertex = -1;
            if (!M_.flat[face]) {
                for (int k = 0; k < 3; ++k) {
                    const int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
                    if (sd[k] < 0 && sd[k1] > 0) exit_edge = 3 * face + k;
                    if (sd[k] == 0 && sd[k2] < 0 && sd[k1] > 0) exit_vertex = F[k];
                }
            } else {
                const int kin = entry_edge >= 0 ? entry_edge % 3 : -1;
                for (int k = 0; k < 3; ++k) {
                    const int k1 = (k + 1) % 3;
                    if (k != kin && sd[k] * sd[k1] < 0) exit_edge = 3 * face + k;
                    const bool on_entry = kin >= 0 && (k == kin || k == (kin + 1) % 3);
                    if (sd[k] == 0 && !on_entry && F[k] != entry_vertex) exit_vertex = F[k];
                }
            }
            entry_vertex = -1;
            if (exit_vertex >= 0) {
                at = At::Vertex;
                vertex = exit_vertex;
                continue;
            }
            if (exit_edge < 0) throw std::logic_error("prs: walk found no exit from a face");
            const int tw = M_.twin[exit_edge];
            if (tw == Mesh::none) return escape_edge(st, exit_edge, visits);
            const int ke = exit_edge % 3;  // the twin face shares the edge's endpoints
            known_v[0] = F[ke], known_s[0] = sd[ke];
            known_v[1] = F[(ke + 1) % 3], known_s[1] = sd[(ke + 1) % 3];
            face = tw / 3;
            entry_edge = tw;
        }
        throw std::logic_error("prs: walk did not terminate");
    }

    const Mesh& M_;
    std::vector<FT> px_, py_;
    bool reuse_sides_ = true;
};

}  // namespace prs
