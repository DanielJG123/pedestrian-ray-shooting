// Triangulation of a simple polygon without Steiner points, by monotone partition
// (de Berg, Cheong, van Kreveld and Overmars, Computational Geometry, 3rd ed., ch. 3).
// O(n log n) time, exact predicates.
//
// Hershberger and Suri start from a linear-time triangulation (Chazelle 1991). That
// algorithm is not practical to implement, so this O(n log n) one replaces it; the
// query structure built on top is unaffected.
#pragma once

#include "polygon.hpp"
#include "sweep.hpp"

#include <array>
#include <map>
#include <set>
#include <vector>

namespace prs {

struct Triangulation {
    // Counterclockwise vertex triples. Edge k of triangle t joins tri[t][k] and tri[t][(k+1)%3].
    std::vector<std::array<int, 3>> tri;
    // Neighbour across edge k, or -1 on the polygon boundary.
    std::vector<std::array<int, 3>> nbr;
    // One triangle incident to each vertex.
    std::vector<int> vertex_triangle;
};

namespace detail {

// Counterclockwise angular order of directions around a common origin, starting from
// the direction `ref` (inclusive).
struct AngleFrom {
    Point ref;
    // half 0: angle in [0, pi) from ref; half 1: [pi, 2pi).
    int half(const Point& d) const {
        const int c = sgn(ref.x * d.y - ref.y * d.x);
        if (c > 0) return 0;
        if (c < 0) return 1;
        return sgn(ref.x * d.x + ref.y * d.y) > 0 ? 0 : 1;
    }
    bool less(const Point& a, const Point& b) const {
        const int ha = half(a), hb = half(b);
        if (ha != hb) return ha < hb;
        return sgn(a.x * b.y - a.y * b.x) > 0;
    }
};

inline Point direction(const Point& from, const Point& to) { return Point(to.x - from.x, to.y - from.y); }

struct StatusLess {
    using is_transparent = void;
    SweepLess seg;
    bool operator()(const SweepSegment& s, const SweepSegment& t) const { return seg(s, t); }
    bool operator()(const SweepSegment& s, const Point& p) const { return side_of(s, p) > 0; }
    bool operator()(const Point& p, const SweepSegment& s) const { return side_of(s, p) < 0; }
};

inline std::vector<std::pair<int, int>> monotone_diagonals(const SimplePolygon& P) {
    const int n = P.size();
    auto above = [&](int a, int b) { return sweep_before(P.vertex(a), P.vertex(b)); };
    enum Kind { Start, Split, End, Merge, RegularLeft, RegularRight };
    std::vector<Kind> kind(n);
    for (int i = 0; i < n; ++i) {
        const int p = P.prev(i), q = P.next(i);
        const bool convex = !P.is_reflex(i);
        if (above(i, p) && above(i, q)) kind[i] = convex ? Start : Split;
        else if (above(p, i) && above(q, i)) kind[i] = convex ? End : Merge;
        else kind[i] = above(p, i) ? RegularLeft : RegularRight;  // RegularLeft: interior to the right
    }
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), above);

    using Status = std::set<SweepSegment, StatusLess>;
    Status status;
    std::vector<Status::iterator> handle(n, status.end());
    std::vector<int> helper(n, -1);
    std::vector<std::pair<int, int>> diag;
    auto insert_edge = [&](int e) {  // edge e = (e, e+1), upper endpoint e
        handle[e] = status.insert(make_sweep_segment(P.vertex(e), P.vertex(P.next(e)), e)).first;
        helper[e] = e;
    };
    auto erase_edge = [&](int e) {
        status.erase(handle[e]);
        handle[e] = status.end();
    };
    auto left_of = [&](int v) -> int {
        auto it = status.lower_bound(P.vertex(v));
        if (it == status.begin()) throw std::logic_error("prs: monotone partition found no edge left of a vertex");
        return std::prev(it)->id;
    };
    auto fix_merge = [&](int e, int v) {
        if (helper[e] >= 0 && kind[helper[e]] == Merge) diag.emplace_back(v, helper[e]);
    };
    for (int v : order) {
        const int ep = P.prev(v);  // edge (v-1, v)
        switch (kind[v]) {
            case Start: insert_edge(v); break;
            case End: fix_merge(ep, v); erase_edge(ep); break;
            case Split: {
                const int ej = left_of(v);
                diag.emplace_back(v, helper[ej]);
                helper[ej] = v;
                insert_edge(v);
                break;
            }
            case Merge: {
                fix_merge(ep, v);
                erase_edge(ep);
                const int ej = left_of(v);
                fix_merge(ej, v);
                helper[ej] = v;
                break;
            }
            case RegularLeft:
                fix_merge(ep, v);
                erase_edge(ep);
                insert_edge(v);
                break;
            case RegularRight: {
                const int ej = left_of(v);
                fix_merge(ej, v);
                helper[ej] = v;
                break;
            }
        }
    }
    return diag;
}

// Faces of the polygon subdivided by non-crossing diagonals, as counterclockwise cycles.
inline std::vector<std::vector<int>> faces_with_diagonals(const SimplePolygon& P,
                                                          const std::vector<std::pair<int, int>>& diag) {
    const int n = P.size();
    std::vector<std::vector<int>> nb(n);
    for (int i = 0; i < n; ++i) {
        nb[i].push_back(P.next(i));
        nb[i].push_back(P.prev(i));
    }
    for (auto [a, b] : diag) {
        nb[a].push_back(b);
        nb[b].push_back(a);
    }
    for (int v = 0; v < n; ++v) {
        AngleFrom cmp{direction(P.vertex(v), P.vertex(nb[v][0]))};
        std::sort(nb[v].begin(), nb[v].end(), [&](int a, int b) {
            return cmp.less(direction(P.vertex(v), P.vertex(a)), direction(P.vertex(v), P.vertex(b)));
        });
    }
    std::set<std::pair<int, int>> used;
    std::vector<std::vector<int>> faces;
    auto trace = [&](int u, int v) {
        std::vector<int> f;
        int a = u, b = v;
        while (!used.count({a, b})) {
            used.insert({a, b});
            f.push_back(a);
            const auto& lst = nb[b];
            const auto pos = std::find(lst.begin(), lst.end(), a) - lst.begin();
            const int w = lst[(pos + lst.size() - 1) % lst.size()];  // clockwise neighbour of a around b
            a = b;
            b = w;
        }
        faces.push_back(std::move(f));
    };
    for (int i = 0; i < n; ++i)
        if (!used.count({i, P.next(i)})) trace(i, P.next(i));
    for (auto [a, b] : diag) {
        if (!used.count({a, b})) trace(a, b);
        if (!used.count({b, a})) trace(b, a);
    }
    return faces;
}

// Triangulates one y-monotone counterclockwise face.
inline void triangulate_monotone(const SimplePolygon& P, const std::vector<int>& face,
                                 std::vector<std::array<int, 3>>& out) {
    const int m = static_cast<int>(face.size());
    if (m == 3) {
        out.push_back({face[0], face[1], face[2]});
        return;
    }
    auto above = [&](int a, int b) { return sweep_before(P.vertex(a), P.vertex(b)); };
    int top = 0, bot = 0;
    for (int k = 1; k < m; ++k) {
        if (above(face[k], face[top])) top = k;
        if (above(face[bot], face[k])) bot = k;
    }
    // Counterclockwise from the top descends the left chain.
    // Left chain: top to bottom inclusive. Right chain: strictly between, made descending.
    std::vector<std::pair<int, bool>> left, right, u;  // (vertex, on left chain)
    for (int k = top;; k = (k + 1) % m) {
        left.push_back({face[k], true});
        if (k == bot) break;
    }
    for (int k = (bot + 1) % m; k != top; k = (k + 1) % m) right.push_back({face[k], false});
    std::reverse(right.begin(), right.end());
    size_t i = 0, j = 0;
    while (i < left.size() || j < right.size()) {
        if (j >= right.size() || (i < left.size() && above(left[i].first, right[j].first)))
            u.push_back(left[i++]);
        else
            u.push_back(right[j++]);
    }
    auto ccw = [&](int a, int b, int c) {
        const int o = orient(P.vertex(a), P.vertex(b), P.vertex(c));
        if (o == 0) throw DegenerateInput("three collinear vertices in a monotone piece");
        if (o > 0) out.push_back({a, b, c});
        else out.push_back({a, c, b});
    };
    std::vector<std::pair<int, bool>> st{u[0], u[1]};
    const int M = static_cast<int>(u.size());
    for (int k = 2; k < M - 1; ++k) {
        if (u[k].second != st.back().second) {
            while (st.size() > 1) {
                auto v1 = st.back();
                st.pop_back();
                ccw(u[k].first, v1.first, st.back().first);
            }
            st.clear();
            st.push_back(u[k - 1]);
            st.push_back(u[k]);
        } else {
            auto last = st.back();
            st.pop_back();
            while (!st.empty()) {
                const int o = orient(P.vertex(st.back().first), P.vertex(last.first), P.vertex(u[k].first));
                const bool inside = u[k].second ? (o > 0) : (o < 0);
                if (!inside) break;
                ccw(st.back().first, last.first, u[k].first);
                last = st.back();
                st.pop_back();
            }
            st.push_back(last);
            st.push_back(u[k]);
        }
    }
    while (st.size() > 1) {
        auto v1 = st.back();
        st.pop_back();
        ccw(u[M - 1].first, v1.first, st.back().first);
    }
}

}  // namespace detail

inline Triangulation triangulate(const SimplePolygon& P) {
    const int n = P.size();
    const auto diag = detail::monotone_diagonals(P);
    const auto faces = detail::faces_with_diagonals(P, diag);
    Triangulation T;
    for (const auto& f : faces) detail::triangulate_monotone(P, f, T.tri);
    if (static_cast<int>(T.tri.size()) != n - 2) throw std::logic_error("prs: triangulation has wrong size");
    std::map<std::pair<int, int>, std::pair<int, int>> edge_owner;  // directed edge -> (triangle, k)
    T.nbr.assign(T.tri.size(), {-1, -1, -1});
    T.vertex_triangle.assign(n, -1);
    for (int t = 0; t < static_cast<int>(T.tri.size()); ++t)
        for (int k = 0; k < 3; ++k) {
            const int a = T.tri[t][k], b = T.tri[t][(k + 1) % 3];
            edge_owner[{a, b}] = {t, k};
            T.vertex_triangle[a] = t;
        }
    for (int t = 0; t < static_cast<int>(T.tri.size()); ++t)
        for (int k = 0; k < 3; ++k) {
            const int a = T.tri[t][k], b = T.tri[t][(k + 1) % 3];
            auto it = edge_owner.find({b, a});
            if (it != edge_owner.end()) T.nbr[t][k] = it->second.first;
        }
    return T;
}

}  // namespace prs
