// Shortest paths between polygon vertices (geodesics), by the funnel algorithm
// (Lee and Preparata 1984; Hershberger and Snoeyink 1994) on the sleeve of a
// triangulation. Time is linear in the number of sleeve triangles.
//
// Hershberger and Suri use the shortest-path query structure of Guibas and
// Hershberger to obtain linear total preprocessing; the funnel algorithm gives the
// same paths.
#pragma once

#include "triangulation.hpp"

#include <deque>
#include <vector>

namespace prs {

class GeodesicOracle {
   public:
    GeodesicOracle(const SimplePolygon& P, const Triangulation& T) : P_(P), T_(T) {
        const int m = static_cast<int>(T.tri.size());
        parent_.assign(m, -1);
        depth_.assign(m, 0);
        std::vector<int> queue{0};
        std::vector<char> seen(m, 0);
        seen[0] = 1;
        for (size_t h = 0; h < queue.size(); ++h) {
            const int t = queue[h];
            for (int k = 0; k < 3; ++k) {
                const int s = T.nbr[t][k];
                if (s >= 0 && !seen[s]) {
                    seen[s] = 1;
                    parent_[s] = t;
                    depth_[s] = depth_[t] + 1;
                    queue.push_back(s);
                }
            }
        }
    }

    // Vertices of the shortest path from u to v inside the closed polygon, from u to v.
    // Polygon vertices lying on the path are included (as straight bends), so no path
    // edge passes through a vertex.
    std::vector<int> path(int u, int v) const {
        if (u == v) return {u};
        // Direct (issue #14): adjacent vertices are joined by their edge, and in a strictly
        // convex polygon every pair by a chord; no vertex lies on either, so no straight bend.
        if (v == P_.next(u) || u == P_.next(v) || P_.strictly_convex()) return {u, v};
        return funnel_path(u, v);
    }

    // The same path by the funnel on the sleeve, for every pair (the reference for path's
    // direct cases in the tests).
    std::vector<int> funnel_path(int u, int v) const {
        if (u == v) return {u};
        std::vector<int> seq = sleeve(T_.vertex_triangle[u], T_.vertex_triangle[v]);
        auto has = [&](int t, int w) { return T_.tri[t][0] == w || T_.tri[t][1] == w || T_.tri[t][2] == w; };
        size_t lo = 0, hi = seq.size();  // [lo, hi)
        while (hi - lo > 1 && has(seq[lo + 1], u)) ++lo;
        while (hi - lo > 1 && has(seq[hi - 2], v)) --hi;
        if (hi - lo == 1) return {u, v};
        std::deque<int> D{u};
        size_t apex = 0;
        std::vector<int> out{u};
        int lastL = -1, lastR = -1;
        auto pt = [&](int i) -> const Point& { return P_.vertex(i); };
        // p lies beyond b on the ray from a through b.
        auto beyond = [&](int a, int b, int p) {
            const Point &A = pt(a), &B = pt(b), &Q = pt(p);
            return sgn(Rational((B.x - A.x) * (Q.x - B.x) + (B.y - A.y) * (Q.y - B.y))) > 0;
        };
        // Collinear cases keep a vertex that lies on the path, so the path passes through
        // it as a straight bend.
        auto add_right = [&](int p) {
            auto pop = [&](int a, int b) {
                const int o = orient(pt(a), pt(b), pt(p));
                return o > 0 || (o == 0 && !beyond(a, b, p));
            };
            auto cross_left = [&](int a, int b) {
                const int o = orient(pt(a), pt(b), pt(p));
                return o > 0 || (o == 0 && beyond(a, b, p));
            };
            while (D.size() - 1 > apex && pop(D[D.size() - 2], D.back())) D.pop_back();
            if (D.size() - 1 == apex) {
                while (apex > 0 && cross_left(D[apex], D[apex - 1])) {
                    out.push_back(D[apex - 1]);
                    D.resize(apex);
                    --apex;
                }
            }
            D.push_back(p);
        };
        auto add_left = [&](int p) {
            auto pop = [&](int a, int b) {
                const int o = orient(pt(a), pt(b), pt(p));
                return o < 0 || (o == 0 && !beyond(a, b, p));
            };
            auto cross_right = [&](int a, int b) {
                const int o = orient(pt(a), pt(b), pt(p));
                return o < 0 || (o == 0 && beyond(a, b, p));
            };
            while (apex > 0 && pop(D[1], D[0])) {
                D.pop_front();
                --apex;
            }
            if (apex == 0) {
                while (D.size() > 1 && cross_right(D[0], D[1])) {
                    out.push_back(D[1]);
                    D.pop_front();
                }
            }
            D.push_front(p);
            ++apex;
        };
        for (size_t i = lo; i + 1 < hi; ++i) {
            const int t = seq[i], s = seq[i + 1];
            int k = 0;
            while (T_.nbr[t][k] != s) ++k;
            const int R = T_.tri[t][k], L = T_.tri[t][(k + 1) % 3];
            if (L != lastL) add_left(L);
            if (R != lastR) add_right(R);
            lastL = L;
            lastR = R;
        }
        add_right(v);
        for (size_t i = apex + 1; i < D.size(); ++i) out.push_back(D[i]);
        return out;
    }

   private:
    std::vector<int> sleeve(int a, int b) const {
        std::vector<int> front, back;
        while (a != b) {
            if (depth_[a] >= depth_[b]) {
                front.push_back(a);
                a = parent_[a];
            } else {
                back.push_back(b);
                b = parent_[b];
            }
        }
        front.push_back(a);
        front.insert(front.end(), back.rbegin(), back.rend());
        return front;
    }

    const SimplePolygon& P_;
    const Triangulation& T_;
    std::vector<int> parent_, depth_;
};

}  // namespace prs
