// Point location for ray sources: a trapezoidal map of the polygon's edges with its
// search DAG, built by randomized incremental insertion (de Berg et al., Computational
// Geometry, 3rd ed., ch. 6; expected O(n log n) construction, O(n) size, O(log n)
// query). A query returns the polygon edge directly below the point inside its
// trapezoid; the caller then walks the Steiner triangulation from that edge to the
// point along a segment inside P, which crosses O(log n) triangles (Theorem 5.3 of
// Hershberger and Suri applies to every segment in P).
//
// Hershberger and Suri locate the ray's origin with "any of the well-known data
// structures for point location"; this combination meets the same bounds in
// expectation. Insertion order is shuffled with a fixed seed, so builds are
// reproducible. The x-order is lexicographic (x, then y), a symbolic shear, so vertical
// edges and equal x-coordinates need no special case.
#pragma once

#include "polygon.hpp"

#include <algorithm>
#include <random>
#include <stdexcept>
#include <vector>

namespace prs {

class PointLocator {
   public:
    struct Result {
        enum Kind {
            Outside,
            AtVertex,   // `index` is the polygon vertex
            OnEdge,     // `index` is the polygon edge (index -> index+1) containing the point
            AboveEdge,  // `index` is the polygon edge directly below the point inside P
        } kind;
        int index;
        // For AboveEdge: the x-extent of the trapezoid holding the point, as points whose
        // x-coordinates bound it (the trapezoid is convex and lies in P).
        const Point* left = nullptr;
        const Point* right = nullptr;
    };

    explicit PointLocator(const SimplePolygon& P, unsigned long long seed = 0x5eed5eedULL) : P_(P) {
        pts_ = P.vertices();
        Rational minx = pts_[0].x, maxx = minx, miny = pts_[0].y, maxy = miny;
        for (const auto& p : pts_) {
            minx = std::min(minx, p.x);
            maxx = std::max(maxx, p.x);
            miny = std::min(miny, p.y);
            maxy = std::max(maxy, p.y);
        }
        const int V = static_cast<int>(pts_.size());
        pts_.emplace_back(minx - 1, miny - 1);  // V   lower left
        pts_.emplace_back(maxx + 1, maxy + 1);  // V+1 upper right
        pts_.emplace_back(minx - 1, maxy + 1);  // V+2 upper left
        pts_.emplace_back(maxx + 1, miny - 1);  // V+3 lower right
        segs_.push_back({V + 2, V + 1, -1, false});  // top of the box
        segs_.push_back({V, V + 3, -1, false});      // bottom of the box
        traps_.push_back(Trap{0, 1, V, V + 1, -1, -1, -1, -1, 0});
        nodes_.push_back(Node{Node::Leaf, 0, -1, -1});
        std::vector<int> order;
        for (int i = 0; i < V; ++i) {
            const int a = i, b = P.next(i);
            // The interior is to the left of a -> b; "above" is left of the left-to-right direction.
            if (xy_less(pts_[a], pts_[b])) segs_.push_back({a, b, i, true});
            else segs_.push_back({b, a, i, false});
            order.push_back(static_cast<int>(segs_.size()) - 1);
        }
        std::mt19937_64 rng(seed);
        std::shuffle(order.begin(), order.end(), rng);
        for (int s : order) insert(s);
    }

    Result locate(const Point& q) const {
        int v = 0;
        for (size_t steps = 0;; ++steps) {
            if (steps > nodes_.size()) throw std::logic_error("prs: point location search does not terminate");
            const Node& nd = nodes_[v];
            if (nd.type == Node::Leaf) {
                const Seg& bot = segs_[traps_[nd.i].bot];
                if (bot.edge < 0 || !bot.interior_above) return Result{Result::Outside, -1};
                return Result{Result::AboveEdge, bot.edge, &pts_[traps_[nd.i].leftp], &pts_[traps_[nd.i].rightp]};
            }
            if (nd.type == Node::X) {
                if (pts_[nd.i] == q) {
                    if (nd.i < P_.size()) return Result{Result::AtVertex, nd.i};
                    return Result{Result::Outside, -1};
                }
                v = xy_less(q, pts_[nd.i]) ? nd.a : nd.b;
            } else {
                const Seg& s = segs_[nd.i];
                const int o = orient(pts_[s.p], pts_[s.q], q);
                if (o == 0) return Result{Result::OnEdge, s.edge};  // strictly between the endpoints
                v = o > 0 ? nd.a : nd.b;
            }
        }
    }

    size_t trapezoid_count() const { return traps_.size(); }

   private:
    struct Seg {
        int p, q;             // lexicographically p < q
        int edge;             // polygon edge, or -1 for the bounding box
        bool interior_above;  // the polygon interior lies above (left of p -> q)
    };
    struct Trap {
        int top, bot, leftp, rightp;
        int ul, ll, ur, lr;  // neighbours sharing the top (u) or bottom (l) segment
        int leaf;
    };
    struct Node {
        enum Type { X, Y, Leaf } type;
        int i;     // point, segment or trapezoid
        int a, b;  // X: left, right; Y: above, below
    };

    bool lex_less(int a, int b) const { return xy_less(pts_[a], pts_[b]); }
    bool above_seg(int s, int r) const { return orient(pts_[segs_[s].p], pts_[segs_[s].q], pts_[r]) > 0; }

    int find_for_insert(int s) const {
        const int p = segs_[s].p, q = segs_[s].q;
        int v = 0;
        for (size_t steps = 0; nodes_[v].type != Node::Leaf; ++steps) {
            if (steps > nodes_.size()) throw std::logic_error("prs: point location search does not terminate");
            const Node& nd = nodes_[v];
            if (nd.type == Node::X) {
                v = (nd.i == p || !lex_less(p, nd.i)) ? nd.b : nd.a;
            } else {
                const Seg& t = segs_[nd.i];
                int o = orient(pts_[t.p], pts_[t.q], pts_[p]);
                if (o == 0) o = orient(pts_[t.p], pts_[t.q], pts_[q]);  // shared left endpoint: compare slopes
                v = o > 0 ? nd.a : nd.b;
            }
        }
        return nodes_[v].i;
    }

    int new_trap(int top, int bot, int leftp, int rightp) {
        traps_.push_back(Trap{top, bot, leftp, rightp, -1, -1, -1, -1, -1});
        nodes_.push_back(Node{Node::Leaf, static_cast<int>(traps_.size()) - 1, -1, -1});
        traps_.back().leaf = static_cast<int>(nodes_.size()) - 1;
        return static_cast<int>(traps_.size()) - 1;
    }
    int new_node(Node n) {
        nodes_.push_back(n);
        return static_cast<int>(nodes_.size()) - 1;
    }

    void insert(int s) {
        const int p = segs_[s].p, q = segs_[s].q;
        std::vector<int> D{find_for_insert(s)};
        while (lex_less(traps_[D.back()].rightp, q)) {
            const Trap& t = traps_[D.back()];
            D.push_back(above_seg(s, t.rightp) ? t.lr : t.ur);
            if (D.back() < 0 || D.size() > traps_.size())
                throw std::logic_error("prs: trapezoidal map traversal failed");
        }
        const int k = static_cast<int>(D.size()) - 1;
        std::vector<Trap> old;
        for (int d : D) old.push_back(traps_[d]);

        int lt = -1, rt = -1;
        if (old[0].leftp != p) lt = new_trap(old[0].top, old[0].bot, old[0].leftp, p);
        if (old[k].rightp != q) rt = new_trap(old[k].top, old[k].bot, q, old[k].rightp);
        int up = new_trap(old[0].top, s, p, -1);
        int dn = new_trap(s, old[0].bot, p, -1);
        // Replace `from` by `to` in a neighbour's right (or left) pointer on the top (u) or bottom (l) side.
        auto fix_right = [&](int nb, int from, int to, bool upper) {
            if (nb < 0) return;
            int& f = upper ? traps_[nb].ur : traps_[nb].lr;
            if (f == from) f = to;
        };
        auto fix_left = [&](int nb, int from, int to, bool upper) {
            if (nb < 0) return;
            int& f = upper ? traps_[nb].ul : traps_[nb].ll;
            if (f == from) f = to;
        };
        if (lt >= 0) {
            traps_[lt].ul = old[0].ul;
            traps_[lt].ll = old[0].ll;
            fix_right(old[0].ul, D[0], lt, true);
            fix_right(old[0].ll, D[0], lt, false);
            traps_[lt].ur = up;
            traps_[lt].lr = dn;
            traps_[up].ul = lt;
            traps_[dn].ll = lt;
        } else {
            traps_[up].ul = old[0].ul;
            fix_right(old[0].ul, D[0], up, true);
            traps_[dn].ll = old[0].ll;
            fix_right(old[0].ll, D[0], dn, false);
        }
        std::vector<int> up_of(k + 1), dn_of(k + 1);
        up_of[0] = up;
        dn_of[0] = dn;
        for (int j = 1; j <= k; ++j) {
            const int r = old[j - 1].rightp;
            if (above_seg(s, r)) {  // the vertical through r splits the part above s
                traps_[up].rightp = r;
                traps_[up].ur = old[j - 1].ur;
                fix_left(old[j - 1].ur, D[j - 1], up, true);
                const int nu = new_trap(old[j].top, s, r, -1);
                traps_[up].lr = nu;
                traps_[nu].ll = up;
                traps_[nu].ul = old[j].ul;
                fix_right(old[j].ul, D[j], nu, true);
                up = nu;
            } else {  // it splits the part below s
                traps_[dn].rightp = r;
                traps_[dn].lr = old[j - 1].lr;
                fix_left(old[j - 1].lr, D[j - 1], dn, false);
                const int nd = new_trap(s, old[j].bot, r, -1);
                traps_[dn].ur = nd;
                traps_[nd].ul = dn;
                traps_[nd].ll = old[j].ll;
                fix_right(old[j].ll, D[j], nd, false);
                dn = nd;
            }
            up_of[j] = up;
            dn_of[j] = dn;
        }
        traps_[up].rightp = q;
        traps_[dn].rightp = q;
        if (rt >= 0) {
            traps_[rt].ur = old[k].ur;
            traps_[rt].lr = old[k].lr;
            fix_left(old[k].ur, D[k], rt, true);
            fix_left(old[k].lr, D[k], rt, false);
            traps_[rt].ul = up;
            traps_[rt].ll = dn;
            traps_[up].ur = rt;
            traps_[dn].lr = rt;
        } else {
            traps_[up].ur = old[k].ur;
            fix_left(old[k].ur, D[k], up, true);
            traps_[dn].lr = old[k].lr;
            fix_left(old[k].lr, D[k], dn, false);
        }
        for (int j = 0; j <= k; ++j) {
            const int leaf = old[j].leaf;
            int root = new_node(Node{Node::Y, s, traps_[up_of[j]].leaf, traps_[dn_of[j]].leaf});
            if (j == k && rt >= 0) root = new_node(Node{Node::X, q, root, traps_[rt].leaf});
            if (j == 0 && lt >= 0) root = new_node(Node{Node::X, p, traps_[lt].leaf, root});
            nodes_[leaf] = nodes_[root];
        }
    }

    const SimplePolygon& P_;
    std::vector<Point> pts_;
    std::vector<Seg> segs_;
    std::vector<Trap> traps_;
    std::vector<Node> nodes_;
};

}  // namespace prs
