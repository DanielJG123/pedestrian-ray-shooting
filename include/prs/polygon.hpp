// Input polygon: validation and counterclockwise normalization.
#pragma once

#include "geometry.hpp"
#include "sweep.hpp"

#include <algorithm>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

namespace prs {

// A simple polygon without holes, stored counterclockwise. Vertex i of the stored
// polygon is vertex `input_index(i)` of the caller's ring; edge i joins stored
// vertices i and i+1 (mod n).
class SimplePolygon {
   public:
    explicit SimplePolygon(const std::vector<std::pair<double, double>>& ring, bool check_simple = true) {
        std::vector<Point> pts;
        pts.reserve(ring.size());
        for (const auto& [x, y] : ring) pts.emplace_back(exact(x), exact(y));
        init(std::move(pts), check_simple);
    }
    explicit SimplePolygon(std::vector<Point> ring, bool check_simple = true) { init(std::move(ring), check_simple); }

    int size() const { return static_cast<int>(v_.size()); }
    const Point& vertex(int i) const { return v_[static_cast<size_t>(i)]; }
    const std::vector<Point>& vertices() const { return v_; }
    int next(int i) const { return i + 1 == size() ? 0 : i + 1; }
    int prev(int i) const { return i == 0 ? size() - 1 : i - 1; }
    // Index of stored vertex i in the caller's ring.
    int input_index(int i) const { return reversed_ ? (size() - 1 - i) : i; }
    // Index in the caller's ring of the edge joining stored vertices i and i+1.
    int input_edge(int i) const { return reversed_ ? (size() - 2 - i + size()) % size() : i; }
    bool reversed() const { return reversed_; }
    // Twice the area (positive).
    const Rational& twice_area() const { return area2_; }
    bool is_reflex(int i) const { return orient(vertex(prev(i)), vertex(i), vertex(next(i))) < 0; }
    // No reflex vertex (straight vertices are rejected), from construction: then every pair of
    // vertices sees each other along a chord, and no three vertices are collinear.
    bool strictly_convex() const { return convex_; }

   private:
    void init(std::vector<Point> pts, bool check_simple) {
        if (pts.size() >= 2 && pts.front() == pts.back()) pts.pop_back();  // closing duplicate
        if (pts.size() < 3) throw InputError("a polygon needs at least three vertices");
        const size_t n = pts.size();
        for (size_t i = 0; i < n; ++i) {
            const Point& a = pts[(i + n - 1) % n];
            const Point& b = pts[i];
            const Point& c = pts[(i + 1) % n];
            if (b == c) throw InputError("repeated consecutive vertex " + std::to_string(i));
            if (orient(a, b, c) == 0)
                throw DegenerateInput("vertex " + std::to_string(i) + " is collinear with its neighbours");
        }
        Rational s = 0;
        for (size_t i = 0; i < n; ++i) {
            const Point& p = pts[i];
            const Point& q = pts[(i + 1) % n];
            s += p.x * q.y - p.y * q.x;
        }
        if (s == 0) throw InputError("polygon has zero area");
        reversed_ = s < 0;
        if (reversed_) {
            std::reverse(pts.begin(), pts.end());
            s = -s;
        }
        area2_ = s;
        v_ = std::move(pts);
        convex_ = true;
        for (int i = 0; i < size() && convex_; ++i) convex_ = !is_reflex(i);
        if (check_simple) require_simple();
    }

    bool edges_conflict(int i, int j) const {
        const int n = size();
        if (i == j) return false;
        if ((i + 1) % n == j || (j + 1) % n == i) return false;  // adjacent: meet only at the shared vertex
        return segments_intersect(v_[i], v_[(i + 1) % n], v_[j], v_[(j + 1) % n]);
    }

    // Shamos-Hoey sweep: O(n log n) exact test that no two non-adjacent edges touch.
    void require_simple() const {
        const int n = size();
        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) { return sweep_before(v_[a], v_[b]); });
        for (int k = 0; k + 1 < n; ++k)
            if (v_[order[k]] == v_[order[k + 1]]) throw InputError("repeated vertex");
        using Status = std::set<detail::SweepSegment, detail::SweepLess>;
        Status status;
        std::vector<Status::iterator> handle(n, status.end());
        auto fail = [](int i, int j) {
            throw InputError("polygon is not simple (edges " + std::to_string(i) + " and " + std::to_string(j) +
                             " intersect)");
        };
        auto check = [&](Status::iterator it, Status::iterator jt) {
            if (it == status.end() || jt == status.end()) return;
            if (edges_conflict(it->id, jt->id)) fail(it->id, jt->id);
        };
        for (int vi : order) {
            const int e_in = (vi + n - 1) % n, e_out = vi;  // edges ending / starting at vi
            int ending[2], starting[2], ne = 0, ns = 0;
            for (int e : {e_in, e_out}) {
                const int other = (e == e_in) ? e_in : (vi + 1) % n;
                if (sweep_before(v_[other], v_[vi])) ending[ne++] = e;
                else starting[ns++] = e;
            }
            for (int k = 0; k < ne; ++k) {
                auto it = handle[ending[k]];
                if (it == status.end()) continue;
                auto nx = std::next(it);
                if (it != status.begin() && nx != status.end()) check(std::prev(it), nx);
                status.erase(it);
                handle[ending[k]] = status.end();
            }
            for (int k = 0; k < ns; ++k) {
                const int e = starting[k];
                auto [it, ok] = status.insert(detail::make_sweep_segment(v_[e], v_[(e + 1) % n], e));
                if (!ok) fail(e, it->id);
                handle[e] = it;
                if (it != status.begin()) check(std::prev(it), it);
                check(it, std::next(it));
            }
        }
    }

    std::vector<Point> v_;
    Rational area2_;
    bool reversed_ = false;
    bool convex_ = false;
};

}  // namespace prs
