// Public interface: exact ray shooting in a simple polygon with Hershberger and Suri's
// Steiner triangulation ("A pedestrian approach to ray shooting: shoot a ray, take a
// walk", J. Algorithms 18(3), 1995).
//
//   prs::RayShooter rs({{0, 0}, {4, 0}, {4, 3}, {0, 3}});
//   auto hit = rs.shoot(prs::Point(1, 1), prs::Point(1, 0));  // hit.t == 3, edge 1
//
// Query cost: one point location and a walk that crosses O(log n) triangles. Space O(n).
// The point location is a randomized search structure built with a fixed seed (expected
// O(log n) over random insertion orders); a source on the vertical line through a mesh
// vertex can take an exact fallback that scans faces, O(n) at worst. Rays from a vertex
// (shoot_from_vertex) or from an edge need no point location.
#pragma once

#include "point_location.hpp"
#include "steiner_triangulation.hpp"
#include "walk.hpp"
#include "weights.hpp"

#include <initializer_list>
#include <memory>
#include <optional>

namespace prs {

struct Hit {
    enum Kind { Edge, Vertex };
    Kind kind = Edge;
    // In the caller's numbering: the polygon edge (joining input vertices i and i+1) whose
    // relative interior the ray leaves through, or the input vertex where it leaves.
    int index = -1;
    // The foot is source + t * direction, t >= 0.
    Rational t;
    Point foot;
    // Steiner-triangulation faces entered by the walk (plus edges travelled along).
    long faces_visited = 0;
};

struct Options {
    enum class Weights { Paper, Uniform };
    Weights weights = Weights::Paper;
    // Compute tangent weights at every GDT level instead of the paper's top
    // floor(log n - 2 log log n) levels.
    bool tangents_at_all_levels = false;
    // Run the O(n log n) exact simplicity check on the input.
    bool check_simple = true;
};

class RayShooter {
   public:
    explicit RayShooter(const std::vector<std::pair<double, double>>& ring, Options opt = {})
        : P_(std::make_unique<SimplePolygon>(ring, opt.check_simple)) {
        build(opt);
    }
    RayShooter(std::initializer_list<std::pair<double, double>> ring, Options opt = {})
        : RayShooter(std::vector<std::pair<double, double>>(ring), opt) {}
    explicit RayShooter(std::vector<Point> ring, Options opt = {})
        : P_(std::make_unique<SimplePolygon>(std::move(ring), opt.check_simple)) {
        build(opt);
    }

    // Ray from any point of the closed polygon. Throws std::invalid_argument if the
    // source is outside P or the direction is zero.
    Hit shoot(const Point& source, const Point& direction) const {
        require_direction(direction);
        return finish(walk_from(locator_->locate(source), source, direction), source, direction);
    }
    Hit shoot(double sx, double sy, double dx, double dy) const {
        return shoot(Point(exact(sx), exact(sy)), Point(exact(dx), exact(dy)));
    }

    // Ray from input vertex v (no point location needed).
    Hit shoot_from_vertex(int input_vertex, const Point& direction) const {
        require_direction(direction);
        const int v = stored_vertex(input_vertex);
        const Point& s = P_->vertex(v);
        return finish(walker_->from_vertex(v, s.x, s.y, direction.x, direction.y), s, direction);
    }

    // True when the closed segment ab lies in the closed polygon. One point location, reused
    // for the walk (issue #12): the walk's hit numerator is compared against its positive
    // denominator, which is exactly t >= 1 without forming the quotient. A false answer for
    // either endpoint outside, in either order (review, issue #3: an outside first endpoint
    // threw, from shoot's check of its source).
    bool segment_inside(const Point& a, const Point& b) const {
        const auto loc = locator_->locate(a);
        if (loc.kind == PointLocator::Result::Outside) return false;
        if (a == b) return true;
        const RayHit<Rational> r = walk_from(loc, a, Point(b.x - a.x, b.y - a.y));
        return r.t_num >= r.t_den;
    }

    const SimplePolygon& polygon() const { return *P_; }
    const Mesh& mesh() const { return steiner_->mesh; }
    const GeodesicDecomposition& decomposition() const { return *D_; }
    const WeightStats& weight_stats() const { return wstats_; }
    // Number of Steiner meshes built: one when no tangent queries are needed, two when a
    // bootstrap mesh runs the admissibility test (issue #11). For tests and benchmarking.
    int mesh_builds() const { return mesh_builds_; }

   private:
    static void require_direction(const Point& d) {
        if (sgn(d.x) == 0 && sgn(d.y) == 0) throw std::invalid_argument("prs: zero direction");
    }
    int stored_vertex(int input_vertex) const {
        const int n = P_->size();
        if (input_vertex < 0 || input_vertex >= n) throw std::out_of_range("prs: vertex index");
        return P_->reversed() ? n - 1 - input_vertex : input_vertex;
    }

    void build(const Options& opt) {
        T_ = std::make_unique<Triangulation>(triangulate(*P_));
        G_ = std::make_unique<GeodesicOracle>(*P_, *T_);
        D_ = std::make_unique<GeodesicDecomposition>(build_geodesic_decomposition(*P_, *G_));
        if (opt.weights == Options::Weights::Uniform) {
            steiner_ = std::make_unique<SteinerTriangulation>(build_steiner_triangulation(*P_, *D_, uniform_weights(*D_)));
            ++mesh_builds_;
        } else {
            // Issue #11: the bootstrap uniform mesh is only needed for the exact tangent
            // admissibility test. When no node is eligible for tangent queries, build the
            // final mesh directly (top_levels == 0 reuses the uniform result; top_levels == 1
            // gives only the root bay weights).
            const int top = detail::tangent_top_levels(P_->size(), opt.tangents_at_all_levels);
            if (!detail::tangent_queries_needed(*D_, top)) {
                const ChainWeights w = detail::hershberger_suri_weights_nullable(*P_, *D_, nullptr, opt.tangents_at_all_levels, &wstats_);
                steiner_ = std::make_unique<SteinerTriangulation>(build_steiner_triangulation(*P_, *D_, w));
                ++mesh_builds_;
            } else {
                const SteinerTriangulation first = build_steiner_triangulation(*P_, *D_, uniform_weights(*D_));
                ++mesh_builds_;
                const ChainWeights w = detail::hershberger_suri_weights_nullable(*P_, *D_, &first.mesh, opt.tangents_at_all_levels, &wstats_);
                steiner_ = std::make_unique<SteinerTriangulation>(build_steiner_triangulation(*P_, *D_, w));
                ++mesh_builds_;
            }
        }
        locator_ = std::make_unique<PointLocator>(*P_);
        walker_ = std::make_unique<MeshWalker<Rational>>(steiner_->mesh);
    }

    // The walk for a source whose location is already known: the dispatch of `shoot`,
    // separated so that a caller can reuse one PointLocator::Result (issue #12).
    RayHit<Rational> walk_from(const PointLocator::Result& loc, const Point& source, const Point& direction) const {
        switch (loc.kind) {
            case PointLocator::Result::Outside: throw std::invalid_argument("prs: ray source is outside the polygon");
            case PointLocator::Result::AtVertex:
                return walker_->from_vertex(loc.index, source.x, source.y, direction.x, direction.y);
            case PointLocator::Result::OnEdge: {
                const int h = mesh().fan[loc.index][0];  // the polygon edge's half-edge
                return walker_->from_edge(h, source.x, source.y, direction.x, direction.y);
            }
            case PointLocator::Result::AboveEdge: break;
        }
        const auto f = locate_face(loc, source);
        if (f.located_vertex >= 0)
            return walker_->from_vertex(f.located_vertex, source.x, source.y, direction.x, direction.y);
        return walker_->from_face(f.located_face, source.x, source.y, direction.x, direction.y);
    }

    // Walks from the polygon edge below `q` to `q`, starting at generic points of that edge
    // inside q's trapezoid so that the walk does not run along a mesh edge.
    RayHit<Rational> locate_face(const PointLocator::Result& loc, const Point& q) const {
        const int e = loc.index;
        const Point& a = P_->vertex(e);
        const Point& b = P_->vertex(P_->next(e));
        const Rational& xl = loc.left->x;
        const Rational& xr = loc.right->x;
        static const int num[] = {1, 1, 2, 1, 3, 2, 5, 3, 7, 4};
        static const int den[] = {2, 3, 3, 5, 7, 7, 11, 11, 13, 13};
        if (xl < xr && a.x != b.x) {
            for (int k = 0; k < 10; ++k) {
                const Rational x = xl + (xr - xl) * Rational(num[k], den[k]);
                const Point start(x, a.y + (x - a.x) * (b.y - a.y) / (b.x - a.x));
                if (start == q) continue;
                const auto r = walker_->locate_from_edge(e, start, q);
                if (!r.aligned) return r;
            }
        }
        // Degenerate fallback (zero-width trapezoid, or every start aligned): exact scan.
        RayHit<Rational> r;
        const Mesh& M = mesh();
        for (int f = 0; f < static_cast<int>(M.face.size()); ++f) {
            if (M.flat[f]) continue;
            bool in = true;
            for (int k = 0; k < 3 && in; ++k)
                in = orient(M.point[M.face[f][k]], M.point[M.face[f][(k + 1) % 3]], q) >= 0;
            if (in) {
                r.located_face = f;
                return r;
            }
        }
        throw std::logic_error("prs: point location failed");
    }

    Hit finish(const RayHit<Rational>& r, const Point& s, const Point& d) const {
        Hit h;
        h.kind = r.kind == RayHit<Rational>::Edge ? Hit::Edge : Hit::Vertex;
        h.index = h.kind == Hit::Edge ? P_->input_edge(r.feature) : P_->input_index(r.feature);
        h.t = r.t_num / r.t_den;
        h.foot = Point(s.x + h.t * d.x, s.y + h.t * d.y);
        h.faces_visited = r.faces_visited;
        return h;
    }

    std::unique_ptr<SimplePolygon> P_;
    std::unique_ptr<Triangulation> T_;
    std::unique_ptr<GeodesicOracle> G_;
    std::unique_ptr<GeodesicDecomposition> D_;
    std::unique_ptr<SteinerTriangulation> steiner_;
    std::unique_ptr<PointLocator> locator_;
    std::unique_ptr<MeshWalker<Rational>> walker_;
    WeightStats wstats_;
    int mesh_builds_ = 0;
};

}  // namespace prs
