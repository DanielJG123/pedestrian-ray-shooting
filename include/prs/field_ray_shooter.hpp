// Ray shooting with coordinates in any exact ordered field, for example real algebraic
// numbers, from a point on a known polygon edge or at a polygon vertex.
//
//   prs::RayShooter rs(ring);
//   prs::FieldRayShooter<FT> fs(rs);                 // O(n) once: the mesh in FT
//   auto h = fs.shoot_from_edge(e, sx, sy, dx, dy);  // foot = s + (h.t_num / h.t_den) d
//
// The source's polygon edge (or vertex) is given, so no point location is needed: the
// query is the walk of RayShooter::shoot through the same Steiner triangulation, started
// on that edge. With the paper's weights the walk crosses O(log n) triangles, and every
// decision is the sign of a polynomial in the source, the direction and rational mesh
// coordinates (walk.hpp). Semantics are those of RayShooter::shoot: P is closed, a ray
// running along an edge or grazing a reflex vertex stays inside, and t* = 0 when the ray
// leaves P at once.
//
// FT must be an exact ordered field type constructible from Rational, with +, -, * and a
// free function sgn(const FT&) returning -1, 0 or 1.
#pragma once

#include "ray_shooter.hpp"

#include <stdexcept>

namespace prs {

template <class FT>
struct FieldHit {
    Hit::Kind kind = Hit::Edge;
    // In the caller's numbering, as in Hit: the edge whose relative interior the ray leaves
    // through, or the vertex where it leaves.
    int index = -1;
    // t* = t_num / t_den, t_den > 0. The quotient is left to the caller (FT need not divide).
    FT t_num, t_den;
    long faces_visited = 0;
    // True when the ray reaches source + s * direction inside P, that is t* >= s.
    bool reaches(const FT& s) const { return sgn(FT(t_num - s * t_den)) >= 0; }
};

template <class FT>
class FieldRayShooter {
   public:
    // `rs` must outlive this object.
    explicit FieldRayShooter(const RayShooter& rs) : rs_(rs), walker_(rs.mesh()) {}

    // Ray from input vertex v along d.
    FieldHit<FT> shoot_from_vertex(int input_vertex, const FT& dx, const FT& dy) const {
        require_direction(dx, dy);
        const int v = stored_vertex(input_vertex);
        const Point& p = rs_.polygon().vertex(v);
        return finish(walker_.from_vertex(v, FT(p.x), FT(p.y), dx, dy));
    }

    // Ray from the point s of the closed input edge e (joining input vertices e and e + 1)
    // along d. Throws std::invalid_argument if s is not on that closed edge or d is zero.
    FieldHit<FT> shoot_from_edge(int input_edge, const FT& sx, const FT& sy, const FT& dx, const FT& dy) const {
        require_direction(dx, dy);
        const SimplePolygon& P = rs_.polygon();
        const int n = P.size();
        if (input_edge < 0 || input_edge >= n) throw std::out_of_range("prs: edge index");
        const int e = P.reversed() ? (2 * n - 2 - input_edge) % n : input_edge;  // stored edge e, e+1
        const Point& a = P.vertex(e);
        const Point& b = P.vertex(P.next(e));
        const FT ax(a.x), ay(a.y), bx(b.x), by(b.y);
        if (sgn(FT((bx - ax) * (sy - ay) - (by - ay) * (sx - ax))) != 0 ||
            sgn(FT((sx - ax) * (bx - ax) + (sy - ay) * (by - ay))) < 0 ||
            sgn(FT((sx - bx) * (ax - bx) + (sy - by) * (ay - by))) < 0)
            throw std::invalid_argument("prs: source is not on the given edge");
        if (sgn(FT(sx - ax)) == 0 && sgn(FT(sy - ay)) == 0) return finish(walker_.from_vertex(e, sx, sy, dx, dy));
        if (sgn(FT(sx - bx)) == 0 && sgn(FT(sy - by)) == 0)
            return finish(walker_.from_vertex(P.next(e), sx, sy, dx, dy));
        return finish(walker_.from_edge(rs_.mesh().fan[e][0], sx, sy, dx, dy));
    }

    const RayShooter& ray_shooter() const { return rs_; }

   private:
    static void require_direction(const FT& dx, const FT& dy) {
        if (sgn(dx) == 0 && sgn(dy) == 0) throw std::invalid_argument("prs: zero direction");
    }
    int stored_vertex(int input_vertex) const {
        const int n = rs_.polygon().size();
        if (input_vertex < 0 || input_vertex >= n) throw std::out_of_range("prs: vertex index");
        return rs_.polygon().reversed() ? n - 1 - input_vertex : input_vertex;
    }
    FieldHit<FT> finish(const RayHit<FT>& r) const {
        const SimplePolygon& P = rs_.polygon();
        FieldHit<FT> h;
        h.kind = r.kind == RayHit<FT>::Edge ? Hit::Edge : Hit::Vertex;
        h.index = h.kind == Hit::Edge ? P.input_edge(r.feature) : P.input_index(r.feature);
        h.t_num = r.t_num;
        h.t_den = r.t_den;
        h.faces_visited = r.faces_visited;
        return h;
    }

    const RayShooter& rs_;
    MeshWalker<FT> walker_;
};

}  // namespace prs
