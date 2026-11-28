// Hand-checked cases for the closed-polygon semantics: rays along edges, grazing reflex
// vertices, stopping at convex vertices, starting on the boundary, and the reported
// feature in the caller's numbering.
#include "check.hpp"
#include "prs/ray_shooter.hpp"

using namespace prs;
using prs_test::check;

int main() {
    // Rectangle 4 x 3, counterclockwise.
    RayShooter rect(prs_test::Ring{{0, 0}, {4, 0}, {4, 3}, {0, 3}});
    {
        const Hit h = rect.shoot(Point(1, 1), Point(1, 0));
        check(h.kind == Hit::Edge && h.index == 1 && h.t == 3 && h.foot == Point(4, 1), "interior ray to edge 1");
    }
    {
        const Hit h = rect.shoot(Point(1, 1), Point(3, 2));  // aims at the corner (4,3)
        check(h.kind == Hit::Vertex && h.index == 2 && h.t == 1, "ray into a convex corner stops there");
    }
    {
        const Hit h = rect.shoot(Point(1, 0), Point(1, 0));  // along the bottom edge
        check(h.kind == Hit::Vertex && h.index == 1 && h.t == 3, "ray along an edge stops at the convex corner");
    }
    {
        const Hit h = rect.shoot(Point(1, 0), Point(0, -1));  // out of the polygon at once
        check(h.t == 0 && h.kind == Hit::Edge && h.index == 0, "outward ray from an edge point");
    }
    {
        const Hit h = rect.shoot(Point(0, 0), Point(1, 1));
        check(h.kind == Hit::Edge && h.index == 2 && h.t == 3, "ray from a corner along the diagonal direction");
    }
    {
        const Hit h = rect.shoot_from_vertex(0, Point(-1, 1));
        check(h.t == 0 && h.kind == Hit::Vertex && h.index == 0, "outward ray from a corner");
    }
    check(rect.segment_inside(Point(0, 0), Point(4, 3)), "diagonal inside");
    check(!rect.segment_inside(Point(0, 0), Point(5, 3)), "segment leaving the polygon");
    // L-shape: the reflex vertex (1,1) is grazed by rays passing through it.
    RayShooter L(prs_test::Ring{{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 3}, {0, 3}});
    {
        const Hit h = L.shoot(Point(Rational(1, 2), 2), Point(1, -2));  // through (1,1), on to (2,-1)? stops at y=0
        check(h.kind == Hit::Edge && h.index == 0 && h.t == 1, "ray grazes the reflex vertex and continues");
    }
    {
        const Hit h = L.shoot(Point(0, 1), Point(1, 0));  // along y=1, through the reflex vertex, along edge 2
        check(h.kind == Hit::Vertex && h.index == 2 && h.t == 4, "ray along a line through a reflex vertex and an edge");
    }
    {
        const Hit h = L.shoot(Point(Rational(1, 2), 3), Point(1, -1));  // from the top edge, hits (1,1)? no: (1.5, 2) outside
        check(h.kind == Hit::Edge && h.index == 3 && h.t == Rational(1, 2), "ray leaving through the reflex notch");
    }
    {
        const Hit h = L.shoot(Point(2, 1), Point(-1, 0));  // on edge 2, toward the reflex vertex and beyond
        check(h.kind == Hit::Edge && h.index == 5 && h.t == 2, "ray along an edge past the reflex vertex");
    }
    // Clockwise input: indices refer to the caller's ring.
    RayShooter cw(prs_test::Ring{{0, 0}, {0, 3}, {4, 3}, {4, 0}});
    {
        const Hit h = cw.shoot(Point(1, 1), Point(1, 0));  // hits x = 4: input edge 2 joins (4,3) and (4,0)
        check(h.kind == Hit::Edge && h.index == 2 && h.t == 3, "clockwise input edge index");
        const Hit v = cw.shoot(Point(1, 1), Point(3, 2));  // corner (4,3) is input vertex 2
        check(v.kind == Hit::Vertex && v.index == 2, "clockwise input vertex index");
    }
    bool threw = false;
    try {
        rect.shoot(Point(5, 1), Point(1, 0));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    check(threw, "source outside rejected");
    threw = false;
    try {
        rect.shoot(Point(1, 1), Point(0, 0));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    check(threw, "zero direction rejected");
    // Review (issue #3): an outside endpoint gives false in either order, without throwing.
    {
        bool a = true, b = true, ok = true;
        try {
            a = rect.segment_inside(Point(-1, 1), Point(1, 1));
            b = rect.segment_inside(Point(1, 1), Point(-1, 1));
        } catch (const std::exception&) {
            ok = false;
        }
        check(ok && !a && !b, "segment_inside with an outside first endpoint");
        check(!rect.segment_inside(Point(-1, 1), Point(-1, 1)), "segment_inside of an outside point");
    }
    // Review (issue #3): a walk starting along an edge counts that edge.
    {
        const RayShooter sq(prs_test::Ring{{0, 0}, {4, 0}, {4, 3}, {0, 3}});
        const Hit h = sq.shoot(Point(4, 1), Point(0, 1));
        check(h.t == 2 && h.faces_visited >= 1, "a walk along an edge counts it");
    }
    return prs_test::report("test_semantics");
}
