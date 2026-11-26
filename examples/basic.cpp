// Minimal use of the library: shoot rays in an L-shaped room.
#include "prs/ray_shooter.hpp"

#include <iostream>

int main() {
    // Any orientation; coordinates are converted to exact rationals.
    prs::RayShooter room({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 3}, {0, 3}});

    // A ray from (0.5, 2) heading down and to the right grazes the reflex corner (1, 1)
    // and continues to the floor.
    const prs::Hit h = room.shoot(prs::Point(prs::Rational(1, 2), 2), prs::Point(1, -2));
    std::cout << "t = " << h.t << ", foot = (" << h.foot.x << ", " << h.foot.y << "), "
              << (h.kind == prs::Hit::Edge ? "edge " : "vertex ") << h.index << ", " << h.faces_visited
              << " triangles crossed\n";

    // Visibility test: is the segment from (0.5, 0.5) to (3.5, 0.5) inside the room?
    std::cout << std::boolalpha
              << room.segment_inside(prs::Point(prs::Rational(1, 2), prs::Rational(1, 2)),
                                     prs::Point(prs::Rational(7, 2), prs::Rational(1, 2)))
              << "\n";
}
