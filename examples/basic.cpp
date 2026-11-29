// A runnable example (issue #32): rays in an L-shaped room - a ray from an interior point,
// a ray from a polygon vertex, and segments that stay inside or cross the notch. The exact
// results are printed; approximate coordinates are written to ray_shooting_plot.txt (override
// the path with argv[1]) for examples/plot_basic.py. See README.md for the expected output
// and the build instructions.
#include "prs/ray_shooter.hpp"

#include <fstream>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    // Any orientation; coordinates are converted to exact rationals.
    prs::RayShooter room({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 3}, {0, 3}});

    // 1. A ray from an interior point, heading down and to the right: it grazes the reflex
    // corner (1, 1) and continues to the floor. The hit reports the exact parameter t with
    // foot = source + t*direction, the boundary feature it leaves through (input edge 0),
    // and the walk length.
    const prs::Point p0(prs::Rational(1, 2), 2);
    const prs::Hit interior = room.shoot(p0, prs::Point(1, -2));
    std::cout << "interior ray: t = " << interior.t << ", foot = (" << interior.foot.x << ", "
              << interior.foot.y << "), " << (interior.kind == prs::Hit::Edge ? "edge " : "vertex ")
              << interior.index << ", " << interior.faces_visited << " walk steps\n";

    // 2. A ray from input vertex 2, (4, 1), toward the reflex corner: it runs along the top
    // of the bottom strip, passes the reflex corner (1, 1), and stops on the left wall.
    const prs::Hit vertex = room.shoot_from_vertex(2, prs::Point(-1, 0));
    std::cout << "vertex ray: t = " << vertex.t << ", foot = (" << vertex.foot.x << ", "
              << vertex.foot.y << "), " << (vertex.kind == prs::Hit::Edge ? "edge " : "vertex ")
              << vertex.index << ", " << vertex.faces_visited << " walk steps\n";

    // 3. Segments: the first stays in the room; the second leaves through the notch (the
    // missing 3x2 block at the top right) and is reported as not inside, in either order.
    const prs::Point a(prs::Rational(1, 2), prs::Rational(1, 2));
    const prs::Point inside_end(prs::Rational(7, 2), prs::Rational(1, 2));
    const prs::Point notch_end(prs::Rational(7, 2), prs::Rational(5, 2));
    const bool inside = room.segment_inside(a, inside_end);
    const bool crossing = room.segment_inside(a, notch_end);
    std::cout << "segment (0.5, 0.5)-(3.5, 0.5): " << (inside ? "inside" : "not inside") << "\n";
    std::cout << "segment (0.5, 0.5)-(3.5, 2.5): " << (crossing ? "inside" : "not inside")
              << " (crosses the notch)\n";

    // Plot data for examples/plot_basic.py: approximate coordinates only, so the figure is
    // for display, not for checking.
    const std::string plot_path = argc > 1 ? argv[1] : "ray_shooting_plot.txt";
    std::ofstream f(plot_path);
    const prs::SimplePolygon& P = room.polygon();
    for (int i = 0; i < P.size(); ++i)
        f << "polygon " << P.vertex(i).x.get_d() << " " << P.vertex(i).y.get_d() << "\n";
    f << "ray " << p0.x.get_d() << " " << p0.y.get_d() << " " << interior.foot.x.get_d() << " "
      << interior.foot.y.get_d() << "\n";
    const prs::Point& v2 = P.vertex(2);
    f << "ray " << v2.x.get_d() << " " << v2.y.get_d() << " " << vertex.foot.x.get_d() << " "
      << vertex.foot.y.get_d() << "\n";
    f << "segment " << a.x.get_d() << " " << a.y.get_d() << " " << inside_end.x.get_d() << " "
      << inside_end.y.get_d() << " " << (inside ? 1 : 0) << "\n";
    f << "segment " << a.x.get_d() << " " << a.y.get_d() << " " << notch_end.x.get_d() << " "
      << notch_end.y.get_d() << " " << (crossing ? 1 : 0) << "\n";
    // A failed export fails the run: check the stream after writing and closing it.
    f.close();
    if (!f) {
        std::cerr << "example_basic: could not write " << plot_path << "\n";
        return 1;
    }
    std::cout << "wrote " << plot_path << " for examples/plot_basic.py\n";
}
