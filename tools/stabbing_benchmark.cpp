// Measures how many triangles a ray crosses before leaving the polygon, for the plain
// triangulation (no Steiner points), the Steiner triangulation with uniform boomerang
// trees, and the Steiner triangulation with Hershberger and Suri's weights.
//
//   stabbing_benchmark [max_n] [rays] > results.csv
//
// Rays start at polygon vertices (no point location involved) and aim at other random
// vertices, so many of them cross the whole polygon (in a convex polygon, all of them). For combs one extra ray runs along
// the base corridor under all the teeth, the worst case for an ordinary triangulation.
#include "prs/ray_shooter.hpp"
#include "../tests/polygons.hpp"

#include <chrono>
#include <iostream>
#include <random>
#include <string>

using namespace prs;

namespace {

Mesh mesh_of(const SimplePolygon& P, const Triangulation& T) {
    Mesh M;
    for (int i = 0; i < P.size(); ++i) M.add_point(P.vertex(i));
    for (const auto& t : T.tri) M.add_face(t[0], t[1], t[2]);
    M.finalize(P);
    return M;
}

struct Stats {
    double mean = 0;
    long max = 0;
};

Stats walk_stats(const Mesh& M, const SimplePolygon& P, const std::vector<std::pair<int, Point>>& rays) {
    MeshWalker<Rational> W(M);
    Stats s;
    for (const auto& [v, d] : rays) {
        const auto h = W.from_vertex(v, P.vertex(v).x, P.vertex(v).y, d.x, d.y);
        s.mean += static_cast<double>(h.faces_visited);
        s.max = std::max(s.max, h.faces_visited);
    }
    s.mean /= static_cast<double>(rays.size());
    return s;
}

}  // namespace

int main(int argc, char** argv) {
    const int max_n = argc > 1 ? std::stoi(argv[1]) : 2048;
    const int nrays = argc > 2 ? std::stoi(argv[2]) : 400;
    std::cout << "family,n,steiner_points,faces,build_s,plain_mean,plain_max,uniform_mean,uniform_max,paper_mean,"
                 "paper_max,tangents_admitted\n";
    for (const std::string family : {"convex", "star", "comb", "spiral"}) {
        for (int target = 32; target <= max_n; target *= 2) {
            prs_test::Ring ring;
            if (family == "convex") ring = prs_test::convex(target, 4000u + target);
            else if (family == "star") ring = prs_test::star(target, 1000u + target, 0.05);
            else if (family == "comb") ring = prs_test::comb(std::max(1, (target - 2) / 4), 2000u + target);
            else ring = prs_test::spiral(std::max(2, target / 2 - 1), 3000u + target);
            const auto t0 = std::chrono::steady_clock::now();
            Options paper;
            RayShooter rs(ring, paper);
            const double build = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            Options uni;
            uni.weights = Options::Weights::Uniform;
            RayShooter ru(ring, uni);
            const SimplePolygon& P = rs.polygon();
            const Triangulation T = triangulate(P);
            const Mesh plain = mesh_of(P, T);
            std::mt19937_64 g(target);
                        std::vector<std::pair<int, Point>> rays;
            for (int k = 0; k < nrays; ++k) {
                const int v = static_cast<int>(g() % P.size());
                int w = static_cast<int>(g() % P.size());
                if (w == v) w = P.next(v);
                rays.emplace_back(v, Point(P.vertex(w).x - P.vertex(v).x, P.vertex(w).y - P.vertex(v).y));
            }
            if (family == "comb") {  // from the base's lower-left corner, just above the base edge
                const int v = P.reversed() ? P.size() - 1 : 0;
                const Point& a = P.vertex(v);
                const Point& b = P.vertex(P.next(v));
                rays.emplace_back(v, Point(b.x - a.x, b.y - a.y + Rational(1, 2)));
            }
            const Stats a = walk_stats(plain, P, rays), b = walk_stats(ru.mesh(), P, rays),
                        c = walk_stats(rs.mesh(), P, rays);
            std::cout << family << ',' << P.size() << ',' << rs.mesh().point.size() - P.size() << ','
                      << rs.mesh().face.size() << ',' << build << ',' << a.mean << ',' << a.max << ',' << b.mean
                      << ',' << b.max << ',' << c.mean << ',' << c.max << ','
                      << rs.weight_stats().tangents_admitted << std::endl;
        }
    }
}
