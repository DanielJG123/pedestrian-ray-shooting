#include "prs/ray_shooter.hpp"
#include "polygons.hpp"

#include <chrono>
#include <iostream>
#include <random>
#include <vector>

int main() {
    using Clock = std::chrono::steady_clock;
    using Nanoseconds = std::chrono::nanoseconds;
    std::cout << "fixture,vertices,build_ns,query_ns,queries,faces_visited\n";
    const std::vector<std::pair<const char*, prs_test::Ring>> cases{
        {"convex", prs_test::convex(64, 4000)},
        {"concave", prs_test::star(64, 1000, 0.25)},
        {"rectilinear", {{1,0},{2,0},{2,1},{3,1},{3,2},{2,2},
                         {2,3},{1,3},{1,2},{0,2},{0,1},{1,1}}}
    };
    for (const auto& [name, ring] : cases) {
        const auto start = Clock::now();
        const prs::RayShooter shooter(ring);
        const auto build = std::chrono::duration_cast<Nanoseconds>(Clock::now() - start).count();
        const auto& polygon = shooter.polygon();
        std::vector<std::pair<int, prs::Point>> rays;
        std::mt19937_64 random(27);
        for (int i = 0; i < 2048; ++i) {
            const int u = static_cast<int>(random() % polygon.size());
            int v = static_cast<int>(random() % polygon.size());
            if (u == v) v = polygon.next(u);
            const auto& a = polygon.vertex(u);
            const auto& b = polygon.vertex(v);
            rays.emplace_back(polygon.input_index(u), prs::Point(b.x - a.x, b.y - a.y));
        }
        long visits = 0;
        const auto query_start = Clock::now();
        for (const auto& [vertex, direction] : rays)
            visits += shooter.shoot_from_vertex(vertex, direction).faces_visited;
        const auto query = std::chrono::duration_cast<Nanoseconds>(Clock::now() - query_start).count();
        std::cout << name << ',' << polygon.size() << ',' << build << ',' << query << ','
                  << rays.size() << ',' << visits << '\n';
    }
}
