#include "prs/ray_shooter.hpp"
#include "prs/visibility.hpp"
#include "polygons.hpp"

#include <chrono>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <string_view>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using Nanoseconds = std::chrono::nanoseconds;

void benchmark_rays() {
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
        std::cout << "ray," << name << ',' << polygon.size() << ',' << build << ',' << query << ','
                  << rays.size() << ',' << visits << ",,,\n";
    }
}

// FNV-1a over comma-separated fields. Each field uses an unambiguous ASCII form.
void hash_field(std::uint64_t& hash, std::string_view field) {
    constexpr std::uint64_t prime = 1099511628211ULL;
    for (unsigned char byte : field)
        hash = (hash ^ byte) * prime;
    hash = (hash ^ ',') * prime;
}

void benchmark_visibility() {
    const std::vector<std::pair<const char*, prs_test::Ring>> cases{
        {"aligned-comb", prs_test::aligned_comb(32)},
        {"aligned-comb", prs_test::aligned_comb(64)},
        {"histogram", prs_test::histogram(64, 5432)},
        {"star", prs_test::star(128, 1000, 0.25)},
        {"convex", prs_test::convex(64, 4000)}
    };
    for (const auto& [name, ring] : cases) {
        const auto start = Clock::now();
        const prs::SimplePolygon polygon(ring);
        const auto build = std::chrono::duration_cast<Nanoseconds>(Clock::now() - start).count();
        std::vector<prs::VisibilityPolygon> views;
        views.reserve(polygon.size());
        const auto query_start = Clock::now();
        for (int z = 0; z < polygon.size(); ++z)
            views.push_back(prs::visibility_from_vertex(polygon, z, prs::VisibilityMode::Auto));
        const auto query = std::chrono::duration_cast<Nanoseconds>(Clock::now() - query_start).count();

        // Validate the computed chains separately from timing the queries.
        std::size_t chain_points = 0, hidden_points = 0;
        std::uint64_t checksum = 14695981039346656037ULL;
        for (const auto& view : views) {
            chain_points += view.chain.size();
            hash_field(checksum, std::to_string(view.viewpoint));
            hash_field(checksum, std::to_string(view.chain.size()));
            for (const auto& point : view.chain) {
                hidden_points += point.hidden;
                hash_field(checksum, point.p.x.get_str());
                hash_field(checksum, point.p.y.get_str());
                hash_field(checksum, std::to_string(point.vertex));
                hash_field(checksum, std::to_string(point.edge));
                hash_field(checksum, point.hidden ? "1" : "0");
            }
        }
        std::cout << "visibility," << name << ',' << polygon.size() << ',' << build << ',' << query << ','
                  << views.size() << ",," << chain_points << ',' << hidden_points << ',' << checksum << '\n';
    }
}

}  // namespace

int main() {
    std::cout << "workload,fixture,vertices,build_ns,query_ns,queries,faces_visited,"
                 "chain_points,hidden_points,chain_checksum\n";
    benchmark_rays();
    benchmark_visibility();
}
