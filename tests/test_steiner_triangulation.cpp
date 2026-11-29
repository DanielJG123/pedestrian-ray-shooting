// Geodesic decomposition and Steiner triangulation: the geodesic triangles partition P,
// and the Steiner mesh passes the exact certificate in Mesh::finalize, for both weight
// schemes.
#include "check.hpp"

#include <cstdint>
#include <functional>
#include <limits>
#include "prs/ray_shooter.hpp"
#include "prs/weights.hpp"

using namespace prs;
using prs_test::check;

// Issue #11 review: the public function keeps a single reference overload, so taking its
// address (as an existing client might) remains unambiguous; this fails to compile when
// the overload set is ambiguous.
auto weight_builder = &prs::hershberger_suri_weights;

int main() {
    long faces = 0, flats = 0, steiner = 0;
    for (const auto& [name, ring] : prs_test::corpus(300, 25)) {
        auto P = prs_test::polygon_or_null(ring);
        if (!P) continue;
        try {
            const Triangulation T = triangulate(*P);
            const GeodesicOracle G(*P, T);
            const GeodesicDecomposition D = build_geodesic_decomposition(*P, G);
            Rational area = 0;
            for (const auto& t : D.triangle) {
                if (t.empty) continue;
                std::vector<int> b;
                for (int k = 0; k < 3; ++k)
                    for (size_t i = 0; i + 1 < t.chain[k].size(); ++i) b.push_back(t.chain[k][i]);
                for (size_t i = 0; i < b.size(); ++i) {
                    const Point& p = P->vertex(b[i]);
                    const Point& q = P->vertex(b[(i + 1) % b.size()]);
                    area += p.x * q.y - p.y * q.x;
                }
            }
            check(area == P->twice_area(), name + ": geodesic triangles partition the polygon");
            const SteinerTriangulation U = build_steiner_triangulation(*P, D, uniform_weights(D));
            const ChainWeights W = hershberger_suri_weights(*P, D, U.mesh, true);
            const SteinerTriangulation S = build_steiner_triangulation(*P, D, W);
            check(true, name + ": certificates");
            faces += static_cast<long>(S.mesh.face.size());
            steiner += static_cast<long>(S.mesh.point.size()) - P->size();
            for (char f : S.mesh.flat) flats += f;
            // O(n) size: Steiner points and faces are linear in n.
            check(S.mesh.face.size() <= 20u * static_cast<size_t>(P->size()), name + ": linear size");
        } catch (const std::exception& e) {
            check(false, name + ": " + e.what());
        }
    }
    std::cout << "faces " << faces << ", flat " << flats << ", Steiner points " << steiner << "\n";
    // Review (issue #3): a six-vertex polygon squeezed by 2^78 and 2^192 needed more than the
    // old fixed 80 halvings to place its Steiner points.
    for (int k : {78, 192}) {
        std::vector<Point> ring{{-5, -4}, {1, -1}, {3, -1}, {-4, 8}, {-6, 5}, {-3, 0}};
        const mpz_class denom = mpz_class(1) << k;
        for (auto& p : ring) p = Point(p.x / Rational(denom), p.y);
        try {
            const RayShooter r(ring);
            check(r.shoot_from_vertex(0, Point(1, 0)).t >= 0, "squeezed polygon: a ray");
        } catch (const std::exception& e) {
            check(false, "squeezed polygon (2^" + std::to_string(k) + "): " + e.what());
        }
    }
    // Review (issue #3): the halving cap is computed in 64 bits. 80 + 8 B overflowed a 32-bit
    // long (MinGW) from B = 2^28, a numerator of 32 MiB; that polygon is too large to build
    // here, so the cap itself is checked, and that it saturates below GMP's largest shift.
    {
        using prs::detail::halving_cap;
        check(halving_cap(0) == 80 && halving_cap(100) == 880, "halving cap: 80 + 8 B");
        check(halving_cap(std::uint64_t{1} << 28) == 80 + (std::uint64_t{1} << 31), "halving cap at B = 2^28: no overflow");
        const std::uint64_t most = std::uint64_t{std::numeric_limits<mp_bitcnt_t>::max()} - 1;
        check(halving_cap(std::numeric_limits<std::uint64_t>::max()) == most, "halving cap saturates");
        check(halving_cap((most - 80) / 8) <= most && halving_cap((most - 80) / 8 + 1) == most, "halving cap at the saturation edge");
    }
    // Review (issue #3): the certificate compares the mesh's polygon points with P's vertices.
    {
        const SimplePolygon p(std::vector<Point>{{0, 0}, {2, 0}, {0, 2}});
        Mesh m;
        for (const auto& q : p.vertices()) m.add_point(Point(q.x + 10, q.y));
        m.add_face(0, 1, 2);
        bool threw = false;
        try {
            m.finalize(p);
        } catch (const std::exception&) {
            threw = true;
        }
        check(threw, "the certificate rejects a translated copy of the polygon");
    }
    // Review (issue #3): the weighting pass on the ring whose first tangent on one side is
    // outside P (an admissible one exists); the build and a ray are checked.
    {
        Options o;
        o.tangents_at_all_levels = true;
        try {
            const RayShooter r(std::vector<Point>{{2, 2}, {-1, 7}, {-5, 8}, {-4, 1}, {-4, -5}, {-1, -4}, {1, -5}, {9, -3}, {8, 1}}, o);
            // 46 before the retry existed, 47 with it (review follow-up).
            check(r.weight_stats().tangents_admitted == 47, "tangent ring: the retried tangent is admitted");
            check(r.segment_inside(Point(-4, -5), Point(2, 2)) == r.segment_inside(Point(2, 2), Point(-4, -5)),
                  "tangent ring: segment symmetry");
            check(r.mesh_builds() == 2, "tangent ring: the bootstrap mesh runs when tangents are needed");
        } catch (const std::exception& e) {
            check(false, std::string("tangent ring: ") + e.what());
        }
    }
    // Review follow-up: the certificate rejects a mesh with a disconnected (flat torus) component.
    {
        const SimplePolygon p(std::vector<Point>{{0, 0}, {2, 0}, {0, 2}});
        Mesh m;
        for (const auto& q : p.vertices()) m.add_point(q);
        m.add_face(0, 1, 2);
        for (int x = 10; x < 19; ++x) m.add_point(Point(x, 0));
        auto v = [](int x, int y) { return 3 + (x % 3) * 3 + y % 3; };
        for (int x = 0; x < 3; ++x)
            for (int y = 0; y < 3; ++y) {
                m.add_face(v(x, y), v(x + 1, y), v(x + 1, y + 1));
                m.add_face(v(x, y), v(x + 1, y + 1), v(x, y + 1));
            }
        bool threw = false;
        try {
            m.finalize(p);
        } catch (const std::exception&) {
            threw = true;
        }
        check(threw, "the certificate rejects a disconnected component");
    }
    // Review follow-up: the tangent retry recovers the admissible pair. On the review's ring,
    // chains [6, 0] and [4, 5, 6], side -1: the first supporting pair (6, 4) leaves P, and the
    // retry finds (0, 6).
    {
        const std::vector<Point> ring{{2, 2}, {-1, 7}, {-5, 8}, {-4, 1}, {-4, -5}, {-1, -4}, {1, -5}, {9, -3}, {8, 1}};
        const SimplePolygon P(ring);
        const RayShooter rs(ring);
        const std::vector<int> A{6, 0}, B{4, 5, 6};
        int ia = -1, ib = -1;
        const bool first = detail::outer_tangent(P, A, B, -1, ia, ib);
        check(first && A[ia] == 6 && B[ib] == 4, "tangent ring: the first supporting pair is (6, 4)");
        const std::function<bool(int, int)> admissible = [&](int x, int y) { return rs.segment_inside(P.vertex(A[x]), P.vertex(B[y])); };
        check(!admissible(ia, ib), "tangent ring: (6, 4) is not admissible");
        const bool again = detail::outer_tangent(P, A, B, -1, ia, ib, &admissible);
        check(again && A[ia] == 0 && B[ib] == 6, "tangent ring: the retry finds the admissible pair (0, 6)");
    }
    // Review follow-up: the retry has no size cutoff (65 x 65 chains on a convex parabola ring).
    {
        std::vector<Point> ring;
        for (int i = 0; i <= 129; ++i) ring.emplace_back(i, i * i);
        const SimplePolygon P(ring);
        std::vector<int> A, B;
        for (int i = 0; i <= 64; ++i) A.push_back(i);
        for (int i = 65; i <= 129; ++i) B.push_back(i);
        const std::function<bool(int, int)> only = [&](int x, int y) { return A[x] == 64 && B[y] == 65; };
        int ia = -1, ib = -1;
        const bool ok = detail::outer_tangent(P, A, B, +1, ia, ib, &only);
        check(ok && A[ia] == 64 && B[ib] == 65, "large chains: the retry tries every pair");
    }
    // Issue #16: the retry's supporting pairs, from the convex hull, equal the exhaustive
    // enumeration (pairs and order), on both sides: random vertex sets of random polygons,
    // overlapping (shared vertices), single points, and grid polygons with many collinear
    // vertices, including sets that are all collinear.
    {
        std::mt19937_64 g(16);
        long sets = 0, pairs = 0, collinear_sets = 0;
        auto compare = [&](const SimplePolygon& P, const std::vector<int>& A, const std::vector<int>& B, const std::string& what) {
            for (int side : {-1, +1}) {
                const auto fast = detail::supporting_pairs(P, A, B, side);
                const auto ref = detail::supporting_pairs_exhaustive(P, A, B, side);
                check(fast == ref, what + ": supporting pairs differ from the exhaustive ones, side " + std::to_string(side));
                pairs += static_cast<long>(ref.size());
            }
            ++sets;
        };
        std::vector<std::pair<std::string, prs_test::Ring>> rings;
        for (unsigned seed = 1; seed <= 6; ++seed) {
            rings.emplace_back("star " + std::to_string(seed), prs_test::star(24, seed));
            rings.emplace_back("lattice " + std::to_string(seed), prs_test::lattice(40, seed, 6));
            rings.emplace_back("histogram " + std::to_string(seed), prs_test::histogram(12, seed));
        }
        for (const auto& [name, ring] : rings) {
            auto P = prs_test::polygon_or_null(ring);
            if (!P) continue;
            const int n = P->size();
            std::uniform_int_distribution<int> vertex(0, n - 1), size(1, std::min(n, 9));
            auto pick = [&] {
                std::vector<int> v;
                for (int k = size(g); k-- > 0;) v.push_back(vertex(g));
                return v;
            };
            for (int trial = 0; trial < 60; ++trial) compare(*P, pick(), pick(), name);
            // All collinear: vertices on one line, split between the chains (one shared).
            for (int i = 0; i < n; ++i)
                for (int j = i + 1; j < n; ++j) {
                    std::vector<int> line;
                    for (int w = 0; w < n; ++w)
                        if (orient(P->vertex(i), P->vertex(j), P->vertex(w)) == 0) line.push_back(w);
                    if (line.size() < 3 || line[0] != i || line[1] != j) continue;  // each line once
                    const std::vector<int> A(line.begin(), line.begin() + static_cast<long>(line.size() / 2 + 1));
                    const std::vector<int> B(line.begin() + static_cast<long>(line.size() / 2), line.end());
                    compare(*P, A, B, name + " (collinear)");
                    ++collinear_sets;
                }
        }
        std::cout << "supporting pairs: " << sets << " sets (" << collinear_sets << " all collinear), " << pairs << " pairs\n";
        check(collinear_sets > 0, "supporting pairs: some all-collinear sets were tested");
    }
    // Review of #26: the retry generates candidates lazily and stops at the first accepted
    // pair. A zigzag polygon has its even vertices on one line (y = 0) and the odd ones above.
    {
        const int teeth = 600;
        std::vector<Point> ring;
        for (int i = 0; i <= 2 * teeth; ++i) ring.emplace_back(i, i % 2);
        ring.emplace_back(2 * teeth, -1);
        ring.emplace_back(0, -1);
        const SimplePolygon P(ring);
        // Stored index of the vertex at (x, y) (the ring is clockwise, so it is stored reversed).
        auto at = [&](int x, int y) {
            for (int i = 0; i < P.size(); ++i)
                if (P.vertex(i) == Point(x, y)) return i;
            throw std::logic_error("no such vertex");
        };
        std::vector<int> A, B;
        for (int i = 0; i < 256; ++i) A.push_back(at(2 * i, 0)), B.push_back(at(512 + 2 * i, 0));  // disjoint, all collinear
        for (int side : {-1, +1}) {
            long calls = 0;
            int ia = -1, ib = -1;
            const std::function<bool(int, int)> first = [&](int, int) { return ++calls, true; };
            check(detail::outer_tangent(P, A, B, side, ia, ib, &first) && calls == 1 && ia == 0 && ib == 0,
                  "collinear retry stops at the first accepted pair, side " + std::to_string(side));
        }
        // Not collinear: one B vertex above the line's right end. Side -1 has no horizontal
        // pair (every B point is right of every A point), so only the sloping edge's pairs
        // reach the callback; side +1 accepts its first pair at once.
        B.push_back(at(2 * 511 + 1, 1));
        for (int side : {-1, +1}) {
            long calls = 0;
            int ia = -1, ib = -1;
            const std::function<bool(int, int)> first = [&](int, int) { return ++calls, true; };
            check(detail::outer_tangent(P, A, B, side, ia, ib, &first) && calls == 1,
                  "retry stops at the first accepted pair (one point off the line), side " + std::to_string(side));
        }
        // The same shapes, smaller, against the exhaustive enumeration.
        std::vector<int> a, b;
        for (int i = 0; i < 64; ++i) a.push_back(at(2 * i, 0)), b.push_back(at(128 + 2 * i, 0));
        for (bool above : {false, true}) {
            if (above) b.push_back(at(2 * 127 + 1, 1));
            for (int side : {-1, +1})
                check(detail::supporting_pairs(P, a, b, side) == detail::supporting_pairs_exhaustive(P, a, b, side),
                      std::string("zigzag supporting pairs") + (above ? " (one above)" : "") + ", side " + std::to_string(side));
        }
    }
    // Issue #11: paper weights that need no tangent queries must not pay for a bootstrap
    // uniform mesh. mesh_builds() counts the Steiner meshes built: 1 when the bootstrap is
    // skipped, 2 when it runs.
    check(detail::tangent_top_levels(3, false) == 0, "issue #11: top levels (n=3)");
    check(detail::tangent_top_levels(4, false) == 0, "issue #11: top levels (n=4)");
    check(detail::tangent_top_levels(128, false) == 1, "issue #11: top levels (n=128)");
    check(detail::tangent_top_levels(256, false) == 2, "issue #11: top levels (n=256)");
    check(detail::tangent_top_levels(4, true) == (1 << 30), "issue #11: top levels (all levels)");
    {
        // top_levels == 0: the final mesh is the uniform mesh, built once (the old path built two).
        const std::vector<Point> ring{{0, 0}, {4, 0}, {4, 3}, {0, 3}};
        Options up;
        up.weights = Options::Weights::Uniform;
        const RayShooter paper(ring);
        const RayShooter uniform(ring, up);
        check(paper.mesh_builds() == 1, "issue #11: top 0 builds one mesh");
        check(uniform.mesh_builds() == 1, "issue #11: the uniform option builds one mesh");
        check(paper.mesh().face == uniform.mesh().face, "issue #11: top 0 build matches the uniform mesh");
        check(paper.mesh().point == uniform.mesh().point, "issue #11: top 0 Steiner points match");
    }
    {
        // top_levels == 1: only the root gets bay weights and no tangent queries run; the
        // single build equals a direct build with the paper weights and no first pass.
        try {
            const RayShooter r(prs_test::star(128, 7));
            check(r.weight_stats().top_levels == 1, "issue #11: a 128-gon has top_levels 1");
            check(r.mesh_builds() == 1, "issue #11: top 1 builds one mesh");
            const ChainWeights w = detail::hershberger_suri_weights_nullable(r.polygon(), r.decomposition(), nullptr, false);
            const SteinerTriangulation S = build_steiner_triangulation(r.polygon(), r.decomposition(), w);
            check(S.mesh.face == r.mesh().face, "issue #11: top 1 mesh matches the direct bay-weighted build");
            check(S.mesh.point == r.mesh().point, "issue #11: top 1 Steiner points match");
        } catch (const std::exception& e) {
            check(false, std::string("issue #11 top 1: ") + e.what());
        }
    }
    return prs_test::report("test_steiner_triangulation");
}
