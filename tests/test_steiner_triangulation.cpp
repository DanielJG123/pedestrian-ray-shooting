// Geodesic decomposition and Steiner triangulation: the geodesic triangles partition P,
// and the Steiner mesh passes the exact certificate in Mesh::finalize, for both weight
// schemes.
#include "check.hpp"
#include "prs/ray_shooter.hpp"
#include "prs/weights.hpp"

using namespace prs;
using prs_test::check;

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
            check(r.weight_stats().tangents_admitted > 0, "tangent ring: some tangent admitted");
            check(r.segment_inside(Point(-4, -5), Point(2, 2)) == r.segment_inside(Point(2, 2), Point(-4, -5)),
                  "tangent ring: segment symmetry");
        } catch (const std::exception& e) {
            check(false, std::string("tangent ring: ") + e.what());
        }
    }
    return prs_test::report("test_steiner_triangulation");
}
