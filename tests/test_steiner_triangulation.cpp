// Geodesic decomposition and Steiner triangulation: the geodesic triangles partition P,
// and the Steiner mesh passes the exact certificate in Mesh::finalize, for both weight
// schemes.
#include "check.hpp"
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
    return prs_test::report("test_steiner_triangulation");
}
