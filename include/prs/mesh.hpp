// Triangle mesh with half-edges, allowing the zero-area ("conceptual") triangles of
// Hershberger and Suri, Section 3, and an exact certificate that the mesh is a
// triangulation of the polygon.
#pragma once

#include "polygon.hpp"
#include "triangulation.hpp"  // AngleFrom

#include <array>
#include <map>
#include <string>
#include <vector>

namespace prs {

class Mesh {
   public:
    static constexpr int none = -1;

    // Vertices 0..n-1 are the polygon's (counterclockwise order); later ones are Steiner points.
    std::vector<Point> point;
    // Faces as vertex triples. A proper face is counterclockwise. A flat face has three
    // collinear vertices with the middle one strictly between the others; its "long"
    // edge joins the two outer vertices.
    std::vector<std::array<int, 3>> face;
    std::vector<char> flat;
    // Half-edge h = 3 f + k runs from face[f][k] to face[f][(k+1)%3]; twin[h] is the
    // opposite half-edge or `none` on the polygon boundary.
    std::vector<int> twin;
    // Counterclockwise fan of every vertex: outgoing half-edges in angular order. For a
    // boundary vertex the fan starts with the polygon edge leaving it and ends with the
    // reverse direction of the polygon edge entering it, stored as that edge's half-edge
    // with `fan_closing` set.
    std::vector<std::vector<int>> fan;
    std::vector<int> fan_closing;  // per vertex: incoming boundary half-edge, or none for interior vertices
    int polygon_vertices = 0;

    int from(int h) const { return face[h / 3][h % 3]; }
    int to(int h) const { return face[h / 3][(h % 3 + 1) % 3]; }
    int next(int h) const { return 3 * (h / 3) + (h % 3 + 1) % 3; }
    int prev(int h) const { return 3 * (h / 3) + (h % 3 + 2) % 3; }

    int add_point(Point p) {
        point.push_back(std::move(p));
        return static_cast<int>(point.size()) - 1;
    }
    void add_face(int a, int b, int c) {
        face.push_back({a, b, c});
        flat.push_back(orient(point[a], point[b], point[c]) == 0);
    }

    // Links twins and fans and checks, exactly, that the faces triangulate the polygon:
    // every proper face is counterclockwise, every flat face is a segment with an interior
    // middle vertex, every polygon edge appears once with the interior on its left and no
    // twin, every other edge appears once in each direction, every vertex link is a single
    // fan, V - E + F = 1, and the proper faces' areas sum to the polygon's area. A
    // counterclockwise simplicial disk whose boundary is the simple polygon then covers
    // each interior point exactly once (degree argument), so the mesh is a triangulation.
    void finalize(const SimplePolygon& P) {
        polygon_vertices = P.size();
        // The first n mesh points are P's vertices (review, issue #3: a translated copy passed).
        if (static_cast<int>(point.size()) < P.size()) fail("fewer mesh points than polygon vertices");
        for (int i = 0; i < P.size(); ++i)
            if (!(point[i] == P.vertex(i))) fail("mesh point " + std::to_string(i) + " is not the polygon's vertex");
        const int F = static_cast<int>(face.size());
        const int H = 3 * F;
        twin.assign(H, none);
        std::map<std::pair<int, int>, int> dir;
        for (int h = 0; h < H; ++h) {
            if (from(h) == to(h)) fail("face with a repeated vertex");
            if (!dir.emplace(std::make_pair(from(h), to(h)), h).second) fail("directed edge used twice");
        }
        const int n = P.size();
        for (int h = 0; h < H; ++h) {
            auto it = dir.find({to(h), from(h)});
            const bool boundary = from(h) < n && to(h) < n && to(h) == P.next(from(h));
            if (boundary) {
                if (it != dir.end()) fail("polygon edge has a twin");
            } else {
                if (it == dir.end()) fail("interior edge without twin");
                twin[h] = it->second;
            }
        }
        for (int i = 0; i < n; ++i)
            if (!dir.count({i, P.next(i)})) fail("polygon edge missing");
        Rational area2 = 0;
        for (int f = 0; f < F; ++f) {
            const auto& t = face[f];
            const Rational a = cross3(point[t[0]], point[t[1]], point[t[2]]);
            if (flat[f]) {
                int mids = 0;
                for (int k = 0; k < 3; ++k)
                    mids += strictly_between(point[t[(k + 1) % 3]], point[t[(k + 2) % 3]], point[t[k]]);
                if (mids != 1) fail("flat face is not a subdivided segment");
            } else {
                if (sgn(a) <= 0) fail("clockwise face");
                area2 += a;
            }
        }
        if (area2 != P.twice_area()) fail("face areas do not sum to the polygon area");
        // Fans: rotate counterclockwise with twin(prev(h)).
        const int V = static_cast<int>(point.size());
        std::vector<int> any_out(V, none);
        for (int h = 0; h < H; ++h) any_out[from(h)] = h;
        fan.assign(V, {});
        fan_closing.assign(V, none);
        size_t edges = dir.size();
        size_t boundary_edges = 0;
        for (int h = 0; h < H; ++h)
            if (twin[h] == none) ++boundary_edges;
        const size_t undirected = (edges + boundary_edges) / 2;
        std::vector<int> degree(V, 0);
        for (int h = 0; h < H; ++h) ++degree[from(h)];
        int used = 0;
        for (int v = 0; v < V; ++v) {
            if (any_out[v] == none) fail("isolated vertex");
            ++used;
            int start = any_out[v];
            if (v < n) {  // boundary vertex: start at the outgoing polygon edge
                start = dir.at({v, P.next(v)});
            }
            int h = start;
            int count = 0;
            while (true) {
                fan[v].push_back(h);
                ++count;
                const int p = prev(h);
                if (twin[p] == none) {
                    fan_closing[v] = p;
                    break;
                }
                h = twin[p];
                if (h == start) break;
                if (count > degree[v]) fail("vertex link is not a fan");
            }
            if (count != degree[v]) fail("vertex link is not a single fan");
            if (v < n && fan_closing[v] == none) fail("boundary vertex with a closed fan");
            if (v >= n && fan_closing[v] != none) fail("Steiner point on the boundary");
        }
        if (static_cast<long>(used) - static_cast<long>(undirected) + F != 1) fail("mesh is not a disk");
        // Connected: every face is reached from the faces on the polygon's edges through
        // twins (review follow-up: a disconnected flat torus passed the counts above).
        std::vector<char> seen(static_cast<size_t>(F), 0);
        std::vector<int> stack;
        for (int i = 0; i < n; ++i) {
            const int f = dir.at({i, P.next(i)}) / 3;
            if (!seen[static_cast<size_t>(f)]) seen[static_cast<size_t>(f)] = 1, stack.push_back(f);
        }
        while (!stack.empty()) {
            const int f = stack.back();
            stack.pop_back();
            for (int k = 0; k < 3; ++k) {
                const int t = twin[3 * f + k];
                if (t != none && !seen[static_cast<size_t>(t / 3)]) seen[static_cast<size_t>(t / 3)] = 1, stack.push_back(t / 3);
            }
        }
        for (int f = 0; f < F; ++f)
            if (!seen[static_cast<size_t>(f)]) fail("face " + std::to_string(f) + " is not connected to the polygon");
    }

   private:
    [[noreturn]] static void fail(const std::string& why) {
        throw std::logic_error("prs: Steiner triangulation certificate failed: " + why);
    }
};

}  // namespace prs
