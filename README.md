# pedestrian-ray-shooting

Exact ray shooting in a simple polygon, implemented as described by John Hershberger
and Subhash Suri in *A pedestrian approach to ray shooting: Shoot a ray, take a walk*
(Journal of Algorithms 18(3):403–431, 1995; DIMACS Technical Report 93-56, 1993).

The polygon is triangulated with O(n) Steiner points so that every segment inside it
crosses only O(log n) triangles. A query locates the triangle holding the ray's origin
and walks along the ray, triangle by triangle, until it leaves the polygon. The library
is header-only C++17. Every geometric decision is an exact sign computed with GMP
rationals, so answers are exact, including for rays that pass through vertices or run
along edges.

We found no public implementation of this structure. We searched GitHub repositories,
CGAL and the literature in November 2026; GitHub code search was not available
without logging in. This repository is an independent implementation written from the
paper.

## Quick start

```cpp
#include "prs/ray_shooter.hpp"

prs::RayShooter room({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 3}, {0, 3}});
prs::Hit h = room.shoot(prs::Point(prs::Rational(1, 2), 2), prs::Point(1, -2));
// h.t == 1, h.foot == (3/2, 0), h.kind == prs::Hit::Edge, h.index == 0:
// the ray grazes the reflex corner (1, 1) and stops on the floor.
bool visible = room.segment_inside(prs::Point(0, 0), prs::Point(4, 1));
```

Build and test (requires CMake 3.16+, a C++17 compiler and GMP with its C++ interface):

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build
```

On Debian/Ubuntu, install `libgmp-dev`; with MSYS2, install `mingw-w64-x86_64-gmp` and
pass `-DCMAKE_PREFIX_PATH=C:/msys64/mingw64`.

## Interface

| Call | Result |
|---|---|
| `RayShooter(ring, options)` | Builds the structure. The ring is a list of `(x, y)` doubles or exact `prs::Point`s, in either orientation, without holes. |
| `shoot(source, direction)` | `Hit` for a ray from any point of the closed polygon. |
| `shoot_from_vertex(i, direction)` | Same, from input vertex `i`, with no point location. |
| `segment_inside(a, b)` | Whether the closed segment lies in the closed polygon. |

A `Hit` gives:
- `t`, an exact rational: the foot is `source + t·direction`;
- the `foot` point;
- `kind` and `index`: the input edge whose relative interior the ray leaves through,
  or the input vertex where it leaves;
- `faces_visited`, the length of the walk.

Indices always refer to the caller's ring, even when the input is clockwise.

### Semantics

The polygon is closed, so its boundary counts as inside. For a source `s` in the polygon
and a direction `d ≠ 0`, the foot is at `t* = sup{t ≥ 0 : s + [0, t]·d ⊂ P}`. In practice:
- a ray along an edge stays inside until the edge ends at a convex vertex;
- a ray grazing a reflex vertex continues past it;
- a ray that leaves at once returns `t = 0`.

A source outside the polygon, or a zero direction, raises `std::invalid_argument`.

### Input requirements

The polygon must be simple, with no repeated vertices and no straight (180°) vertices.
This is checked exactly, the simplicity check in O(n log n) time. Collinear
non-consecutive vertices, as in rectilinear polygons, are supported. Holes are not
supported.

## How it follows the paper

| Paper (DIMACS TR 93-56) | Code |
|---|---|
| §2: balanced geodesic triangulation, kites, geodesic decomposition tree | `geodesic_decomposition.hpp` (geodesics from `shortest_path.hpp`) |
| §2.2: geodesic triangles cut into boomerangs and triangles (Fig. 2) | `steiner_triangulation.hpp` |
| §3: tree-guided boomerang triangulation, with the zero-area triangles of Fig. 3(i) kept as "flat" faces | `steiner_triangulation.hpp`, `mesh.hpp` |
| §4: bay-size, up-tangent and down-tangent weights; ordered weight-balanced trees | `weights.hpp`, `steiner_triangulation.hpp` |
| §6: tangents only in the top ⌊log n − 2 log log n⌋ levels, equal weights below | `weights.hpp` |
| §1: locate the origin's triangle, then walk | `point_location.hpp`, `walk.hpp` |

The paper's §7 (several polygons) is not implemented. Its §5 is the analysis and needs
no code.

### Departures

None of these changes the query structure or its O(log n) walk.

| Paper | Here | Why |
|---|---|---|
| Linear-time triangulation (Chazelle 1991) | Monotone partition, O(n log n) | Chazelle's algorithm is not practical to implement. |
| Linear-time geodesics and tangents (Guibas–Hershberger shortest-path structure) | Funnel algorithm on triangulation sleeves; tangents by local search with an exact check | Simpler. Preprocessing is not proven linear (see notes). |
| Real-number arithmetic | Exact GMP rationals throughout | Exact answers. |
| Point location with a deterministic structure ([8], [15] of the paper) | Randomized trapezoidal map of the polygon's edges (expected O(log n)), then a walk from the edge below the point | Standard and simpler. The second walk follows a segment inside P, so Theorem 5.3 bounds it too. |
| Weight-balanced roots found by doubling search | Binary search | O(log k) more per node, preprocessing only. |

[docs/implementation-notes.md](docs/implementation-notes.md) records every
interpretation the paper left open: Steiner point placement, collinear inputs, the
root's tangent chains, admissibility tests, and limits on the tangent search.

## Verification

Every component has an independent exact check (`tests/`, run by `ctest`):
- **Polygon input:** the simplicity sweep is compared with an O(n²) check on 3,500
  random polygons.
- **Shortest paths:** geodesics are compared with Dijkstra on the exact visibility
  graph: 84,000 vertex pairs, including rectilinear and grid-snapped polygons.
- **Triangulation certificate:** every Steiner triangulation passes one, checked
  exactly. Faces are counterclockwise, or flat with an interior middle vertex. Every
  polygon edge appears once, and the mesh is a disk. Vertex links are single fans, and
  face areas sum to the polygon's area. A degree argument then shows the mesh covers
  each point of the polygon exactly once.
- **Brute-force oracle:** 54,000 walks and 191,000 end-to-end queries agree exactly
  with an O(n²) oracle. They include rays through vertices, along edges and from
  boundary points, from sources sharing a coordinate with a vertex, and outside
  sources, which must be rejected.
- **Invariance:** 11,900 checks that mirroring, quarter turns and the exact rational
  rotations of the 3-4-5 and 5-12-13 triangles leave every answer unchanged.

## Performance

`tools/stabbing_benchmark.cpp` counts the triangles a ray crosses, from polygon
vertices toward other vertices
([data](docs/benchmarks/stabbing.csv); g++ 16.2 -O2, Windows 11). In convex polygons
every such ray crosses the polygon:

| n | ordinary triangulation, worst ray | Hershberger–Suri, worst ray | build (s) |
|---:|---:|---:|---:|
| 256 | 240 | 15 | 0.02 |
| 1,024 | 991 | 19 | 0.08 |
| 4,096 | 3,882 | 23 | 0.52 |
| 16,384 | 15,599 | 27 | 2.0 |

In star-shaped polygons, combs and spirals up to n = 16,384, the worst walk found was
59 triangles. Times are for exact rational arithmetic, and no floating-point filter is
used yet.

## References

- J. Hershberger and S. Suri. A pedestrian approach to ray shooting: Shoot a ray, take
  a walk. *J. Algorithms* 18(3):403–431, 1995. Preliminary version in SODA 1993.
- B. Chazelle, H. Edelsbrunner, M. Grigni, L. Guibas, J. Hershberger, M. Sharir and
  J. Snoeyink. Ray shooting in polygons using geodesic triangulations. *Algorithmica*
  12:54–68, 1994.
- M. de Berg, O. Cheong, M. van Kreveld and M. Overmars. *Computational Geometry:
  Algorithms and Applications*, 3rd ed., Springer, 2008 (monotone partition, trapezoidal
  maps).
- D. T. Lee and F. P. Preparata. Euclidean shortest paths in the presence of
  rectilinear barriers. *Networks* 14(3):393–410, 1984 (funnel algorithm).

## License

GPL-3.0-or-later. See [LICENSE](LICENSE).
