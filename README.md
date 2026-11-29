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

Build and test (requires CMake 3.18+, a C++17 compiler and GMP with its C++ interface):

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build
```

On Debian/Ubuntu, install `libgmp-dev`; with MSYS2, install `mingw-w64-x86_64-gmp` and
pass `-DCMAKE_PREFIX_PATH=C:/msys64/mingw64`.

## Example

`examples/basic.cpp` is a runnable demonstration in an L-shaped room: a ray from an
interior point, a ray from a polygon vertex, and segments that stay inside or cross the
notch. Build and run it from the checkout (tests are not needed):

```sh
cmake -S . -B build -DPRS_BUILD_TESTS=OFF
cmake --build build --target example_basic
./build/example_basic
```

Expected output:

```
interior ray: t = 1, foot = (3/2, 0), edge 0, 5 walk steps
vertex ray: t = 4, foot = (0, 1), edge 5, 3 walk steps
segment (0.5, 0.5)-(3.5, 0.5): inside
segment (0.5, 0.5)-(3.5, 2.5): not inside (crosses the notch)
wrote ray_shooting_plot.txt for examples/plot_basic.py
```

Reading it: `t` is the exact parameter with `foot = source + t*direction`. The interior
ray grazes the reflex corner (1, 1) and leaves through the floor, input edge 0, at
(3/2, 0). The vertex ray starts at input vertex 2, (4, 1), runs along the top of the
bottom strip past the reflex corner and stops on the left wall, edge 5, at (0, 1). The
first segment stays in the room; the second leaves through the notch, the missing 3x2
block at the top right, so `segment_inside` answers `false` for it (in either endpoint
order). The last number on a ray line is `faces_visited`, the walk length in steps: faces
entered plus mesh edges travelled along. The vertex ray follows a boundary edge, so its 3
steps include an edge rather than three crossed triangles.

The example also writes `ray_shooting_plot.txt` with the polygon, rays and segments as
approximate coordinates, and `examples/plot_basic.py` (optional, needs matplotlib) draws
the room, the rays with their hit markers and the segments colored by their verdict on
equal axes:

```sh
pip install matplotlib
python examples/plot_basic.py   # saves ray_shooting.png
```

The plot file holds approximations for display only; the printed results are exact. A
failed export prints `example_basic: could not write ...` and exits nonzero. To link your
own program against the library, use the installed CMake package in the next section
(`find_package(pedestrian_ray_shooting 0.2 CONFIG REQUIRED)` and link `prs::prs`).

### Use the installed CMake package

Download and extract the CMake package archive from the
[GitHub release](https://github.com/DanielJG123/pedestrian-ray-shooting/releases).
Install the GMP development package for your platform. The archive includes the headers
and CMake configuration. Your build resolves GMP and GMPXX on your machine.

Alternatively, install from a source checkout:

```sh
cmake -S . -B build -DPRS_BUILD_TESTS=OFF -DPRS_BUILD_TOOLS=OFF
cmake --install build --prefix /path/to/prs
```

In your project's `CMakeLists.txt`:

```cmake
cmake_minimum_required(VERSION 3.18)
project(my_app LANGUAGES CXX)

find_package(pedestrian_ray_shooting 0.2 CONFIG REQUIRED)

add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE prs::prs)
```

Configure your project with `-DCMAKE_PREFIX_PATH=/path/to/prs`, using the extracted or
installed prefix. If GMP lives outside the default search paths, add its prefix to
`CMAKE_PREFIX_PATH` too, separated by a semicolon. For example, use
`-DCMAKE_PREFIX_PATH="/path/to/prs;C:/msys64/mingw64"` with MSYS2.

The package uses C++17 and is tested on Linux, macOS, and Windows (MSYS2 MinGW-w64) in
CI. The release archive can be generated from a configured source build with
`cpack --config build/CPackConfig.cmake`.

### Reproducing the Windows MSYS2 CI check locally

From an MSYS2 **MINGW64** shell (with `mingw-w64-x86_64-gcc`, `mingw-w64-x86_64-cmake`,
`mingw-w64-x86_64-ninja`, and `mingw-w64-x86_64-gmp` installed):

```sh
mingw="$(cygpath -m /mingw64)"
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$mingw"
cmake --build build
ctest --test-dir build --output-on-failure --no-tests=error -j 4 \
  -R '^(test_polygon|test_semantics|test_collinear|test_visibility|test_field_ray_shooter)$'
./build/example_basic

prefix="$(cygpath -m "${TMPDIR:-/tmp}/prs-install")"
relocated="$(cygpath -m "${TMPDIR:-/tmp}/prs-relocated")"
rm -rf "$prefix" "$relocated"
cmake --install build --prefix "$prefix"
mv "$prefix" "$relocated"
cmake -S tests/package_consumer -B build/package-consumer -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$relocated;$mingw"
cmake --build build/package-consumer
ctest --test-dir build/package-consumer --output-on-failure --no-tests=error
```

## Interface

| Call | Result |
|---|---|
| `RayShooter(ring, options)` | Builds the structure. The ring is a list of `(x, y)` doubles or exact `prs::Point`s, in either orientation, without holes. |
| `shoot(source, direction)` | `Hit` for a ray from any point of the closed polygon. |
| `shoot_from_vertex(i, direction)` | Same, from input vertex `i`, with no point location. |
| `segment_inside(a, b)` | Whether the closed segment lies in the closed polygon (false if either endpoint is outside, in either order). |

A `Hit` gives:
- `t`, an exact rational: the foot is `source + t·direction`;
- the `foot` point;
- `kind` and `index`: the input edge whose relative interior the ray leaves through,
  or the input vertex where it leaves;
- `faces_visited`, the length of the walk: the faces entered and the mesh edges travelled
  along.

Indices always refer to the caller's ring, even when the input is clockwise.

`Point(x, y)` stores its coordinates in canonical form (GMP's requirement for exact
rationals). If you assign the public fields `x` and `y` directly, assign canonical values
(call `canonicalize()` on a `Rational` built from a numerator and denominator).

Query cost: a ray from a vertex or an edge walks O(log n) triangles. A ray from an arbitrary
point first locates it with a randomized search structure, built with a fixed seed. A point
exactly on the vertical line through a mesh vertex can take a slower exact fallback that
scans faces, O(n) at worst (docs/implementation-notes.md).

### Algebraic coordinates

`prs::FieldRayShooter<FT>` (header `prs/field_ray_shooter.hpp`) shoots rays whose source
and direction have coordinates in any exact ordered field `FT` constructible from
`prs::Rational`, for example real algebraic numbers. `FT` needs `+`, `-` (binary and
unary), `*`, `/`, an ADL `sgn`, and a default constructor (the walker value-initializes
its coordinates).
- **Calls:** `shoot_from_edge(e, sx, sy, dx, dy)` for a source on the closed input edge
  `e`, and `shoot_from_vertex(i, dx, dy)`.
- **Cost:** the source's edge or vertex is given, so there is no point location. A query
  is the same walk as `shoot`, through the same Steiner triangulation, so it crosses
  O(log n) triangles. Building the object converts the mesh to `FT` once, in O(n).
- **Result:** a `FieldHit<FT>` with `kind`, `index` and `faces_visited` as in `Hit`, and
  t* as the quotient `t_num / t_den` (with `t_den > 0`). `reaches(s)` tells whether
  t* >= s.
- **Semantics:** those of `shoot`.

### Visibility polygons

`prs::visibility_from_vertex(polygon, z)` (header `prs/visibility.hpp`) computes the
visibility polygon from a polygon vertex. It follows Algorithm 1 of Joe and Simpson
(1987), the corrected form of Lee's algorithm, transcribed procedure by procedure from
the authors' technical report; that pass is O(n). The default mode first checks its
assumption V0 with a sort, O(n log n) (see Modes below).
- **Output:** the boundary chain from the vertex's successor to its predecessor. Each
  point is labelled as a polygon vertex or a point on a polygon edge.
- **Visibility:** v is visible when the open segment from the viewpoint to v lies in the
  open interior, as in the paper. The viewpoint's two neighbours are on the chain as its
  end points with `hidden = false`, although the open segments to them are edges: code
  that reads `vertex >= 0 && !hidden` as the strictly visible set must leave them out.
- **Collinear vertices:** Joe and Simpson assume that no two other vertices have the same
  polar angle around the viewpoint (V0). Two vertices on opposite sides of it (on one line,
  at angles pi apart) do not violate V0. Where V0 fails, a separate exact algorithm (O(n^2)) is used: it
  sweeps the directions from the viewpoint to the vertices, with one first-hit query per
  angular gap. A vertex behind a nearer vertex on its sight line is not visible; the chain
  then follows the sight line past the nearer vertex, and the vertices met on that stretch
  are chain points marked `hidden`.
- **Modes:** `visibility_from_vertex(polygon, z, mode)`. `VisibilityMode::Auto` (the default)
  checks V0 at z with `visibility_general_position` (O(n log n)) and picks the algorithm;
  `AssumeGeneralPosition` skips the check and runs Joe and Simpson (unchecked: for callers
  that know V0 holds, for example after checking that no three vertices are collinear);
  `General` always runs the general algorithm.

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
| Linear-time triangulation (Chazelle 1991) | Monotone partition, O(n log n) | Chazelle's algorithm is not practical to implement; see below. |
| Linear-time geodesics and tangents (Guibas–Hershberger shortest-path structure) | Funnel algorithm on triangulation sleeves; tangents by local search with an exact check | Simpler. Preprocessing is not proven linear (see notes). |
| Real-number arithmetic | Exact GMP rationals throughout | Exact answers. |
| Point location with a deterministic structure ([8], [15] of the paper) | Randomized trapezoidal map of the polygon's edges (expected O(log n)), then a walk from the edge below the point | Standard and simpler. The second walk follows a segment inside P, so Theorem 5.3 bounds it too. |
| Weight-balanced roots found by doubling search | Binary search | O(log k) more per node, preprocessing only. |

### Why not Chazelle's linear-time triangulation

Chazelle's algorithm ([1991](https://doi.org/10.1007/BF02574703)) settled the
complexity of polygon triangulation, but it is a theoretical result:
- **Its structure is deep.** It builds visibility maps of ever longer boundary chains,
  first by merging them bottom-up at a coarse granularity, then by refining them
  top-down. This relies on polygon-cutting theorems and several layers of auxiliary
  structures.
- **Its constants are large.** Correctness hinges on many delicate special cases.
- **It is generally regarded as impractical**, and we know of no complete
  implementation.

Practical libraries use O(n log n) methods such as monotone partition, or randomized
near-linear ones such as Seidel's.

For this library the cost is one extra log n factor in a step that runs once, before
any query; queries are unaffected. Larger algorithms built on top see no change. For
example, Choi, Lee and Ahn's largest-rectangle algorithm already spends O(n³ log n)
time, and O(kn² log n) on its own preprocessing. Against that, O(n log n) instead of
O(n) for building the ray shooter is invisible: the whole build takes 0.1–0.3 s at
n ≈ 1,000 here.

[docs/implementation-notes.md](docs/implementation-notes.md) records every
interpretation the paper left open: Steiner point placement, collinear inputs, the
root's tangent chains, admissibility tests, and limits on the tangent search.

## Verification

Every component has an independent exact check (`tests/`, run by `ctest`):
- **Polygon input:** the simplicity sweep is compared with an O(n²) check on 3,500
  random polygons.
- **Shortest paths:** geodesics are compared with Dijkstra on the exact visibility
  graph: 84,000 vertex pairs, including rectilinear and grid-snapped polygons. The
  visibility graph is exact; the path lengths are compared in floating point, to within
  1e-9 (1 + d) for a geodesic length d (relative, with an absolute floor), so this checks
  the hops exactly and the length optimality approximately.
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
- **Collinear inputs:** grid-snapped stars, rectilinear histograms and hand-made
  rectilinear shapes, with axis-parallel, diagonal and vertex-to-vertex rays.
- **Hand-checked semantics:** grazing, edge-following, boundary sources and index
  mapping.
- **Visibility polygons:** checked from every vertex of every test polygon, including
  histogram, lattice and floor-plan polygons: 4,357 viewpoints, 151 of them collinear with
  two other vertices (the general algorithm). The set of visible vertices, the order and
  monotonicity of the chain, and the first boundary point along random directions and
  along directions through every vertex all match brute force. Where Joe and Simpson's
  assumption holds, the general algorithm gives exactly their chain.
- **Algebraic coordinates:** `FieldRayShooter<Rational>` equals `shoot` and
  `shoot_from_vertex` exactly on 30,000 queries. With a quadratic field Q(sqrt 2), 4,300
  queries with irrational sources and directions match an O(n) brute force.
- **Stabbing bound:** in convex polygons every chord crosses at most 2 log₂ n + 1
  triangles; other families are checked against 8 log₂ n + 8.

`PRS_TEST_SCALE=k ctest` multiplies the number of random inputs by k in the tests that
generate random polygons; `test_stabbing` instead raises its largest polygon size k-fold
(adding sizes) and keeps 200 random rays per polygon. Continuous integration runs the default suite on every push and a 4× run
weekly. The random generators (`tests/polygons.hpp`) use standard-library distributions,
which differ between toolchains: a generator name and seed identify a polygon only on one
toolchain; write out the ring to replay a failure elsewhere.

## Performance

`tools/stabbing_benchmark.cpp` counts the triangles a ray crosses, from polygon
vertices toward other vertices
([data](docs/benchmarks/stabbing.csv); g++ 16.2 -O2, Windows 11; up to n = 16,384). The
archive was made with 300 sampled rays per polygon (`stabbing_benchmark <max n> 300`; the
tool's default is 400): an independent rerun reproduced its walk-count columns with 300
rays, and its means are not multiples of 1/400. The build timings were not reproduced.
The columns are maxima over the sampled rays, not over every chord. In convex polygons every such ray crosses the polygon:

| n | ordinary triangulation, worst ray | Hershberger–Suri, worst ray | build (s) |
|---:|---:|---:|---:|
| 256 | 240 | 15 | 0.02 |
| 1,024 | 991 | 19 | 0.08 |
| 4,096 | 3,882 | 23 | 0.52 |
| 16,384 | 15,599 | 27 | 2.0 |

In star-shaped polygons, combs and spirals up to n = 16,384, the worst walk found was
59 triangles. Times are for exact rational arithmetic, and no floating-point filter is
used yet.

## Papers

[docs/papers.md](docs/papers.md) lists every paper the code follows, with links and
what each contributes. The essentials:
- **Hershberger and Suri, the algorithm implemented here.** J. Hershberger and S. Suri.
  A pedestrian approach to ray shooting: Shoot a ray, take a walk. *J. Algorithms*
  18(3):403–431, 1995. Open copy:
  [DIMACS TR 93-56](https://archive.dimacs.rutgers.edu/archive/TechnicalReports/abstracts/1993/93-56.html).
- **Chazelle et al., the balanced geodesic triangulation it builds on.** B. Chazelle,
  H. Edelsbrunner, M. Grigni, L. Guibas, J. Hershberger, M. Sharir and J. Snoeyink. Ray
  shooting in polygons using geodesic triangulations. *Algorithmica* 12:54–68, 1994.
  [doi:10.1007/BF01377183](https://doi.org/10.1007/BF01377183).
- **Chazelle, the linear-time triangulation it assumes.** B. Chazelle. Triangulating a
  simple polygon in linear time. *Discrete Comput. Geom.* 6:485–524, 1991.
  [doi:10.1007/BF02574703](https://doi.org/10.1007/BF02574703).
- **Choi, Lee and Ahn, the application that motivated this library.** Y. Choi, S. Lee
  and H.-K. Ahn. Maximum-area and maximum-perimeter rectangles in polygons.
  *Comput. Geom.* 94:101710, 2021.
  [doi:10.1016/j.comgeo.2020.101710](https://doi.org/10.1016/j.comgeo.2020.101710).

## License and citation

MIT: use it for anything, provided the copyright notice is kept. If you use the
library in published work, please cite it ([CITATION.cff](CITATION.cff); GitHub's
"Cite this repository" button gives the formatted entry) and the Hershberger–Suri paper.
The GMP dependency is licensed separately (LGPL v3 or GPL v2).
