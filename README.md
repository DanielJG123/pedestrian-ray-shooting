# pedestrian-ray-shooting

Header-only C++17 library for exact ray shooting, segment containment, and vertex
visibility polygons in a simple polygon. It implements John Hershberger and Subhash Suri's
Steiner triangulation (*A pedestrian approach to ray shooting: Shoot a ray, take a walk*,
*J. Algorithms* 18(3):403–431, 1995; DIMACS TR 93-56, 1993): the polygon is triangulated
with O(n) Steiner points so any ray inside it crosses only O(log n) triangles.

![Ray shooting and segment containment in an L-shaped room](docs/images/ray_shooting.png)

## At a glance

- **Capabilities:**
  - **Ray shooting (`prs::RayShooter::shoot`, `shoot_from_vertex`):** finds the first exit
    from the closed polygon. A ray can graze a vertex or follow an edge and continue while
    it stays inside the closed polygon. The walk crosses O(log n) triangles. `shoot` also
    locates the origin, which can take O(n) in the degenerate fallback.
  - **Segment containment (`segment_inside`):** exact test for whether a closed segment
    stays inside the closed polygon.
  - **Vertex visibility polygons (`prs::visibility_from_vertex`):** exact O(n) visibility
    polygon from any polygon vertex, including collinear vertices on the same sight line.
  - **Algebraic-coordinate ray shooting (`prs::FieldRayShooter<FT>`):** O(log n) ray
    shooting from edges or vertices over any exact ordered field (such as real algebraic
    numbers).
- **Input limits:** simple polygons without holes, repeated vertices, or consecutive 180°
  (straight-angle) vertices (validated exactly in O(n log n) time). Non-consecutive
  collinear vertices—such as rectilinear floor plans and histograms—are supported, in
  either winding order.
- **Exact arithmetic:** every geometric decision is an exact sign computed with GMP
  rationals (no floating-point tolerances or filters yet), so rays passing through vertices
  or running along edges are handled exactly.
- **License:** MIT (free for any use with copyright notice); links against GMP (LGPL-3.0
  or GPL-2.0).

### Package and consumer names

| Surface | Name | Usage |
| --- | --- | --- |
| CMake package | `pedestrian_ray_shooting` | `find_package(pedestrian_ray_shooting 0.2 CONFIG REQUIRED)` |
| CMake target | `prs::prs` | `target_link_libraries(my_app PRIVATE prs::prs)` |
| C++ namespace | `prs` | `#include "prs/ray_shooter.hpp"` |

Jump to [Installation](#installation), [Example](#example) (`examples/basic.cpp`), or
[Interface](#interface).

## Installation

You can use `pedestrian-ray-shooting` either by **consuming a prebuilt CMake release
archive** or by **building and installing from a source checkout**. Both provide the
`pedestrian_ray_shooting` CMake package and `prs::prs` header-only target.

### Supported platforms & prerequisites

Requires a C++17 compiler, CMake ≥ 3.18, Ninja (or another CMake generator), and **GMP**
with its C++ bindings (`gmpxx`):

| Platform | Shell & toolchain | System dependencies | Dependency prefix |
| --- | --- | --- | --- |
| **Linux** (Debian/Ubuntu) | GCC / Clang (C++17), CMake ≥ 3.18 | `sudo apt-get install -y build-essential cmake ninja-build libgmp-dev` | System default |
| **macOS** (Homebrew) | Xcode Command Line Tools (C++17), CMake ≥ 3.18 | `brew install cmake ninja gmp` | `$(brew --prefix)` (typically `/opt/homebrew`) |
| **Windows** (MSYS2 **MINGW64**)* | **MSYS2 MINGW64** shell, MinGW-w64 GCC (C++17), CMake ≥ 3.18 | `pacman -S mingw-w64-x86_64-gcc mingw-w64-x86_64-cmake mingw-w64-x86_64-ninja mingw-w64-x86_64-gmp` | `C:/msys64/mingw64` |

\* **MSYS2 subsystem rule:** Use **MSYS2 MINGW64** consistently (shell, `mingw-w64-x86_64-*`
packages, `-G Ninja`, and `C:/msys64/mingw64` prefix) to match this repository's validated
Windows CI setup and `exact-max-rectangle`'s Windows setup. Keep `/c/msys64/mingw64/bin`
on `PATH` when running built binaries.

### Option 1: Consuming a prebuilt CMake release archive

Download the release tarball and `SHA256SUMS.txt` from the
[latest GitHub release](https://github.com/DanielJG123/pedestrian-ray-shooting/releases/latest)
(shown below for `v0.2.1`), verify the SHA-256 checksum, and extract:

```sh
# Linux and MSYS2 MINGW64 (nothing is extracted unless the checksum matches)
curl -fLO https://github.com/DanielJG123/pedestrian-ray-shooting/releases/download/v0.2.1/pedestrian-ray-shooting-0.2.1.tar.gz &&
  curl -fLO https://github.com/DanielJG123/pedestrian-ray-shooting/releases/download/v0.2.1/SHA256SUMS.txt &&
  sha256sum -c SHA256SUMS.txt &&
  tar -xzf pedestrian-ray-shooting-0.2.1.tar.gz
```

```sh
# macOS
curl -fLO https://github.com/DanielJG123/pedestrian-ray-shooting/releases/download/v0.2.1/pedestrian-ray-shooting-0.2.1.tar.gz &&
  curl -fLO https://github.com/DanielJG123/pedestrian-ray-shooting/releases/download/v0.2.1/SHA256SUMS.txt &&
  shasum -a 256 -c SHA256SUMS.txt &&
  tar -xzf pedestrian-ray-shooting-0.2.1.tar.gz
```

The archive contains the headers and CMake configuration; your build resolves GMP and
GMPXX from your machine. In your project's `CMakeLists.txt`:

```cmake
cmake_minimum_required(VERSION 3.18)
project(my_app LANGUAGES CXX)

find_package(pedestrian_ray_shooting 0.2 CONFIG REQUIRED)

add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE prs::prs)
```

Use [`examples/basic.cpp`](examples/basic.cpp) as `main.cpp`, then configure and build
with `CMAKE_PREFIX_PATH` pointing to the extracted archive (and your platform dependency
prefix on macOS or Windows):

```sh
# Linux
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="/path/to/pedestrian-ray-shooting-0.2.1"
cmake --build build
./build/my_app
```

```sh
# macOS (pass Homebrew's prefix so CMake finds GMP)
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="/path/to/pedestrian-ray-shooting-0.2.1;$(brew --prefix)"
cmake --build build
./build/my_app
```

```sh
# Windows (from an MSYS2 MINGW64 shell)
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="/path/to/pedestrian-ray-shooting-0.2.1;C:/msys64/mingw64"
cmake --build build
./build/my_app
```

### Option 2: Building and installing from a source checkout

Clone the repository and install the headers and CMake configuration into a prefix:

```sh
git clone https://github.com/DanielJG123/pedestrian-ray-shooting.git
cd pedestrian-ray-shooting
cmake -S . -B build-install -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DPRS_BUILD_TESTS=OFF -DPRS_BUILD_TOOLS=OFF \
  -DCMAKE_PREFIX_PATH="${DEP_PREFIX:-}"
cmake --install build-install --prefix /path/to/prs
```

Set `DEP_PREFIX` by platform before running `cmake`:
- **Linux:** leave `DEP_PREFIX` unset.
- **macOS:** `export DEP_PREFIX="$(brew --prefix)"`
- **Windows (MSYS2 MINGW64 shell):** `export DEP_PREFIX="C:/msys64/mingw64"`

To run the full test suite, use the separate build directory in [Building and running
the full test suite](CONTRIBUTING.md#building-and-running-the-full-test-suite).
[`CONTRIBUTING.md`](CONTRIBUTING.md) also covers local Windows CI reproduction and
`cpack` archive generation.

## Example

The core usage fits in a few lines:

```cpp
#include "prs/ray_shooter.hpp"

prs::RayShooter room({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 3}, {0, 3}});
prs::Hit h = room.shoot(prs::Point(prs::Rational(1, 2), 2), prs::Point(1, -2));
// h.t == 1, h.foot == (3/2, 0), h.kind == prs::Hit::Edge, h.index == 0:
// the ray grazes the reflex corner (1, 1) and stops on the floor.
bool visible = room.segment_inside(prs::Point(0, 0), prs::Point(4, 1));
```

`prs::Rational` is GMP's `mpq_class`. Writing `prs::Rational(1, 2)` passes the exact
fraction 1/2 (useful whenever a coordinate such as `1/3` or `1/10` is not an exact binary
float); for binary floating-point inputs, `RayShooter` and the `shoot(sx, sy, dx, dy)`
overload accept `double` coordinates and convert each finite value exactly to its dyadic
rational via `prs::exact(double)`.

[`examples/basic.cpp`](examples/basic.cpp) is a complete runnable demonstration in that
L-shaped room: a ray from an interior point, a ray from a polygon vertex, and segments
that stay inside or cross the notch. You can compile it either as `main.cpp` against an
installed package (see [Option 1](#option-1-consuming-a-prebuilt-cmake-release-archive)
above) or directly from a cloned checkout (tests are not needed):

```sh
git clone https://github.com/DanielJG123/pedestrian-ray-shooting.git
cd pedestrian-ray-shooting
cmake -S . -B build-example -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DPRS_BUILD_TESTS=OFF -DPRS_BUILD_TOOLS=ON -DCMAKE_PREFIX_PATH="${DEP_PREFIX:-}"
cmake --build build-example --target example_basic
./build-example/example_basic
```

Expected output:

```text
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
approximate coordinates, and [`examples/plot_basic.py`](examples/plot_basic.py) (optional,
needs matplotlib) draws the room, the rays with their hit markers and the segments colored
by their verdict on equal axes (producing the figure at the top of this README):

```sh
pip install matplotlib
python examples/plot_basic.py   # saves ray_shooting.png
```

The plot file holds approximations for display only; the printed results are exact. A
failed export prints `example_basic: could not write ...` and exits nonzero.

## Interface

| Call | Result |
| --- | --- |
| `RayShooter(ring)` *(optional `prs::Options`)* | Builds the structure. `ring` may be `std::initializer_list<std::pair<double, double>>`, `std::vector<std::pair<double, double>>`, or `std::vector<prs::Point>`, in either winding order, without holes. |
| `shoot(source, direction)` | `Hit` for a ray from any `prs::Point` of the closed polygon (also accepts `shoot(double sx, double sy, double dx, double dy)`). |
| `shoot_from_vertex(i, direction)` | Same, from input vertex `i`, with no point location. |
| `segment_inside(a, b)` | Whether the closed segment between `prs::Point`s `a` and `b` lies in the closed polygon (`false` if either endpoint is outside, in either order). |

Optional build settings via `RayShooter(ring, options)` (`struct prs::Options`):
- `weights`: `Options::Weights::Paper` (default, Hershberger–Suri bay and tangent weights)
  or `Options::Weights::Uniform` (equal weights, mainly for benchmarking).
- `tangents_at_all_levels` (`false` by default): compute tangent weights at every geodesic
  decomposition level instead of only the paper's top levels.
- `check_simple` (`true` by default): run the exact O(n log n) polygon simplicity check on
  construction (set to `false` only if the caller already validated simplicity).
- `index_fallback` (`true` by default): use a lazy bounding-box tree over faces when a
  query origin lies on the vertical line through a mesh vertex, rather than scanning every
  face.

A `Hit` gives:
- `t`, an exact rational (`prs::Rational`, i.e., `mpq_class`): the foot is `source + t·direction`;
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
exactly on the vertical line through a mesh vertex can take a slower exact fallback
(searching the face bounding-box tree, O(n) at worst; see
[docs/implementation-notes.md](docs/implementation-notes.md)).

### Algebraic coordinates

`prs::FieldRayShooter<FT>` (header `prs/field_ray_shooter.hpp`) shoots rays whose source
and direction have coordinates in any exact ordered field `FT` constructible from
`prs::Rational`, for example real algebraic numbers. `FT` needs `+`, `-` (binary and
unary), `*`, `/`, a default constructor (the walker value-initializes its coordinates), and
an unqualified `sgn(x)` function found by argument-dependent lookup (ADL) returning an
integer `< 0`, `0`, or `> 0` (matching GMP's `sgn`).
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
visibility polygon from a polygon vertex in exact O(n) time for any simple polygon. It
follows Algorithm 1 of Joe and Simpson (1987), the corrected form of Lee's algorithm,
extended to handle equal polar angles around the viewpoint (collinear vertices and radial
edges) without an O(n log n) pre-check or O(n^2) fallback. In Joe and Simpson's paper,
assumption **V0** is the general-position condition that no two vertices other than the
viewpoint share the same polar angle (ray direction) from the viewpoint.
- **Output:** the boundary chain from the vertex's successor to its predecessor. Each
  point is labelled as a polygon vertex or a point on a polygon edge.
- **Visibility:** v is visible when the open segment from the viewpoint to v lies in the
  open interior, as in the paper. The viewpoint's two neighbours are on the chain as its
  end points with `hidden = false`, although the open segments to them are edges: code
  that reads `vertex >= 0 && !hidden` as the strictly visible set must leave them out.
- **Collinear vertices:** multiple vertices on the same sight line from the viewpoint
  (violating assumption V0) are handled directly in the O(n) pass. A
  vertex behind a nearer vertex on its sight line is not visible; the chain follows the
  sight line past the nearer vertex, and the vertices met on that stretch are chain points
  marked `hidden` in a final O(n) pass over same-ray runs.
- **Modes:** `visibility_from_vertex(polygon, z, mode)`. `VisibilityMode::Auto` (the default)
  emits the boundary directly in O(n) on strictly convex polygons and runs tie-safe Joe and
  Simpson in O(n) otherwise; `AssumeGeneralPosition` runs tie-safe Joe and Simpson directly
  in O(n); `General` runs the independent O(n^2) angular-sweep oracle.
  `prs::visibility_general_position(polygon, z)` returns `true` when assumption V0 holds
  around vertex `z`.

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

All timings use exact GMP rational arithmetic with no floating-point filter yet.

### Walk length and mesh build time

In a convex polygon, a ray aimed at another vertex stays in the closed polygon until it
reaches that vertex. Rays aimed at adjacent vertices follow an edge.
[`tools/stabbing_benchmark.cpp`](tools/stabbing_benchmark.cpp) samples these directions
and reports the maximum walk length over the sampled rays
([full data](docs/benchmarks/stabbing.csv), g++ 16.2 `-O2`, Windows 11).

| n | Ordinary triangulation, max sampled walk | Hershberger–Suri, max sampled walk | Build (s) |
|---:|---:|---:|---:|
| 256 | 240 | 15 | 0.02 |
| 1,024 | 991 | 19 | 0.08 |
| 4,096 | 3,882 | 23 | 0.52 |
| 16,384 | 15,599 | 27 | 2.0 |

Across star-shaped polygons, combs, and spirals up to `n = 16,384`, the worst sampled walk
was 59 triangles.

### Per-query elapsed time

Reproducible micro-benchmark ([`tools/benchmark_pr.cpp`](tools/benchmark_pr.cpp); 2,048
seeded `shoot_from_vertex` queries per fixture, median of 5 runs, g++ 16.2 `-O3`,
Windows 11, GMP 6.3.0):

| Fixture | Vertices (`n`) | Build time (ms) | Time per query (µs) | Mean walk steps |
| --- | ---: | ---: | ---: | ---: |
| `convex` | 64 | 2.36 | 17.4 | 6.83 |
| `concave` (star) | 64 | 5.87 | 19.8 | 5.92 |
| `rectilinear` | 12 | 0.40 | 9.5 | 2.37 |

See [`docs/pr-performance.md`](docs/pr-performance.md) for the exact command to compile
and reproduce `tools/benchmark_pr.cpp` locally.

*Archival note on `docs/benchmarks/stabbing.csv`:* the archive used 300 randomly sampled
rays per polygon (`stabbing_benchmark <max n> 300`; the tool's default is 400). For each
comb the benchmark adds one ray along the corridor under the teeth before recording the
walk statistics. An independent rerun reproduced the walk-count columns using that ray
count. Build timings are from the original run.

## Papers

We found no public implementation of Hershberger and Suri's Steiner triangulation when
searching GitHub repositories, CGAL, and the literature in November 2026 (GitHub code
search was not available without logging in); this repository is an independent
implementation written from the paper.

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
  [doi:10.1016/j.comgeo.2020.101710](https://doi.org/10.1016/j.comgeo.2020.101710)
  (implemented in [exact-max-rectangle](https://github.com/DanielJG123/exact-max-rectangle)).

## Documentation map

| Document | Contents |
| --- | --- |
| [`examples/basic.cpp`](examples/basic.cpp) & [`examples/plot_basic.py`](examples/plot_basic.py) | Runnable ray-shooting and segment-containment demo with optional Matplotlib plot |
| [`docs/implementation-notes.md`](docs/implementation-notes.md) | Open paper details: Steiner placement, collinear inputs, tangent chains, admissibility, and point-location fallback |
| [`docs/papers.md`](docs/papers.md) | Complete bibliography and what each paper contributes |
| [`docs/pr-performance.md`](docs/pr-performance.md) | Reproducing per-query and build-time benchmarks (`tools/benchmark_pr.cpp`) |
| [`docs/benchmarks/stabbing.csv`](docs/benchmarks/stabbing.csv) | Archived walk-count and build-time benchmark data up to `n = 16,384` |
| [`CONTRIBUTING.md`](CONTRIBUTING.md) | Building the test suite, local Windows MSYS2 CI reproduction, and `cpack` packaging |

## Related repositories

| Repository | Role | Language | License |
| --- | --- | --- | --- |
| [`pedestrian-ray-shooting`](https://github.com/DanielJG123/pedestrian-ray-shooting) *(this repo)* | Exact ray shooting with O(log n) triangle walks (Hershberger–Suri Steiner triangulation), segment containment, O(n) vertex visibility polygons, and algebraic-field ray shooting | Header-only C++17 | MIT *(links GMP, LGPL-3.0 / GPL-2.0)* |
| [`exact-max-rectangle`](https://github.com/DanielJG123/exact-max-rectangle) | Exact maximum-area inscribed rectangle in a simple polygon built on this library (pruned & multi-threaded solver, exact algebraic outputs, PyPI wheels and CMake package) | Python & header-only C++17 | MIT *(links FLINT/MPFR/GMP, LGPL-3.0)* |
| [`ProjectMIR`](https://github.com/DanielJG123/ProjectMIR) | Earlier exact implementation of Choi, Lee and Ahn's algorithm with an interactive rotating-staircase HTML viewer, contact inspection, and built-in visualizers (source build, small inputs) | Python & C++17 | GPL-3.0 |

## License and citation

MIT: use it for anything, provided the copyright notice is kept. If you use the
library in published work, please cite it ([CITATION.cff](CITATION.cff); GitHub's
"Cite this repository" button gives the formatted entry) and the Hershberger–Suri paper.
The GMP dependency is licensed separately (LGPL v3 or GPL v2).
