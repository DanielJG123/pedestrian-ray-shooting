# Implementation notes

These notes record how each part of Hershberger and Suri's paper was implemented, and
every point where the paper leaves a choice open. Section numbers refer to the DIMACS
technical report 93-56 (August 1993), which matches the journal version's structure.

## 1. Pipeline

1. **Input** (`polygon.hpp`): exact rationals from binary64. Clockwise input is
   reversed, and indices map back. Simplicity is checked exactly with a Shamos–Hoey
   sweep.
2. **Triangulation** (`triangulation.hpp`): monotone partition and monotone
   triangulation, O(n log n).
3. **Geodesics** (`shortest_path.hpp`): funnel algorithm on the sleeve of the
   triangulation between two vertices.
4. **Balanced geodesic triangulation and GDT** (`geodesic_decomposition.hpp`, §2):
   - The first kite joins vertices 0, ⌊n/3⌋ and ⌊2n/3⌋.
   - The pocket of chain P(i, j) uses the middle vertex m = i + ⌊(j − i)/2⌋ (indices
     mod n).
   - Apexes are where the kite's geodesics stop sharing a prefix. A kite is empty when
     two apexes coincide.
5. **Steiner triangulation** (`steiner_triangulation.hpp`, §2.2 and §3): first with
   equal weights, then with the paper's weights (§4, `weights.hpp`).
6. **Certificate** (`mesh.hpp`, `Mesh::finalize`), checked exactly on every build.
7. **Queries**: point location (`point_location.hpp`), then the walk (`walk.hpp`).

## 2. Boomerang decomposition of a geodesic triangle (§2.2)

The paper says to "pick two rays incident to each apex and extending into the geodesic
triangle" and to connect them (Fig. 2), without saying where. A boomerang with chain C
and apex a needs C to lie in the triangle formed by C's endpoints and a. Equivalently, a
must lie beyond both end tangents of C: in the cone whose vertex p is where the lines
of C's first and last edges meet. Any valid apex is therefore in that cone.

The implementation:
- places each Steiner apex at s = p + t·w, where w is the sum of the two end-edge
  directions (normalized in the L1 norm, so it stays rational);
- tries t = L/2, L/4, … (L the L1 perimeter of the apex triangle);
- for each t, checks exactly that s is strictly left of every chain edge;
- then ear-clips the small core polygon formed by the apexes, the Steiner points and
  the vertices of straight chains, requiring counterclockwise triangles.

The first t that passes is used. If none passes within 80 + 8B halvings, where B is the
largest bit size of a vertex coordinate (numerator plus denominator), the build raises
`DegenerateInput`. A fixed cap of 80 was too small for valid inputs with large
denominators: an exact affine squeeze of a six-vertex polygon by 2^78 needed 81 halvings,
and by 2^192 needed 195 (review, issue #3). How close the Steiner point must come depends on
the input's separation, at least 2^-O(B). The cap is computed in 64 bits and saturated just
below GMP's largest shift (`detail::halving_cap`): in a 32-bit `long`, as on Windows, 80 + 8B
overflowed from B = 2^28 (review follow-up, issue #3). The certificate does not depend
on this search: whatever the placement, an invalid mesh is rejected.

The paper's special cases are handled as follows:
- **Exactly one curved chain:** the triangle is already a boomerang, with apex at the
  opposite corner, so no Steiner points are added. This needs the other two chains to
  be single edges.
- **Two curved chains:** the result is three triangles and two boomerangs, as in
  Fig. 2(ii).

## 3. Boomerang triangulation (§3)

This follows Fig. 3:
1. The root edge of the boomerang's tree is extended to meet both sides, at Steiner
   points a and b.
2. This creates triangles xaz, au_iz, u_iv_iz, v_ibz and byz.
3. The two smaller boomerangs are recursed on.

The zero-area triangles xaz and byz are kept as **flat faces**, the paper's
"conceptual triangulation", rather than perturbed. The walk crosses them in zero
distance. The nested flat faces along a side behave like a search tree over that
side's subdivision points.

Every side of every sub-boomerang lies on one of two kinds of line, so Steiner
coordinates do not grow with the recursion depth:
- the line of a top-level side, through a chain endpoint and the top apex;
- the line of a chain edge.

Each Steiner point is computed from these lines directly.

When two adjacent geodesic triangles are both single boomerangs sharing a side, flat
faces lie on both sides of that side. They are glued along their long edges, and the
walk handles this like any other edge.

## 4. Collinear vertices

The paper assumes nothing about collinearity, but its figures are in general position.
The implementation supports collinear non-consecutive vertices:
- **Geodesics keep collinear vertices**, as straight bends, so no path edge passes
  through a vertex.
- **A straight chain needs no boomerang.** This is a chain with several edges but no
  turning vertex. Its vertices join the core polygon.
- **A collinear run inside a curved chain counts as one tree element.** Its weight is
  the sum of its edges' weights; when it is the root, its sub-edges each form a
  triangle with the apex.

Consecutive straight vertices (180°) are rejected at input, because they make an edge
ambiguous.

## 5. Weights (§4 and §6)

- **Bay size:** the bay of a chain edge u→v, with the geodesic triangle on its left,
  is the polygon boundary from u to v counterclockwise, so its size is
  (v − u) mod n edges.
- **Parent chain and root:** these get bay-size weights only. Other child chains get
  the average of their normalized bay-size, up-tangent and down-tangent weights. A
  component with no tangents contributes 0.
- **Tangent levels (§6):** tangents are computed only for nodes of depth below
  ⌊log₂ n − 2 log₂ log₂ n⌋. Every edge of a deeper geodesic triangle gets weight 1.
  The option `tangents_at_all_levels` lifts this limit.
- **Admissible outer common tangents** are found for each pair of a non-root triangle's
  child chain C and an ancestor's chain C(τ′, τ), on both sides:
  - Starting at the chains' first vertices, a local search moves each endpoint to a
    neighbour lying strictly on the wrong side.
  - The result is accepted only if all vertices of both chains are on one side, which
    is checked exactly.
  - If the local search fails, every vertex pair is tried, for chain pairs of at most
    4,096 combinations. Larger pairs are skipped.
  - **Admissibility** ("the edge lies completely inside P") is tested exactly with one
    ray-shooting query in the first, equal-weight triangulation.
- **Interpretations:**
  - The root has two chains not leading to a given descendant, and both are paired
    with it.
  - When a pair of chains admits two outer common tangents, both are used.
  - A side can have several supporting pairs (when the chains share a vertex). If the one
    found first is not admissible, every supporting pair on that side is tried, with no
    size cutoff, and the first admissible one is used (review, issue #3: a pair outside P
    hid an admissible one). The supporting pairs come from the convex hull of the two
    chains' vertices (`detail::supporting_pairs`, issue #16): a supporting line through two
    distinct points contains a hull edge unless all are collinear, so the pairs are the
    cross-chain pairs on one hull edge, directed along it or against it by side. The
    boundary is a monotone-chain hull that keeps collinear points. The pairs are generated
    lazily in index order (`detail::for_each_supporting_pair`): each vertex's partners come
    from a binary search on its edge's points by position, so pairs in the wrong direction
    are never visited, and generation stops at the first admissible pair. The cost is
    O(m log m) for m chain vertices plus O(q log q) for the q pairs tried, instead of the
    exhaustive O(m^3); the pairs and their order are the same (tested against
    `detail::supporting_pairs_exhaustive`, kept as the reference). On two 260-vertex chains
    of a convex parabola: 0.004 s against 18 s.
  - The j-th ancestor with any admissible tangent (counted from the lowest) gives
    weight 2^−j to each of its tangent vertices on C. Each tangent also gives
    4^(i−j) to its vertex on the ancestor's chain.
  - A vertex weight is split evenly between its incident chain edges.
- **Floating point:** weights are doubles. They only choose the tree shapes; any
  positive weights give a correct triangulation, verified by the certificate.
- **Bootstrap mesh (issue #11):** the first uniformly weighted triangulation is only
  used for the exact admissibility test. When no node is eligible for tangent queries —
  `top_levels == 0` (all uniform) or `top_levels == 1` (only the root has bay weights) —
  `RayShooter` skips it and builds one mesh directly.

## 6. Point location

The paper allows "any of the well-known data structures for point location". Here a
randomized trapezoidal map covers the polygon's n edges, with a fixed shuffle seed and
lexicographic x-order (a symbolic shear). It reports one of four things:
- the point is outside;
- the point is a vertex;
- the point is on an edge;
- otherwise, the polygon edge directly below the point, and the x-extent of its
  trapezoid.

In the last case, the triangle containing the point is found by walking the Steiner
triangulation:
1. Start from a point on that edge inside the trapezoid, which is convex and inside P.
2. Walk to the query point. The segment lies in P, so Theorem 5.3 bounds this walk by
   O(log n).
3. Start points are taken at generic fractions of the trapezoid's x-extent, so the walk
   does not run along a mesh edge.
4. If every start is aligned, or the trapezoid has zero width (a point on the vertical
   line through a mesh vertex), the fallback finds the first proper face, in index order,
   whose closure contains the point. It searches a bounding-box tree over the proper
   faces, with exact rational boxes, built on the first fallback into a temporary and
   published only when complete (a mutex and an atomic pointer), so concurrent queries share
   a finished tree (issue #15). A build that throws `std::bad_alloc` publishes nothing: that
   query uses the exact scan and a later one retries (review of #28; `std::call_once` kept
   partial state, and on MinGW a retry after a throwing `call_once` hangs). It returns the face an
   exact scan would: the smallest index among the faces, whose boxes contain the point,
   that contain it. A degenerate point can still meet O(n) boxes, but typically meets a
   few. `Options::index_fallback = false` restores the scan (the tests' reference), and
   `RayShooter::locate_stats()` counts fallbacks and the faces they test.

## 7. The walk

The walk never computes an intersection point. At each step it uses two exact signs:
- which side of the ray's line each mesh vertex is on;
- for vertices on that line, their position along the ray.

Its rules are:
- **Proper triangles:** the exit is the unique edge whose endpoints are on the right
  and then the left of the ray, in counterclockwise order, or the vertex between them.
- **Flat faces:** the exit is the other edge whose endpoints are on opposite sides.
- **At a vertex:** a binary search over the vertex's counterclockwise fan finds the
  sector containing the direction. Exact angle comparisons are made relative to the
  fan's first edge.
- **Along an edge:** a direction exactly along a fan edge moves along that edge.
- **Leaving at a vertex:** at a polygon vertex, a direction outside the closed interior
  angle ends the walk.

A face entered through an edge shares that edge's two endpoints with the face before,
and the ray is the same, so their side signs are carried over and only the third vertex
is tested (issue #13): one exact side test per face crossed instead of three. A face
entered from a vertex, or a start, tests all three. The state is local to the query.
`RayHit::side_tests` counts the tests; `MeshWalker::set_reuse_sides(false)` is the
reference walk for the tests, which must give identical hits.

Only the final answer is a quotient. `MeshWalker<FT>` is templated on the number type,
so the walk can run with exact algebraic numbers for the source and direction. The
public class uses rationals.

## 8. Certificate

`Mesh::finalize` checks, exactly:
- proper faces are counterclockwise;
- every flat face is a segment with exactly one interior middle vertex;
- each polygon edge appears once, with no twin, and every other edge appears once in
  each direction;
- every vertex link is a single fan: closed for Steiner points, open for polygon
  vertices;
- V − E + F = 1;
- the proper faces' areas sum to the polygon's area.

These make the mesh a counterclockwise simplicial disk whose boundary is the simple
polygon. By the degree argument, every interior point is then covered exactly once.

## 9. Visibility polygons (Joe and Simpson)

`visibility.hpp` implements Algorithm 1 of the report CS-87-03: the procedure VISPOL
and its procedures LEFT, RIGHT, SCANA, SCANB, SCANC and SCAND, with every case label
(V1)–(V3), (L1)–(L4), (R1)–(R4), (A1)–(A3), (B1)–(B2), (C1) and (D1) marked in the code.

The viewpoint is a polygon vertex, which the report's Section 5 covers:
- vertices are relabelled v_0 = successor, …, v_n = predecessor;
- polar angles are measured from the direction z→v_0;
- θ(v_n), the interior angle at z, replaces 2π in (V3) and SCANB.

Angular displacements are kept exactly as a stack-aligned pair (whole turns, direction)
and updated with formula (1.1) from the sign of each turn. Intersection points are exact
rationals.

**Viewpoints where V0 fails — O(n) extension** (issue #2): Algorithm 1 is extended to
handle equal polar angles around the viewpoint (collinear vertices and radial edges) in
the same O(n) pass, without any O(n log n) V0 pre-check or O(n^2) fallback:
- **(V3) and (V3-eq):** when LEFT steps onto or past the ray θ(v_n), `(V3)` clamps an
  edge crossing θ(v_n) or pops a vertex past a stack point already on θ(v_n) and enters
  SCANB; `(V3-eq)` handles a vertex already on θ(v_n) (inward radial step stays in LEFT,
  convex CW turn enters RIGHT, otherwise SCANB).
- **LEFT radial ties:** edges along the current ray (`turn(z, v_i, v_{i+1}) == 0`) are
  pushed directly in LEFT.
- **RIGHT ties:** when α(v_i) matches a maximal contiguous same-ray run `S[tie_lo..tie_hi]`,
  an inward run is kept intact, while an outward run is truncated to its prefix strictly
  closer than v_i (retaining the next farther stack point as the far endpoint if `(R3)`
  or a radial step follows into SCANC/RIGHT). Crossing an outward window at v_i into
  α < α(v_i) enters SCAND like `(R4)`; returning through an outward window in SCANC pops
  its far endpoint and enters SCAND.
- **SCAN grazing and radial edges:** SCANA (tracking both `ray_hi` and `ray_lo = ray_hi - 1 turn`
  and re-anchoring onto `ray_hi` on `(A1)`/`(A2)`), SCANB, SCANC, and SCAND handle
  vertices landing directly on the target ray or open window: reflex grazing bounces push
  the vertex onto S and keep scanning, convex bounces shorten the window or enter SCAND,
  and radial edges along the target ray advance monotonically without double-scanning.
- **`hidden` pass in O(n):** a single linear sweep over maximal same-ray runs of the final
  chain marks every polygon vertex (excluding z's two neighbours) strictly behind the
  nearest endpoint of its run as `hidden`.

**Independent O(n^2) oracle** (issue #1): `detail::visibility_general` is retained as an
independent exact reference algorithm selectable via `VisibilityMode::General`:
1. Sort the directions from z to the other vertices in the closed interior angle at z,
   counterclockwise from z→v_0, merging equal directions.
2. Between two consecutive directions no vertex is seen, so one edge is the first hit: found
   with an exact first-hit test along a direction strictly between them (their sum, or a
   quarter turn when they are at least pi apart).
3. At each direction, the first-hit edges of the gaps before and after meet the ray at
   `before` and `after` (v_0 and v_n at the ends). If they coincide the boundary passes there,
   a chain point only at a vertex. Otherwise the chain runs along the ray from one to the
   other, through the vertices on that stretch in order of distance.
4. A chain vertex with a nearer boundary point on its own ray is marked `hidden`: on the
   boundary of the visible region's closure, but not visible (the strict definition).

`VisibilityMode` chooses per call: `Auto` takes the direct O(n) shortcut on strictly convex
polygons (`SimplePolygon::strictly_convex()`, issue #14) and runs tie-safe Algorithm 1
directly in O(n) otherwise (no V0 sort); `AssumeGeneralPosition` runs tie-safe Algorithm 1
directly in O(n) without the convex shortcut; `General` runs the O(n^2) oracle.
`visibility_general_position(P, z)` remains available as a helper for callers that want to
test V0 explicitly. Geodesics take the same convex shortcut: `GeodesicOracle::path` returns
the chord for adjacent vertices (their edge) and for any pair on a strictly convex
polygon, with no sleeve; `funnel_path` is the funnel for every pair (the tests'
reference).

**Tests** (`test_visibility`):
- The corpus includes histogram and lattice polygons, two floor plans, multi-turn
  rectilinear spirals, aligned combs, a diagonal staircase, and targeted grazing/radial-tie
  regressions, plus an 804-vertex non-V0 aligned comb scaling check.
- Every viewpoint (both V0 and non-V0) is checked against the brute force (visible vertices,
  labels, order, monotonicity along each sight line, first boundary point along random and
  vertex directions), against `edges_scanned <= n`, and for exact chain equality with the
  independent `VisibilityMode::General` O(n^2) oracle.
- Planted bugs: never marking vertices hidden gives 77 failures, stopping at the first
  vertex on a sight line 3,604, and listing a sight line's vertices in the wrong direction 2.

## 10. Preprocessing cost

The paper's preprocessing is O(n). Here it is O(n log n) for the triangulation and
point location (expected for the latter). The geodesic and tangent stages are not
proven to be near-linear here:
- each geodesic costs time linear in its sleeve;
- the tangent stage uses local search plus an exact check.

The measured build times grow close to linearly on the benchmark families (convex:
2.0 s at n = 16,384, star and comb: 3–6 s). The query cost does not depend on any of
this.
