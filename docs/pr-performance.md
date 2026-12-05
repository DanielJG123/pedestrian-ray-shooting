# PR performance comparisons

The PR performance workflow compiles `tools/benchmark_pr.cpp` against the base and head headers with the same Release flags and dependency installation. Both builds use the benchmark and fixtures from GitHub's PR merge snapshot, so older branches can be compared even when their head predates the benchmark. Benchmark changes in the PR apply to both sides of that comparison.

Five interleaved processes per revision report medians for two workloads:

- **Ray shooting:** mesh construction time, time per vertex ray, and faces or edges visited per ray.
- **Vertex visibility:** polygon construction time and the total time for `visibility_from_vertex` in `Auto` mode at every vertex. The fixtures are aligned combs with 132 and 260 vertices, a 130-vertex rectilinear histogram, a 128-vertex star in general position, and a 64-vertex convex polygon.

For each visibility fixture the report shows the total chain points and hidden points. The job checks those counts and a checksum of the ordered chains (exact rational coordinates, vertex and edge IDs, and hidden flags) across all repeats and both revisions. Checksum calculation runs outside the timed section. The artifact contains every sample, including checksums, alongside the commit IDs, compiler, CPU and GMP version.

Timing changes are reported for investigation. A visibility checksum mismatch or an incompatible base build fails the comparison. The separate CI test suite checks correctness against reference implementations.

To compare two source trees with a Linux C++17 compiler and GMP installed, put them in `base/` and `head/`. Check out the revision containing the benchmark and fixtures in `harness/` (for example, the PR merge snapshot), then run from their parent directory:

```sh
mkdir -p results
for revision in base head; do
  g++ -std=c++17 -O3 -DNDEBUG -I"$revision/include" -Iharness/tests \
    harness/tools/benchmark_pr.cpp -o "results/$revision" -lgmpxx -lgmp
done
BASE_SHA=$(git -C base rev-parse HEAD) HEAD_SHA=$(git -C head rev-parse HEAD) \
  GITHUB_STEP_SUMMARY=results/summary.md python3 harness/tools/compare_pr_benchmark.py
```
