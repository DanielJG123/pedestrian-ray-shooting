# PR performance comparisons

The PR performance workflow compiles `tools/benchmark_pr.cpp` against the base and head headers with the same Release flags and dependency installation. Both builds use the benchmark and fixtures from GitHub's PR merge snapshot, so older branches can be compared even when their head predates the benchmark. Benchmark changes in the PR apply to both sides of that comparison.

Five interleaved processes per revision report median mesh construction time, time per vertex ray and faces or edges visited per ray. The run summary includes both commit IDs. The artifact contains every sample and the compiler, CPU and GMP version.

The job reports changes for investigation. Correctness is checked by the separate CI workflow. A missing or incompatible base build fails the comparison visibly.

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
