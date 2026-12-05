# Contributing and Local CI Reproduction

For installation and everyday usage, see [`README.md`](README.md).

## Building and running the full test suite

Clone the repository and configure a Release build (see
[Supported platforms & prerequisites](README.md#supported-platforms--prerequisites) for
system dependencies):

```sh
git clone https://github.com/DanielJG123/pedestrian-ray-shooting.git
cd pedestrian-ray-shooting
cmake -S . -B build-tests -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DPRS_BUILD_TESTS=ON -DCMAKE_PREFIX_PATH="${DEP_PREFIX:-}"
cmake --build build-tests
(cd build-tests && ctest --output-on-failure --no-tests=error)
```

Set `DEP_PREFIX` by platform:
- **Linux (Debian/Ubuntu):** leave unset.
- **macOS (Homebrew):** `export DEP_PREFIX="$(brew --prefix)"`
- **Windows (MSYS2 MINGW64 shell):** `export DEP_PREFIX="C:/msys64/mingw64"`

Set `PRS_TEST_SCALE=k` when running `ctest` from `build-tests` to multiply the number of
random inputs by `k` in randomized tests (`test_stabbing` raises its largest polygon size `k`-fold while keeping
200 random rays per polygon). Continuous integration runs the default suite on every push
and pull request, plus a 4× run weekly.

## Reproducing the Windows MSYS2 CI check locally

From an MSYS2 **MINGW64** shell (with `mingw-w64-x86_64-gcc`, `mingw-w64-x86_64-cmake`,
`mingw-w64-x86_64-ninja`, and `mingw-w64-x86_64-gmp` installed) inside a checkout of
`pedestrian-ray-shooting`:

```sh
mingw="$(cygpath -m /mingw64)"
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DPRS_BUILD_TESTS=ON -DPRS_BUILD_TOOLS=ON -DCMAKE_PREFIX_PATH="$mingw"
cmake --build build
(cd build && ctest --output-on-failure --no-tests=error -j 4 \
  -R '^(test_polygon|test_semantics|test_collinear|test_visibility|test_field_ray_shooter)$')
./build/example_basic

prefix="$(cygpath -m "${TMPDIR:-/tmp}/prs-install")"
relocated="$(cygpath -m "${TMPDIR:-/tmp}/prs-relocated")"
rm -rf "$prefix" "$relocated"
cmake --install build --prefix "$prefix"
mv "$prefix" "$relocated"
cmake -S tests/package_consumer -B build/package-consumer -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$relocated;$mingw"
cmake --build build/package-consumer
(cd build/package-consumer && ctest --output-on-failure --no-tests=error)
```

## Packaging and PR performance checks

- To generate the relocatable CMake release archive locally from a configured source build
  (`-DPRS_BUILD_TESTS=OFF -DPRS_BUILD_TOOLS=OFF`), run:

  ```sh
  cpack --config build/CPackConfig.cmake
  ```

- To reproduce PR performance comparisons locally, see
  [`docs/pr-performance.md`](docs/pr-performance.md).
