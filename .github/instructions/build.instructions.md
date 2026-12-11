---
applyTo: "**/CMakeLists.txt,**/*.cmake,**/xmake.lua,xmake/**,deps/**,CMakePresets.json,.github/workflows/**,.devcontainer/**"
paths:
  - "**/CMakeLists.txt"
  - "**/*.cmake"
  - "**/xmake.lua"
  - "xmake/**"
  - "deps/**"
  - "CMakePresets.json"
  - ".github/workflows/**"
  - ".devcontainer/**"
---

# Build system (CMake + xmake)

CMake with presets is primary and xmake a full alternative: every target, option and flag exists in both, and changes land in both in the same commit.

- Targets use the `cmake/utils.cmake` helpers `basjoo_cxx_library` (creates `basjoo::NAME`), `basjoo_cxx_module` and `basjoo_cxx_test`. xmake mirrors each target under the same name; tests use the `basjoo.cxx.test` rule from `xmake/rules.lua`.
- Each xmake target adds its own include root relative to its `xmake.lua` (e.g. `add_includedirs("../..")`); there is no project-wide one.
- Keep `DEPS` in sync with `#include`: a new project or third-party include goes into `DEPS`/`add_packages` in `CMakeLists.txt` and `add_deps`/`add_packages` in `xmake.lua`. A stale list often builds through transitive includes and breaks on a clean configure.
- Third-party packages: one fragment per package in `deps/<package>/`, `CMakeLists.txt` (`CPMAddPackage`, pinned URL and hash) and `xmake.lua` (xrepo). Never call `CPMAddPackage` from a leaf `CMakeLists.txt`. Sources cache in `third_party/`.
- Compiler flags live only in `cmake/toolchains/<preset>.cmake` and `xmake/toolchains/<preset>.lua`, identical and in the same order. Release builds use `-O2` (xmake pins `set_optimize("faster")`). Debug and RelWithDebInfo enable ASan and UBSan on GCC and Clang.
- OpenBLAS is always built and `blas_lapack` always linked; `BASJOO_USE_BLAS_LAPACK` only names the backend (`Netlib` and `MKL` fail at configure time until implemented).
- Options are CMake `BASJOO_FOO` and xmake `basjoo_foo` (`BUILD_SHARED_LIBS` is `--kind`): `BUILD_TESTING` (ON), `CHECK_PARAMS` (OFF), `USE_BLAS_LAPACK` (OpenBLAS), `USE_BOOST_UNORDERED` (ON), `ENABLE_INSTALL` (ON), `BUILD_SHARED_LIBS` (OFF).
- The CI workflows build and test with both CMake and xmake. A new option goes into the matrix, the job name, the ccache key and both configure steps.
- `.devcontainer/devcontainer.json` pins the compiler, CMake and xmake versions, and the image tag encodes them: bump it when they change.
