---
paths:
  - "src/**/*.hpp"
  - "src/**/*.cpp"
---

# Numerics and Performance

## Type alias suffixes

Vector/matrix aliases encode the scalar with a suffix, declared with `using` (never macros):

| Suffix | Scalar                 | Example           |
| ------ | ---------------------- | ----------------- |
| `s`    | `float`                | `Vec2s`, `Mat33s` |
| `d`    | `double`               | `Vec2d`, `Mat33d` |
| `c`    | `std::complex<float>`  | `Vec2c`           |
| `z`    | `std::complex<double>` | `Vec2z`           |

## Memory

- Stack storage for small fixed-size objects; document SIMD alignment with `alignas`.
- PMR variants (`basjoo::math::pmr`) for localized allocation arenas in hot code.

## Hot paths

- No virtual dispatch or `std::function` in tight numerical kernels unless a benchmark justifies it; prefer templates or function pointers.
- `[[using gnu: always_inline, leaf, hot]]` only after profiling.
- Validation and sizing at compile time (`constexpr`, `if constexpr`, concepts); cheap runtime parameter checks go through `BASJOO_CHECK_PARAMS`, not ad-hoc bounds tests.

## SIMD and BLAS/LAPACK

- Guard SIMD with feature macros (`__SSE2__`/`_M_X64`, `__SSE3__`, `__SSE4_1__`, `__AVX__`, `__AVX2__`, `__AVX512F__`, `__AVX512VL__`, `__AVX512DQ__`, `__ARM_NEON`, …) and always keep a scalar fallback. MSVC defines no SSE3/SSE4.1 macros, so pair them with `__AVX__` (`__SSE3__ || __AVX__`). Put intrinsics under `if !consteval`: constant evaluation runs the scalar code. Declare the pointers and registers of a branch inside it, so that a build without that instruction set has no unused variables; declarations that several branches share stay before them, marked `[[maybe_unused]]`, so that a target with no SIMD branch at all (riscv64, for one) builds warning-free.
- OpenBLAS is always built and `blas_lapack` linked in both build systems; `BASJOO_USE_BLAS_LAPACK` only names the backend (`Netlib` and `MKL` fail at configure time until implemented). Whether code calls BLAS or LAPACK is the `bool Blas = false` template parameter of `MatrixBase` and `VectorBase` (`euclidean`, `euclideanSqr`, `dot`, `orthogonalTo`) and the `bool Lapack = false` one of `LuDcmp` and `QrDcmp`, tested with `if constexpr`. The backend runs only outside constant evaluation and only for `float`, `double` and their complex types; everything else falls through to plain loops, written once after the backend branch, with no SIMD. `Matrix` and `Vector` derive the `false` bases: switching BLAS on means editing their class heads.
- `Vec2`, `Vec3`, `Mat22`, `Mat33` and `Quaternion` never call BLAS: their norms, inner products and products are SIMD intrinsics written inline in each member, overriding the base members of the same name.
- On GCC these intrinsics do more than vectorize: they read and write each object whole. GCC's scalar code often writes an object element by element and then reads it with one wide load (a copy, a SIMD kernel); the CPU cannot forward several narrow stores to one wide load and stalls for 15–20 cycles, nor the upper half of a 256-bit store to a narrower load that follows it. Clang keeps such objects in registers. So do not drop a kernel without benchmarking both compilers (`out/dense_simd_bench`, report `developers/houchen_li/dense_simd_benchmark_report.md`), and never write a small object element by element in a hot path. On GCC the element-wise constructors assemble the object in registers and store it once, through a local `[[gnu::vector_size(...), gnu::may_alias]]` alias of the scalar (the library's only GNU vector types, under `#if defined(__GNUC__) && !defined(__clang__)`); `Mat33<float>` stores 32 then 16 bytes, the widths GCC copies it with. Other compilers initialize element by element: Clang does not stall there, and assembling the object in registers only slows it down.
- `math/dense/dense_lanes.hpp` holds element-wise kernels only (`DenseArithmeticBase`, conjugation, equality); reductions and products do not belong there. The kernels take any alignment; heap storage defaults to `basjoo::common::kSimdAlignment`, so pass an alignment only where no default exists.
- Low-level math code (the dense kernels and their SIMD branches) uses no lambdas and no single-use helper functions: expand the code at each use, however long it gets. A function that outgrows `.clang-tidy`'s size or cognitive-complexity thresholds is wrapped in `NOLINTBEGIN`/`NOLINTEND` for exactly the checks it exceeds.
