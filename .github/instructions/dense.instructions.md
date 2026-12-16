---
applyTo: "src/basjoo/math/dense/**"
paths:
  - "src/basjoo/math/dense/**"
---

# Dense kernels: SIMD and BLAS/LAPACK

- Dense element types are scalars only: never nest dense types (`Vec2<Vec2d>`) or relax the dense concepts. For vector-valued data, template the algorithm on the value type (`solve<V>`) or solve per component.
- `size()` and `resize(count)` count storage slots, padding included (`Vec3`: 4, `Mat33`: 12). `reshape(n)`, `reshape(rows, cols)` and `reshape(extents_type)` set the shape, reallocating a dynamic one; constructors and `assign` take the shape. A dynamic `Matrix::resize(count)` leaves one column under `layout_left` and one row under `layout_right`.
- Keep one structure and the scalar summation order across types: no per-type SIMD overrides or reordered sums for micro gains. Report such gaps instead.
- Guard SIMD with feature macros (`__SSE2__`/`_M_X64`, `__SSE3__`, `__SSE4_1__`, `__AVX__`, `__AVX2__`, `__AVX512F__`, `__AVX512VL__`, `__AVX512DQ__`, `__ARM_NEON`, …) and keep a scalar fallback. MSVC defines no SSE3/SSE4.1 macros: write `__SSE3__ || __AVX__`.
- Put intrinsics under `if !consteval`. Declare a branch's pointers and registers inside it; declarations shared by several branches go before them, `[[maybe_unused]]`, so targets with no SIMD branch (riscv64) build warning-free.
- BLAS/LAPACK is selected by `bool Blas = false` on `MatrixBase`/`VectorBase` (`euclidean`, `euclideanSqr`, `dot`, `orthogonalTo`) and `bool Lapack = false` on `LuDcmp`/`QrDcmp`, tested with `if constexpr`. The backend runs only outside constant evaluation and only for `float`, `double` and their complex types; everything else falls through to plain loops, written once after the backend branch, without SIMD. `Matrix` and `Vector` derive the `false` bases.
- `Vec2`, `Vec3`, `Mat22`, `Mat33` and `Quaternion` never call BLAS: their norms, inner products and products are inline SIMD in each member, overriding the base members.
- Never write a small object element by element in a hot path, and never drop a SIMD kernel without benchmarking GCC and Clang: GCC stalls when a wide load follows narrow stores. On GCC only (`#if defined(__GNUC__) && !defined(__clang__)`), element-wise constructors build the object in registers through a local `[[gnu::vector_size(...), gnu::may_alias]]` alias of the scalar and store it once (`Mat33<float>`: 32 then 16 bytes); other compilers store element by element.
- `dense_lanes.hpp` holds element-wise kernels only (`DenseArithmeticBase`, conjugation, equality). They take any alignment; heap storage defaults to `basjoo::common::kSimdAlignment`.
- Low-level kernels use no lambdas and no single-use helpers: expand the code at each use. A function over `.clang-tidy`'s size or cognitive-complexity thresholds is wrapped in `NOLINTBEGIN`/`NOLINTEND` for exactly the checks it exceeds.
