---
applyTo: "src/**/*.hpp,src/**/*.cpp,tests/**/*.cpp"
paths:
  - "src/**/*.hpp"
  - "src/**/*.cpp"
  - "tests/**/*.cpp"
---

# C++ conventions

- Naming: namespaces, public members and local type aliases `snake_case`; classes, enums and template parameters `PascalCase`; functions `camelCase`; private members `m_snake_case`; constants `kPascalCase`; enumerators `UPPER_SNAKE_CASE`; macros `BASJOO_UPPER_SNAKE`.
- Interfaces that mirror the standard library (mdspan, containers, `std::linalg`) keep its `snake_case`: `data_handle`, `get_allocator`, the `DenseLanes` `LaneRegister` operations.
- Vector and matrix aliases end in their scalar, declared with `using`: `s` float, `d` double, `c` `std::complex<float>`, `z` `std::complex<double>` (`Vec2d`, `Mat33s`).
- Trailing return types on new functions: `auto norm(const Vec& v) noexcept -> double;`.
- A `requires` clause goes on its own line right after the template parameter list. A trailing `requires` is only for code without a template head. Never add a dummy `template <typename = void>`; append conditions to an existing head clause with `&&`.
- Prefer an abbreviated constrained parameter (`std::sentinel_for<It> auto last`) when it is named once and one existing concept constrains it. Don't invent a concept for this.
- Classes are `final` unless designed for inheritance.
- Include order: the header under implementation or test, standard library, third-party, `"basjoo/..."` with the full path; in tests, doctest last.
- When a type's members depend on a trait specialization, include the full definition of every specialization reachable under its constraint. Trait headers usually only forward-declare.
- Runtime parameter checks go through `BASJOO_CHECK_PARAMS`, not ad-hoc bounds tests.
- `noexcept` means that no instantiation throws, `std::bad_alloc` included. A function that allocates for dynamic sizes is `noexcept` only for fixed ones, stated in the library's terms: `N != std::dynamic_extent`, `rank_dynamic() == 0`, `std::is_nothrow_copy_constructible_v<T>`. A condition may be weaker than exact, never stronger. Iterators and ranges taken as arguments are assumed not to throw; callables are not (`std::is_nothrow_invocable_r_v`).
- A function whose only throw is a `BASJOO_CHECK_PARAMS` check is `noexcept(!BASJOO_CHECK_PARAMS)`, and its callers inherit the condition. A caller whose arguments always pass the check stays `noexcept`: it builds a fixed result from the allocator constructor, or puts `// NOLINTNEXTLINE(bugprone-exception-escape): <reason>` on the line above the declaration.
- Defaulted and deleted functions carry no exception specification: the compiler deduces it.
- A facade convention carries the weakest condition among the types it proxies.
- Models keep members, constructor parameters, accessors and `BASJOO_CHECK_PARAMS` checks in one order: body parameters (quadrotor: mass, `height`, inertia, drag), then control bounds, then environment parameters such as gravity, last and defaulted. Name coefficients after the body axes (`m_dxx`, `drag_xx()`). A new parameter takes the same slot in all four places.
