---
applyTo: "src/**/*.hpp,tests/**/*.cpp"
paths:
  - "src/**/*.hpp"
  - "tests/**/*.cpp"
---

# Serialization (zpp_bits, from `deps/zpp_bits/`)

- Default: `friend zpp::bits::access; using serialize = zpp::bits::members<N>;`. Drop the `friend` when all members are public.
- Asymmetric cases (derived fields rebuilt on load, deleted copy/move constructors) write a hook: a free `serialize(auto& archive, ...)` in the type's namespace when all members are public, otherwise `static constexpr auto serialize(auto& archive, auto& self) -> zpp::bits::errc`.
- Every serializable type gets a round-trip test: serialize, deserialize, compare (`doctest::Approx` for floats).

## `pro::proxy<Facade>` wrappers

Reference: `src/basjoo/math/curves/curve_proxy.hpp`.

- Enable RTTI with `pro::skills::rtti<typename pro::facade_builder::...>::build`; the `typename` is required.
- Put the `PRO_DEF_MEM_DISPATCH` dispatches in `detail::<proxy>` (`detail::curve`), so that proxy headers can share a translation unit.
- Reach `proxy_typeid`/`proxy_cast` only through `*self`. `proxy_cast<T>(...)` returns `T*`, so pass `T`.
- List the concrete types in the proxy's header, tagged by `enum class ...Tag : std::uint8_t` (`UPPER_SNAKE_CASE`, no `k`). Declaration order is the wire format: append only, never reorder.
- Write two ADL `serialize` overloads, `const&` (output) and `&` (both directions via `if constexpr` on `archive_type::kind()`), duplicating the output logic instead of sharing a helper.
- Round-trip tests also check the reconstructed type with `proxy_typeid`.
