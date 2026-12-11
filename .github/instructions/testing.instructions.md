---
applyTo: "tests/**"
paths:
  - "tests/**"
---

# Tests (doctest)

- Exactly one TU per test binary defines `DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN`, or `DOCTEST_CONFIG_IMPLEMENT` with a custom `main`, before including `doctest/doctest.h`.
- A custom `main` leaves doctest's flags to doctest: call `allow_unrecognised_options()` on the `cxxopts::Options` and pass the original `argc`/`argv` to `doctest::Context`, never `result.unmatched()`. Define long options only: a short `h` matches inside `-tc=Alpha`. Plotting tests take `--plot-graph` (default off).
- On Windows doctest includes `<windows.h>`: after it, don't use `near`, `far`, `ERROR`, `IGNORE`, `INFINITE`, `DELETE`, `IN`, `OUT` or `OPTIONAL` as identifiers.
- Cover `float` and `double` (and complex types) with `TEST_CASE_TEMPLATE` when the algorithm is generic; use `SUBCASE` for variants of one scenario.
- Compare floating point with `doctest::Approx(x).epsilon(tol)` and an explicit tolerance.
