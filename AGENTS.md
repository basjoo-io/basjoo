# AGENTS.md — basjoo

basjoo is a header-mostly **C++23** math library for autonomous driving and robotics (dense and sparse linear algebra, splines, convex optimization, bicycle and quadrotor planning and control) with **nanobind** Python bindings. Path-scoped rules live in `.github/instructions/`; Claude Code reads them through the `.claude/rules` symlink.

## Layout

- `src/basjoo/` holds the C++ code and the Python package. Modules: `common` (FSM, logging, allocators), `math` (dense, sparse, curves, functions, mdfunctions, fft, chebyshev), `cvxopm` (QP and unconstrained solvers), `bicycle`, `quadrotor`.
- Dependencies run `common → math → cvxopm → bicycle`; `quadrotor` depends on `math` and `cvxopm`. Namespaces follow the directories, with `detail` for internals and `pmr` for polymorphic-allocator variants.
- `tests/basjoo/` mirrors `src/basjoo/`; `cmake/` and `xmake/` hold toolchains and helpers; `deps/` has one fragment per third-party package.

## Commands

```bash
uv venv --system-site-packages && uv sync --no-install-project   # once: .venv with nanobind
cmake --preset linux-gcc-x64 && cmake --build --preset linux-gcc-x64 && ctest --preset linux-gcc-x64
```

Presets: `linux-{gcc,clang}-x64`, `darwin-{gcc,clang}-arm64`, `windows-msvc-x64`, with build trees in `out/build/<preset>`. The devcontainer (GCC 16, Clang 22) is the reference environment.

## Verification

Run the cheapest level that covers the change, and say what you skipped. A test's target and ctest name is `test_<module>_<file stem>`.

- **L0, while iterating (default):** `cmake --build --preset linux-gcc-x64 --target <tests>`, then `ctest --preset linux-gcc-x64 -R <regex>`.
- **L1, before a commit:** `cmake --build --preset linux-gcc-x64 && ctest --preset linux-gcc-x64`.
- **L2, only when the user asks.** List the checks the change calls for:
  - check-params (code under `BASJOO_CHECK_PARAMS`): `cmake --preset linux-gcc-x64 -B out/build/linux-gcc-x64-check -DCMAKE_BUILD_TYPE=Debug -DBASJOO_CHECK_PARAMS=ON`, then `cmake --build out/build/linux-gcc-x64-check -j 8` and `ctest --test-dir out/build/linux-gcc-x64-check`. Debug also enables ASan and UBSan, and with more jobs the build can exhaust memory.
  - Clang (SIMD or compiler-specific code): the `linux-clang-x64` preset.
  - xmake (build files, `deps/`): `xmake f -m release && xmake build && xmake test`.
  - clang-tidy on the changed lines: `git diff -U0 | /usr/lib/llvm-22/share/clang/clang-tidy-diff.py -p1 -path out/build/linux-clang-x64`. GCC's compile database has flags clang-tidy rejects.
  - Where the Clang toolchain is incomplete (no `flang`, or no LLVM `libunwind`), skip the Clang build and clang-tidy.
  - pytest (bindings): `uv run --no-sync pytest`. A bare `uv run` rebuilds `out/build/linux-gcc-x64` with a temporary Python.

## Done means

1. Tests added or updated, and the verification level above passes.
2. CMake and xmake changed together (targets, deps, options).
3. Touched files formatted: `clang-format -i`, `uv run --no-sync ruff format`.
4. If commands, options or layout changed: this file, `.github/instructions/`, `README.md` and `README.zh-CN.md` updated.

## Policies

- New C++ files copy the Doxygen header of a sibling file and update `@file`, `@brief` and `@date`. Python files start with `# Copyright (c) YYYY basjoo development team. All rights reserved.`
- `TODO(github_username): ...` with a real username.
- Dependencies only through CPM/vcpkg (C++) or uv (Python).
- No demos, sample apps or unrequested documentation files.

## Working style

- When a request has several readings, say so and ask; state your assumptions.
- Keep diffs surgical: no unrequested features, abstractions, refactors or reformatting.
- Mention unrelated dead code instead of deleting it; remove only what your change orphaned.
- Decide how you will verify a change before making it.
- For a task with several steps, keep short notes in `out/notes/` (Claude Code: `out/notes/$CLAUDE_CODE_SESSION_ID.md`, re-injected after compaction): files changed, errors under investigation with exact messages, decisions, next steps, failed attempts. Update them at each milestone.
