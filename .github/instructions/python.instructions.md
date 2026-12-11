---
applyTo: "**/*.py,**/*.pyi,pyproject*.toml,uv.lock,src/basjoo/_core.cpp,src/basjoo/*_nb.cpp,deps/python/**,deps/nanobind/**"
paths:
  - "**/*.py"
  - "**/*.pyi"
  - "pyproject*.toml"
  - "uv.lock"
  - "src/basjoo/_core.cpp"
  - "src/basjoo/*_nb.cpp"
  - "deps/python/**"
  - "deps/nanobind/**"
---

# Python and bindings

- Always pass `--no-sync` to `uv run` (`uv run --no-sync ruff format`, likewise for `ruff check`, `pyright` and `pytest`). With `package = true`, a syncing `uv run` builds the project through scikit-build-core into `out/build/linux-gcc-x64` with a temporary Python and breaks that cache; repair it with `cmake --preset linux-gcc-x64 -DPython_EXECUTABLE=$PWD/.venv/bin/python`.
- Create the environment with `uv venv --system-site-packages`, then `uv sync --no-install-project`.
- Runtime dependencies go in `[project.dependencies]`, tooling in the `dev` group (`uv add`, `uv add --dev`); commit `uv.lock`. With a mirror index configured, lock with `UV_DEFAULT_INDEX=https://pypi.org/simple uv lock`.
- `src/basjoo/` holds both the C++ sources and the Python package (xmake-python accepts only that layout). CMake and xmake build `_core` there against `.venv/bin/python`. `nanobind.stubgen` generates `_core.pyi` and `py.typed`; never edit them.
- `pyproject.toml` is a symlink to `pyproject.cmake.toml`. Switch to xmake-python with `ln -sf pyproject.xmake.toml pyproject.toml`, never `cp`, which writes through the link. The shared `[project]`, `[dependency-groups]` and `[tool.*]` sections of the two files are kept identical by hand.
- `_core` and nanobind always build with `-fno-sanitize=address,undefined` on GCC and Clang (CMake `target_compile_options`, xmake `on_config` with `{force = true}`), so importing never needs a preloaded sanitizer runtime.
