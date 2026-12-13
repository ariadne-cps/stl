# Ariadne STL

[![Format](https://github.com/ariadne-cps/stl/actions/workflows/format.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/format.yml)
[![macos](https://github.com/ariadne-cps/stl/actions/workflows/macos.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/macos.yml)
[![ubuntu](https://github.com/ariadne-cps/stl/actions/workflows/ubuntu.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/ubuntu.yml)
[![win](https://github.com/ariadne-cps/stl/actions/workflows/win.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/win.yml)
[![sanitizers](https://github.com/ariadne-cps/stl/actions/workflows/sanitizers.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/sanitizers.yml)
[![coverage](https://github.com/ariadne-cps/stl/actions/workflows/coverage.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/ariadne-cps/stl/branch/main/graph/badge.svg)](https://codecov.io/gh/ariadne-cps/stl)

Ariadne STL is the standalone C++20 Signal Temporal Logic module of [Ariadne](https://github.com/ariadne-cps/ariadne/blob/main/doc/structure.md). It represents bounded future STL formulas and monitors approximate and validated sampled signals. Geometry interfaces are available transitively through Function. Its only direct functional dependency is [Symbolic](https://github.com/ariadne-cps/symbolic).

## Features (P01–P02)

- Exact rational bounded closed time intervals, immutable shared formula trees, symbolic and positional functional atoms with strict or non-strict inequalities.
- Boolean connectives and G/always, F/eventually, U/until, R/release; structural identity, horizon, negation normal form and named variables.
- Separate ApproximateTag and ValidatedTag signal interfaces for integer-step, irregular sampled and continuous physical time; points or abstract Geometry compact sets.
- Qualitative, quantitative and validated interval monitoring, including robustness and satisfaction traces over the available horizon.
- C++ and Python interfaces, tests and standalone tutorials.

**Temporal monitoring currently uses finite sample domains only:** validated monitoring bounds the robustness of admissible values at sampled times. It does not certify continuous-time behavior between them. Until uses an inclusive safety prefix, and Release is its negation dual. See [the design journal](doc/stl_design.md) for precise conventions.

## Layout and build

Public headers: `include/stl` and `include/ariadne-stl.hpp`; implementations: `src`; C++ tests: `tests`; Python bindings and tests: `python`; standalone C++ and Python tutorials: `tutorial/`.

```bash
git clone --recurse-submodules https://github.com/ariadne-cps/stl.git
cd stl
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel --target everything
ctest --test-dir build --output-on-failure
```

With a compatible Python development environment, the standalone build produces `pyariadne_stl`, composed with the underlying Symbolic bindings. In the complete Ariadne build, the same API is available from `pyariadne` once the dependency is integrated.

## Example

```cpp
using namespace Ariadne;
RealVariable x("x");
auto safe = predicate(RealExpression(x) > 0);
auto goal = predicate(RealExpression(x) >= 2);
auto specification = U(safe, goal, {0, 5});
```

## Contribution guidelines

Contact Luca Geretti (luca.geretti@univr.it).
