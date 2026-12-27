# Ariadne STL

[![Format](https://github.com/ariadne-cps/stl/actions/workflows/format.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/format.yml)
[![macos](https://github.com/ariadne-cps/stl/actions/workflows/macos.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/macos.yml)
[![ubuntu](https://github.com/ariadne-cps/stl/actions/workflows/ubuntu.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/ubuntu.yml)
[![win](https://github.com/ariadne-cps/stl/actions/workflows/win.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/win.yml)
[![sanitizers](https://github.com/ariadne-cps/stl/actions/workflows/sanitizers.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/sanitizers.yml)
[![coverage](https://github.com/ariadne-cps/stl/actions/workflows/coverage.yml/badge.svg)](https://github.com/ariadne-cps/stl/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/ariadne-cps/stl/branch/main/graph/badge.svg)](https://codecov.io/gh/ariadne-cps/stl)

Ariadne STL is the standalone C++20 Signal Temporal Logic module of [Ariadne](https://github.com/ariadne-cps/ariadne/blob/main/doc/structure.md). It provides bounded future STL formulas, signal interfaces and approximate and validated monitoring. Its direct functional dependency is [Symbolic](https://github.com/ariadne-cps/symbolic).

## Features

- Exact rational bounded closed time intervals, immutable shared formula trees, and symbolic and functional atomic predicates with strict or non-strict inequalities.
- Boolean connectives and G/always, F/eventually, U/until, R/release; structural identity, temporal horizon, negation normal form and named variables.
- Approximate and validated signal interfaces for integer-step, irregularly sampled and continuous physical time, using points and abstract compact sets respectively, with validated state and scalar ranges over observed time windows.
- Qualitative satisfaction and quantitative robustness monitoring of sampled and continuous-time signals, with validated enclosures, sampled traces and uniform continuous-time query intervals.
- Independent standard and smooth quantitative semantics, evaluated in approximate or validated arithmetic; separate conservative enclosures including smoothing bias.
- Reverse-mode state sensitivities of conventional smooth robustness, with approximate gradients and validated gradient enclosures.
- C++ and Python interfaces.

Validated continuous-time monitoring uses interval observation enclosures to account for all intervening times; sampled monitoring considers only the supplied sample times. Smooth monitoring of continuous signals uses a finite relative-delay grid; validated evaluation encloses the same smooth grid objective as approximate evaluation. Separate smoothing enclosures cover both standard and smooth grid robustness, not full continuous-time extrema. Until uses an inclusive prefix, and Release is its negation dual. See [the design documentation](doc/stl_design.md) for semantic conventions.

## Build

```bash
git clone --recurse-submodules https://github.com/ariadne-cps/stl.git
cd stl
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel --target everything
ctest --test-dir build --output-on-failure
```

With a compatible Python development environment, the standalone build produces `pyariadne_stl`, composed with the underlying Symbolic bindings.

Python monitoring inherits the precision of the supplied trace. Scalar `robustness` and `smooth_robustness_enclosure` return the corresponding concrete DP or MP scalar, without conversion. Quantitative traces and gradients are read-only sequence-like results with `precision()` (also for empty results), indexing, slicing, iteration and `len()`. Use `values()` or `list(result)` for a detached Python list; these replace the former plain-list return type.

## Tutorials

Standalone C++ and Python tutorials are available in [tutorial/](tutorial/).

## Contribution guidelines

Contact Luca Geretti (luca.geretti@univr.it).
