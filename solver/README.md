# Portable ISO C++17 Solver (`solve_fixed.cpp.gz`)

`solve_fixed.cpp.gz` is a clean, warning-free ISO C++17 repair of `archive/solve.cpp` (plus a Lorentz-boosted continuum BGK quadrature mode).

## Build

```bash
gzip -dc solver/solve_fixed.cpp.gz > /tmp/solve_fixed.cpp
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror /tmp/solve_fixed.cpp -o /tmp/solve_fixed
```

## Defects repaired relative to `archive/solve.cpp`

| Defect in `archive/solve.cpp` | Repair in `solve_fixed.cpp.gz` |
|---|---|
| Non-portable `#include <bits/stdc++.h>` and `M_PI` | Standard C++17 headers only; `constexpr double kPi` |
| `atoi(getenv("RUNS"))` null-pointer dereference UB when `RUNS` unset | Guarded `std::getenv` with validated default `2048` |
| Unguarded `stoi`/`stod` and unchecked output stream | Strict full-string parsing and `std::runtime_error` on bad I/O |
| `setprecision(9)` output truncation | Configurable `--prec=17` (default) or `--prec=9` for legacy replay |
| Endpoint gradient zeroing (`grad[0] = grad[N-1] = 0`) | Optional analytical `--exact-grad=1` |
| Rounded golden ratio `0.61803398875` | Optional `--exact-phi=1` |
| Omitted `dT/dx` Liouville source term when `heat = 1` | Optional `--include-dT=1` |
| Fixed wall-frame `(p <= 12, mu in [0.02, 0.98])` cutoff causing exponential turnover as `v -> 1^-` | `--mode=bgk_continuum` using exact fluid rest-frame Lorentz-boosted composite Gauss-Legendre quadrature over full solid angle `mu' in [-1, 1]` split at the grazing surface `pz = 0` |
| Non-deterministic OpenMP scheduling overhead | Single-threaded deterministic replay preserving exact `mt19937_64` seed `1000003*pc + rep` |

## Scope note

`solve_fixed.cpp.gz` strictly addresses the archived dimensionless relaxation-time model and its exact continuum straight-line BGK limit. Exact Liouville characteristic conservation (including classical reflection), collisionless Bödeker–Moore pressure, and bag-model hydrodynamics are independently verified in `scripts/theorems_verify.py`.
