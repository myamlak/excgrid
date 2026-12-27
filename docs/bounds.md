# Guaranteed bounds

A floating-point result has a rounding error, and a quadratic model of the energy neglects all higher terms. For some functionals
excgrid returns intervals that contain the exact values. They hold mathematically: every operation is rounded outwards, and the
derivatives come from the same formulas as the functional.

| Task | Header | Closed shell | Open shell |
| --- | --- | --- | --- |
| Interval for the energy density and its derivatives at a point | `xc_remainder.hpp`, `xc_spin_remainder.hpp` | `XcPointEvaluationBounds` | `XcSpinPointEvaluationBounds` |
| Bounds for the terms beyond second order | the same | `XcRemainderLowerBound` | `XcSpinRemainderLowerBound` |

The supported functionals are `slater`, `vwn5`, `vwn3`, `pw92`, `svwn`, `spw92`, `pbe_x`, `pbe_c` and `pbe`. Others return
`kUnsupported`.

## Error of an evaluation

```cpp
#include <excgrid/xc_remainder.hpp>

const auto bounds = excgrid::XcPointEvaluationBounds("pbe", 0.6, 0.2);   // density, |gradient|²
// bounds->energyDensity.lo <= exact value <= bounds->energyDensity.hi
```

The closed-shell functions take the total density and the square of its gradient. The difference between a computed value and the far
end of the interval is an upper limit of its error. The density must be positive.

## Terms beyond second order

Let the density change by δρ and its gradient by ∇δρ. The exact energy density along the path from the old to the new
density, minus its expansion to second order, is the remainder R₃. `XcRemainderLowerBound` bounds it from both sides for all
changes up to a given size:

```cpp
excgrid::RemainderDirection change;
change.a = 0.01;                        // |δρ| <= a
change.b = 0.02;                        // |∇δρ| <= b
change.gradNorm = std::sqrt(0.2);       // |∇ρ| at the start of the path

const auto bound = excgrid::XcRemainderLowerBound("pbe", 0.6, 0.2, change);

if (bound && bound->route != excgrid::kRemainderRouteRefused) {
    // bound->lower <= R3 <= bound->upper
}
```

**Always look at `route`:**

| `route` | Meaning |
| --- | --- |
| `kRemainderRoutePathJet` (3) | Bounds from a Taylor expansion along the path. The usual case |
| `kRemainderRouteFallback` (1) | Bounds from function values on parts of the path. Valid and wider |
| `kRemainderRouteRefused` (2) | No bounds; `lower` and `upper` are zero and mean nothing. `reason` gives the cause |

The usual cause of a refusal is a change as large as the density itself (`kRemainderReasonDensityBoundary`).

The bounds hold for every change up to the given size. Do not scale them to smaller changes; ask again with a smaller `a` and `b`.

**In an integral** multiply a lower bound with a positive weight, and use the upper bound with a negative one. The sets with 74, 230 and 266 angular
points have negative weights.

`method = kRemainderMethodCentred` in the options is an older estimate for comparison and guarantees nothing.

## Open shells

The open-shell functions take both spin densities and a change for each spin. `SpinEdgeGuard` holds the number of occupied orbitals
and the size of the orbitals at the point; with it excgrid makes sure that neither spin density can become zero on the path. An empty
spin has rank 0, density 0 and change 0.

## Version of the bounds

`XcIntervalTierVersion()` changes whenever a bound can change. Store it with every result that relies on a bound. The present
one is `excgrid-interval-tier-3`.

**Tier 3 repairs an error.** Up to version 0.39, bounds with `route` 1 for `pbe`, `pbe_x` and `pbe_c` were not guaranteed, because the
largest slope of the functional was searched with ordinary rounding. No wrong bound was found in tests, but results that rely on such bounds should be computed
again. For open shells, `upper` was 0 with route 1 and thus wrong. Bounds with route 3 were right.
