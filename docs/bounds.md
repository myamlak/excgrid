# Guaranteed bounds

A floating-point result has a rounding error, and a quadratic model of the energy neglects all higher terms. For some functionals
excgrid returns intervals that contain the values. The box evaluator defaults to directed-rounding MPFR endpoints and records its
provenance; only a result whose provenance marks it certificate capable is a mathematical proof. The point and remainder functions
below use the platform standard library with an empirical ULP margin; treat those as engineering bounds unless evaluated through the
strict backend. Derivatives come from the same formulas as the functional.

| Task | Header | Closed shell | Open shell |
| --- | --- | --- | --- |
| Interval for the energy density and its derivatives at a point | `xc_remainder.hpp`, `xc_spin_remainder.hpp` | `XcPointEvaluationBounds` | `XcSpinPointEvaluationBounds` |
| Interval over a box in density and gradient invariant | `xc_remainder.hpp` | `XcEvaluationBoundsBox` | — |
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

## Over a box

`XcEvaluationBoundsBox` bounds the same six quantities over a range of densities and squared gradients rather than at one point:

```cpp
const auto box = excgrid::XcEvaluationBoundsBox(
    "pbe", excgrid::numeric::Interval(0.59, 0.61), excgrid::numeric::Interval(0.19, 0.21));
```

The box must be finite and ordered with a strictly positive lower density and a non-negative lower squared gradient. The supported
box names are `slater`, `vwn5`, `vwn3`, `pw92`, `svwn`, `spw92`, `pbe` and `pbe_c`; `pbe_x` returns `kUnsupported` from the box
function, while point evaluation still supports it.

By default the box is evaluated with directed-rounding MPFR endpoints, so the result carries a proof record in its `provenance` field:
`transcendentalBackend` is `"mpfr-directed-v1"`, `precisionBits` is 128, `correctlyRoundedTranscendentals`, `ieeeArithmeticContractVerified`
and `certificateCapable` are true, and the MPFR version and interval program tier are recorded. Without the optional MPFR backend the
default call returns `kMathBackendUnverified` and never falls back to ordinary library functions. Passing
`XcEvaluationBoundsOptions{XcMathBackend::kLibmPlatformContract}` selects the older empirical-ULP route explicitly; its provenance
records `"libm-8ulp-empirical"`, zero precision bits and false capability flags. The three-argument `XcPointEvaluationBounds` overload
uses that same non-certified route; pass an options argument to request the strict backend at a point.

Refusals are distinct: `kInvalidBox` for a malformed or non-finite box, `kOutOfDomain` for a density or gradient range outside the
positive domain or an intermediate domain failure, `kNonFiniteResult` for a non-finite intermediate or result, and
`kUnknownFunctional` or `kUnsupported` for names outside the shipped box programs. Enable the MPFR backend with the CMake option
`EXCGRID_ENABLE_MPFR_CERTIFIED_MATH=ON`; a static build then also requires consumers to link MPFR and GMP.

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
