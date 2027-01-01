# Functionals

```cpp
#include <excgrid/kernel.hpp>

const auto functional = excgrid::ResolveFunctional("pbe", {});       // an std::expected with a pointer

excgrid::PointInputs inputs;
inputs.Set(excgrid::Component::RhoA, 0.30);
inputs.Set(excgrid::Component::RhoB, 0.30);
inputs.Set(excgrid::Component::SigmaAa, 0.05);
inputs.Set(excgrid::Component::SigmaAb, 0.05);
inputs.Set(excgrid::Component::SigmaBb, 0.05);

excgrid::PointResult result;
const auto status = (*functional)->EvaluatePointChecked(inputs, result);
// result.exc, result.first[excgrid::IndexOf(excgrid::Component::RhoA)], ...
```

The functional object lives as long as the program and can be used by all threads.

## Variables

| Component | Meaning | Unit | Read by |
| --- | --- | --- | --- |
| `RhoA`, `RhoB` | density ρ of each spin | bohr⁻³ | all |
| `SigmaAa`, `SigmaAb`, `SigmaBb` | ∇ρ_a·∇ρ_a, ∇ρ_a·∇ρ_b, ∇ρ_b·∇ρ_b | bohr⁻⁸ | GGA, meta-GGA |
| `TauA`, `TauB` | kinetic energy density ½ Σ \|∇φ\|² of each spin | bohr⁻⁵ | meta-GGA |

`exc` is the energy per volume, in hartree per cubic bohr, and not per electron. `first` contains its derivatives in these
variables. The conventions are those of Libxc, except that Libxc returns the energy per electron.

For a closed shell, give each spin half of the density: `RhoA` = `RhoB` = ρ/2, all three `Sigma` = |∇ρ|²/4, `TauA` = `TauB` = τ/2.

`RequiredMask()` tells which components a functional reads. Others may be supplied; they are ignored.

## Domain

`EvaluatePointChecked` and `EvaluateBatch` refuse a point with a negative density, with a number that is not finite, or with
|`SigmaAb`| > √(`SigmaAa` · `SigmaBb`), which no density has. The status is then `kRefusedOutOfDomain`, and the result is not
touched. `EvaluatePoint` does not check.

A density computed from orbitals can be slightly outside because of rounding. `RoundPointIntoDomain(inputs)` moves such a point
back and refuses one that is farther outside:

```cpp
if (excgrid::RoundPointIntoDomain(inputs) == excgrid::KernelStatus::kOk) {
    status = (*functional)->EvaluatePointChecked(inputs, result);
}
```

Below a total density of 10⁻¹⁵ all functionals return zero, and an exchange functional returns zero for a spin with less.

## Arrays of points

```cpp
#include <excgrid/arrays.hpp>

// A closed shell: arrays of the density n and of gamma = |grad n|^2.
const std::array<const double*, 2> inputs = {density.data(), gamma.data()};
const std::array<double*, 3> columns = {energy.data(), byDensity.data(), byGamma.data()};
const auto status = excgrid::EvaluateClosedShellArrays(**functional, inputs, columns, density.size(), 1);
```

This is 10 to 100 times faster than a loop over single points, because the library evaluates 2, 4 or 8 points at once with the
best instruction set of the processor. The results have the same bits on all of them.

| Function | Quantities of a point |
| --- | --- |
| `EvaluateClosedShellArrays` | density n, γ = \|∇n\|², τ, both spins together |
| `EvaluateOpenShellArrays` | the components in the order of the table above |

Pass only the quantities that the functional reads: 1, 2 or 3 for a closed shell, 2, 5 or 7 for an open one. The last argument is the highest
order of derivatives, 1 to 3.

`columns` has the energy, then the first derivatives in the order of the quantities, then the second and the third derivatives;
`ArrayColumnCount` gives their number and `ArrayColumn(quantities, i, j)` the place of a derivative. A null address skips a
column. [many_points.cpp](../examples/many_points.cpp) is a complete program.

The points are not checked. A density below 10⁻¹⁵, also a negative one, gives zero.

`XcFunctional::EvaluateBatch` is an alternative that checks each point and returns a status for each.

## Derivatives

| Call | Result |
| --- | --- |
| `EvaluatePointChecked` | energy and first derivatives |
| `EvaluatePointWithSecondDerivatives` | and the matrix of second derivatives times vectors that you supply |
| `EvaluatePointMaterialising` | and the matrix itself |
| `EvaluatePointWithThirdDerivatives` | and the third derivatives contracted with pairs of vectors |
| `EvaluatePointMaterialisingThirdDerivatives` | and the third derivatives themselves |

The products serve response theory: for the change of a density they return the change of the potential. All functionals have second
and third derivatives.

The matrix is stored as its upper triangle, row by row, over the components of `mask` in the order of the table above. Element
(i, j) of n components, i ≤ j, is at i·n − i·(i − 1)/2 + j − i. A third derivative (i, j, k), i ≤ j ≤ k, is at
k(k + 1)(k + 2)/6 + j(j + 1)/2 + i.

At zero density, zero gradient or an empty spin some higher derivatives of a formula are infinite, for example the second
derivative of the exchange energy in the density of an empty spin. The functions return zero or a large finite number there. A program
that needs these derivatives leaves out points with a very small density.

## Your own functional

[Functionals as templates](own-functionals.md) shows how to write one in about ten lines.

## Composition

A name such as `pbe` is the complete functional. The suffixes `_x` and `_c` are its exchange and correlation. These are the common
functionals; the [list of functionals](functional-list.md) has the others, their publications or compositions, and what Libxc has and
excgrid has not.

| Name | Composition | Exact exchange |
| --- | --- | --- |
| `svwn` | `slater` + `vwn5` | |
| `spw92` | `slater` + `pw92` | |
| `pbe` | `pbe_x` + `pbe_c` | |
| `revpbe` | `revpbe_x` + `pbe_c` | |
| `rpbe` | `rpbe_x` + `pbe_c` | |
| `pbesol` | `pbesol_x` + `pbe_c` | |
| `pw91` | `pw91_x` + `pw91_c` | |
| `mpw91` | `mpw91_x` + `pw91_c` | |
| `tpss` | `tpss_x` + `tpss_c` | |
| `r2scan` | `r2scan_x` + `r2scan_c` | |
| `scan` | `scan_x` + `scan_c` | |
| `b3lyp` | 0.08 `slater` + 0.72 `becke88` + 0.19 `vwn5` + 0.81 `lyp` | 0.20 |
| `b3pw91` | 0.08 `slater` + 0.72 `becke88` + 0.19 `vwn5` + 0.81 `pw91_c` | 0.20 |
| `b3p86` | 0.08 `slater` + 0.72 `becke88` + 0.19 `vwn5` + 0.81 `p86` | 0.20 |
| `pbe0` | 0.75 `pbe_x` + `pbe_c` | 0.25 |
| `mpw1pw91` | 0.75 `mpw91_x` + `pw91_c` | 0.25 |
| `bhandhlyp` | 0.50 `becke88` + `lyp` | 0.50 |
| `cam_b3lyp` | 0.35 `becke88` + 0.46 `sr_becke88_w033` + 0.19 `vwn5` + 0.81 `lyp` | 0.19, long range 0.46 more, ω = 0.33 |
| `lc_blyp` | `sr_becke88_w033` + `lyp` | long range 1.00, ω = 0.33 |

**The factor 0.08.** `becke88` is the complete functional including the Slater exchange, while B3LYP is published with the
gradient correction alone: 0.80 E(Slater) + 0.72 ΔE(Becke). The Slater part is therefore 0.80 − 0.72 = 0.08.

**The correlation of B3LYP.** `b3lyp` uses `vwn5`, the parametrization that Vosko, Wilk and Nusair recommended (their formula V).
Gaussian and the B3LYP of Libxc use `vwn3`. In pyscf the functional of excgrid is called `b3lyp5`.

**`pw91_c`.** The published functional contains a coefficient C(ρ) for which two fits exist. excgrid has that of Perdew's 1986 paper,
Libxc that of Rasolt and Geldart, so the two differ slightly.

**`p86`** contains the local correlation of Perdew and Zunger (1981), as in the original paper. Its formula changes at a Wigner-Seitz
radius of 1 bohr, where the second derivative has a small jump.

**`tau_x`** is the second-order expansion of exchange in the kinetic energy density. It serves as a test of meta-GGA code and not
for applications.

**`tpss`** assumes τ ≥ |∇ρ|²/(8ρ), which every density from orbitals satisfies.

[References](mainpage.md) lists the publications.

## Hybrids

excgrid computes the part that depends on the density. `ExactExchangeParts()` returns the rest for the calling program:

E_x = `fullRange` · K[1/r] + `longRange` · K[erf(`omega` r)/r],

where K is the exact exchange with the given interaction. For global hybrids `longRange` and `omega` are zero.

A range-separated functional is given only to a program that says it can build the second term:

```cpp
const auto cam = excgrid::ResolveFunctional("cam_b3lyp", {.rangeSeparatedExchange = true});
```

Without this, `ResolveFunctional` returns `kUnsupported`, so the long-range part cannot be forgotten.

## Nonlocal correlation

`vv10`, `lc_vv10`, `b97m_v`, `wb97x_v` and `wb97m_v` belong together with the nonlocal correlation VV10 of Vydrov and Van Voorhis, a double integral over
the density. The calling program computes it with the parameters in `NonlocalCorrelationPart()`, and says that it can:

```cpp
const auto functional =
    excgrid::ResolveFunctional("wb97m_v", {.rangeSeparatedExchange = true, .nonlocalCorrelation = true});
const auto [b, c] = (*functional)->NonlocalCorrelationPart();     // 6.0 and 0.01
```

## Names

`FunctionalNames()` lists all names. The meaning of a name does not change within a major version. Before version 1.0 a change
needs a new second number and an entry in the release notes.
