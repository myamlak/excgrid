# The excgrid kernel API — the contract

This document describes the public contract between the excgrid library and its
consumers. The header [`include/excgrid/kernel.hpp`](../include/excgrid/kernel.hpp)
is the compiled interface; this document explains its contract, and where the
two disagree the header is what compiles. The compatibility promise is in
section 8.

Two public groups sit outside this document's sections and are documented by
their own headers: the D4 parameter data
([`include/excgrid/d4.hpp`](../include/excgrid/d4.hpp) — the published
parameters, an element-coverage test, and deliberately no energy) and the grid's
geometric derivative interface
([`include/excgrid/grid_derivatives.hpp`](../include/excgrid/grid_derivatives.hpp)).
Neither is part of the contract below.

## 1. Inputs and units

A point's inputs cross as one record (`excgrid::PointInputs`): a value per
**identifier**, plus the `ComponentMask` saying which of them the caller
supplied. The identifiers are the component table's
([`include/excgrid/components.hpp`](../include/excgrid/components.hpp)), numbered
`0` to `31` and named, never positional. Identifiers `0` to `6` are the inputs
below and keep the positions they arrived in; `7` to `31` are reserved with fixed
meanings. **The seven below are active today:**

| Name | Meaning | Unit |
|---|---|---|
| `rhoA`, `rhoB` | spin densities | electrons / Bohr^3 |
| `sigmaAa` = grad(rhoA).grad(rhoA) | gamma_aa | Bohr^-8 |
| `sigmaAb` = grad(rhoA).grad(rhoB) | gamma_ab | Bohr^-8 |
| `sigmaBb` = grad(rhoB).grad(rhoB) | gamma_bb | Bohr^-8 |
| `tauA`, `tauB` | kinetic-energy densities | Bohr^-5 |

The first five are the LDA/GGA kernels' inputs — an LDA kernel reads the two
densities, a GGA kernel adds the three gradient invariants. The two
kinetic-energy densities are what the tau tier reads (section 4) — **zero from
every other shipped functional**, and part of the mask only there.

An identifier the caller leaves out of the mask reads as zero, so a point's
value is a function of its masked inputs alone.

These are exactly Libxc's conventions (`n`, `sigma` and `tau` in the same units,
as surfaced by pyscf's wrapper), so isolated point checks against Libxc are a
direct equality test with no conversion.

## 2. Outputs

The energy density and its derivatives are carried two ways, and they are not
the same type.

`excgrid::XcKernelValue` is what a **generated kernel returns** and what
composition is written in — one named field per derivative:

| Field | Meaning | Unit |
|---|---|---|
| `exc` | exchange-correlation energy **density** e(r) (e_total = integral of exc d^3r) | Hartree / Bohr^3 |
| `vrhoA`, `vrhoB` | de/d rhoA, de/d rhoB | Hartree |
| `vsigmaAa`, `vsigmaAb`, `vsigmaBb` | de/d sigma_* | Hartree * Bohr^5 |
| `vtauA`, `vtauB` | de/d tau_* | Hartree * Bohr^5 — zero from every shipped functional except the tau-tier entries (`tau_x`, `tpss_x`, `tpss_c` and their combined `tpss`) |

A plain aggregate (public fields, default-initialized to zero), and it supports
the algebra `+`, `+=`, scalar `*`, `*=` — functionals compose by these operators
(the hybrid recipes in [`src/kernels_registry.cpp`](../src/kernels_registry.cpp)
are nothing but such weighted sums).

`excgrid::PointResult` is what a **consumer receives** from a functional's
per-point entry point: the schema version that produced it, the mask the result
is over, `exc`, and `first` — the first derivatives in an array indexed by
`Component`, in identifier order. `FoldIntoResult` is the one mapping between the
two, and the second-derivative tiers carry their own result types beside it
(section 3).

## 3. Kernel signatures and the derivative tiers

```cpp
namespace excgrid {
    using LdaKernel = XcKernelValue (*)(double rhoA, double rhoB);
    using GgaKernel = XcKernelValue (*)(double rhoA, double rhoB,
                                         double sigmaAa, double sigmaAb, double sigmaBb);
    struct ExactExchange { double fullRange, longRange, omega; };
    struct ConsumerSupport { bool rangeSeparatedExchange = false; };
    class XcFunctional;   // abstract: RequiredMask(), UsesGradient(), ExchangeFraction(),
                          // ExactExchangeParts(), IsRangeSeparated(),
                          // SecondDerivativeMask(), ThirdDerivativeMask(),
                          // EvaluatePoint(...), EvaluatePointWithSecondDerivatives(...),
                          // EvaluatePointMaterialising(...),
                          // EvaluatePointWithThirdDerivatives(...),
                          // EvaluatePointMaterialisingThirdDerivatives(...)
    const XcFunctional* FindFunctional(std::string_view name);   // full-range consumers
    Result<const XcFunctional*> ResolveFunctional(std::string_view name, ConsumerSupport support);
    std::span<const std::string_view> FunctionalNames();
    SchemaVersion ContractVersion();
    std::string_view DescribeStatus(KernelStatus status);
}
```

- **LDA kernels** take densities only and return `exc`, `vrhoA`, `vrhoB`
  (`vsigma_*`, `vtau_*` zero).
- **GGA kernels** additionally consume the three sigma inputs and return the three
  `vsigma_*`.
- **The tau tier's kernel is neither of those two types.** It takes the seven
  active components in identifier order and returns the two `vtau_*` as well
  (section 4); it is reached through the registry name like every other
  functional.
- **A functional is evaluated per point through a record, not positionally**:
  `EvaluatePoint(inputs, result)` over `PointInputs` and `PointResult`.
  `RequiredMask()` states the components it reads, `UsesGradient()` whether the
  sigma slots are among them, and `ExactExchangeParts()` the exact exchange the
  consumer routes through its own Fock path: `fullRange K[1/r] + longRange
  K[erf(omega r)/r]`.  `ExchangeFraction()` is the full-range part alone.

The raw point-evaluator domain requires every active input to be finite,
non-negative spin densities and diagonal gradient invariants, and a positive
semidefinite spin-gradient Gram matrix (`sigmaAb^2 <= sigmaAa * sigmaBb` within
a small roundoff tolerance; `sigmaAb` may have either sign).  Tau inputs must be
finite.  `ValidatePointDomain` and `XcFunctional::EvaluatePointChecked` classify
domain violations as `kRefusedOutOfDomain`, distinct from capability refusals;
the positional `XcFunctional::Evaluate` is a deprecated status-losing adapter.

- **Four derivative tiers cross the contract, and `Request` names the requests**:
  `kFirstDerivatives` — the energy density and the first derivatives, in
  `PointResult`; `kSecondDerivativeContraction` — those plus
  `PointSecondDerivative`, the second-derivative matrix multiplied by the
  caller's right-hand side (`contracted`, one value per active component per
  right-hand side in identifier order, `rightHandSides` the count supplied);
  `kSecondDerivativeMatrix` — those plus `PointSecondDerivativeMatrix`, the
  matrix itself, upper triangle only, row-major over the active components in
  identifier order, entry (i, j), i <= j, at `i*active - i*(i-1)/2 + (j-i)`; and
  `kThirdDerivativeContraction` — those plus the third derivatives contracted
  twice with the caller's pair of directions. Each tier is asked for by calling
  its own entry point; the tiers above the first default to
  `kRefusedUnsupportedCapability`. The two materialised forms are debug paths.
- **The third-derivative contraction is one value per active component per
  pair.** For a point with m active components (the caller's mask intersected
  with `ThirdDerivativeMask()`, in identifier order) and K pairs
  (u_k, v_k), `rightHandSide` holds the pairs back to back,
  `[u_0(m), v_0(m), ...]`, so its size is `2*K*m`, and
  `contracted[k*m + i] = sum_{j,l} (d^3 e / dq_i dq_j dq_l) u_k[j] v_k[l]`.
  `contracted.size()` must be at least `K*m`; the values beyond are untouched.
  A right-hand side that is not a whole number of pairs, or a contracted span
  shorter than `K*m`, is `kRefusedUnsupportedCombination`. TDDFT uses u = v;
  quadratic response uses u != v.
- **The second-derivative tier is shipped for every functional in the
  registry; the third-derivative tier is shipped for every functional except
  the ten kinetic-energy entries.** The served third-tier masks are the 16
  kernel entries with a third tier (`slater`, `vwn5`, `vwn3`, `pw92`, `becke88`,
  `sr_becke88_w033`, `pw91_x`, `pbe_x`, `revpbe_x`, `rpbe_x`, `mpw91_x`,
  `pbesol_x`, `lyp`, `pbe_c`, `pw91_c`, `p86`) and the 16 composites whose
  every term is one of them (`svwn`, `spw92`, `pbe`, `pw91`, `revpbe`, `rpbe`,
  `mpw91`, `pbesol`, `pbe0`, `b3lyp`, `cam_b3lyp`, `lc_blyp`, `b3pw91`, `mpw1pw91`,
  `bhandhlyp`, `b3p86`). The ten kinetic-energy entries (`tau_x`, `tpss_x`,
  `tpss_c`, `tpss`, `r2scan_x`, `r2scan_c`, `r2scan`, `scan_x`, `scan_c`,
  `scan`) publish an empty `ThirdDerivativeMask()` and refuse the third tier
  by name with `kRefusedUnsupportedCapability`. Each tier is emitted
  from the same symbolic definition as its order-1 kernel, and its contraction
  is taken from the materialised matrix or tensor, so the two entry points of
  a tier cannot disagree. The `mpw91_x` family's corner is not finite: its two
  diagonal sigma-sigma entries, whose curvature its `x^3.72` term makes
  genuinely divergent (the emitted arithmetic is non-finite at exactly zero),
  and its two `(rho, sigma)` entries, whose limits are finite but which stay
  unguarded because the radicand shift that would close them would also turn
  the divergent diagonals into large finite values. `p86`'s total-gradient
  form has the same divergence in its six sigma-sigma entries. The
  `mpw1pw91`, `mpw91` and `b3p86` recipes inherit their components' holes
  through the weighted sum, and the third tier inherits the same corner; the
  p86 family's third-tier mixed rho-sigma-sigma entries evaluate to guard-scale
  finite values at exactly zero while their continuum limit is non-finite. The
  tiers report the computed entries rather than a finite substitute, and
  `tests/second_derivative_test.cpp` and `tests/third_derivative_test.cpp` pin
  the names and entries rather than the numbers. Every other served third tier
  is finite at an exactly zero gradient.
- **A tier spans the components its functional reads, and says which they are.**
  `SecondDerivativeMask()` and `ThirdDerivativeMask()` are the capability
  reports: an empty mask means the functional has no tier, and a non-empty one
  names exactly the components its tier answers for. A tier is therefore
  narrower than the contract's capacity — two components for an LDA kernel
  (`rhoA`, `rhoB`), five for a GGA one (those plus `sigmaAa`, `sigmaAb`,
  `sigmaBb`), seven for a tau-tier kernel (those plus `tauA`, `tauB`) — and a
  caller supplies its own mask, so the two need not agree.
- **The third tensor is the symmetric upper simplex.** The materialising entry
  point, `EvaluatePointMaterialisingThirdDerivatives`, fills
  `PointThirdDerivativeTensor`: entries (i, j, k), i <= j <= k, over the active
  components in identifier order, at
  `k(k+1)(k+2)/6 + j(j+1)/2 + i` — grouped by the largest component. The index
  depends only on the three components, so a narrower tier's tensor is a prefix
  of a wider one's packing. The shape carries 4 (LDA), 35 (GGA) and 84
  (meta-GGA) entries; the shipped third tiers use the 4- and 35-entry shapes,
  and the meta-GGA entries have no third tier. **The
  materialising entry point is a diagnostic companion, outside the consumer
  guarantee surface**: the hot path is
  `EvaluatePointWithThirdDerivatives`, and `ThirdDerivativeMask()` reports that
  contracted tier — the materialising twin is served for exactly the same
  components. It exists because a contraction at a non-finite corner turns
  `inf * 0` into a NaN, so an entry-by-entry comparison needs the tensor
  itself.
- A derivative request is refused with `kRefusedUnsupportedCapability` when the
  functional ships no tier; with `kRefusedSecondDerivativeCoverage` or
  `kRefusedThirdDerivativeCoverage` when the request names a component the
  functional READS and the tier does not cover, which is the only case in which
  the two are distinguishable and so the reason the statuses exist; with
  `kRefusedUnsupportedCombination` when the right-hand side is not a whole
  number of vectors (or pairs) over a non-empty active set, or a contracted span
  is too short; and with `kRefusedExhaustedCapacity` beyond
  `kSecondDerivativeCapacity` (16). A component the caller supplies that the
  functional does not read is not part of the request and is not a refusal.
  `UnspannedRequestComponents(requested, required, spanned)` names the
  uncovered ones.
- **The refusal path remains, exercised by a stub and by any source that
  declines.** A tier costs a full symbolic differentiation of the energy
  density — a second one for the second tier, a third for the third — and it
  owes finiteness wherever its order-1 kernel is finite with a finite curvature.
  Every removable corner outside `mpw91_x` is answered — the correlation forms'
  total-gradient edge by a radicand guard, `pbesol_x`'s sigma-sigma entries by a
  sum-level cancellation (its `mu` crosses as the exact division `10/81`, so a
  per-factor cancellation cannot reach them), and `becke88`/`pw91_x`'s
  sigma-sigma entries by a stable closed form (the `asinh` ratios of
  `include/excgrid/internal/asinh_over_x.hpp`, exact at zero). A source without
  a tier emits its order-1 kernel alone — no tier functions at all, not ones
  that answer zeros — and callers get the named refusal rather than a silently
  empty matrix.
- **`Evaluate(rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb)` is a temporary adapter** for
  consumers that have not moved to `EvaluatePoint`. It fills the five
  densities/gradient invariants and cannot express the tau inputs, and a refusal
  comes back as a zero-filled `XcKernelValue` with the status lost.
- **Every refusal is named.** `KernelStatus` enumerates them and `DescribeStatus`
  renders one; none of them is answered with zeros, except on that adapter.

## 3.1 The block-batched SoA route

`EvaluateBatch` is a second execution route over the same components and the
same generated expressions; the per-point API stays the semantic reference. A
batch carries one **uniform mask** and seven fixed SoA input arrays
(`BatchPointInputs`: rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB — all
of equal length; empty batches are valid no-ops) and eight output arrays plus
`pointStatus` (`BatchPointOutputs`).

- A successful point has all eight values written (derivatives the functional
  does not read are exact zero, as in the point result's named slots); a
  refused point's slots are left untouched and its `pointStatus` carries the
  refusal — the point API's "a refusal is not a zero answer", per point.
- Structural failures — span lengths that disagree, or a mask that does not
  contain `RequiredMask()` — refuse the whole batch with
  `kRefusedUnsupportedCombination` **before any output is written**.
- One virtual call per batch; inside, the registry calls the functional's
  static kernel pointers per point, so no virtual call sits in the loop.
  Hybrid recipes accumulate their terms in registry order into per-point
  scratch and commit a point only when every term succeeded, keeping the
  scalar all-or-nothing composition.
- The tau tier's batch route is not built yet: a tau-tier functional refuses
  with `kRefusedUnsupportedCapability` rather than falling back to a five-input
  route (the registry's seven-argument pointer types stay private).
- Parity with the point API is asserted bitwise in `tests/batch_test.cpp` (the
  two routes call the same kernel functions on the same inputs), and
  `tools/batch_bench.cpp` measures the medians at sizes 1...1024, packing
  included; the acceptance is that the batch side is not slower.

## 4. Functional naming and coverage

`FindFunctional` resolves a **name string** (never an enum — enums drift with
repo releases; the consumer's schema carries the string) for a consumer that
builds full-range exchange only: a range-separated name is refused (nullptr).
`ResolveFunctional(name, support)` is the gate: `kUnknownFunctional` for a name
not in the registry, `kUnsupported` for a range-separated name asked without
`ConsumerSupport::rangeSeparatedExchange`. The shipped set:

LDA: `slater`, `vwn5`, `vwn3`, `pw92`, `svwn` (= slater + vwn5), `spw92` (= slater + pw92).
GGA exchange halves: `becke88`, `pw91_x`, `pbe_x`, `revpbe_x`, `rpbe_x`,
`mpw91_x`, `pbesol_x`.
GGA correlation: `lyp`, `pbe_c`, `pw91_c`, `p86`.
Full functionals (R14 — a family name means the full functional): `pbe` (= `pbe_x` + `pbe_c`),
`pw91` (= `pw91_x` + `pw91_c`), `revpbe` (= `revpbe_x` + `pbe_c`), `rpbe`
(= `rpbe_x` + `pbe_c`), `mpw91` (= `mpw91_x` + `pw91_c`), `pbesol`
(= `pbesol_x` + `pbe_c`), `svwn`, `spw92`, `tpss`.
Tau tier (meta-GGA): `tau_x`, `tpss_x`, `tpss_c`, `r2scan_x`, `r2scan_c`,
`scan_x`, `scan_c`; `tpss`, `r2scan` and `scan` are the combined entries
(exchange + correlation at unit weight), and the halves remain entries of their
own.
GGA exchange, short-range: `sr_becke88_w033` (Becke 88 attenuated by the ITYH
form at omega = 0.33 bohr^-1; the range-separated composites `cam_b3lyp` and
`lc_blyp` weight it at 0.46 and 1.00).
Hybrids (composition + exact exchange; the HF part is the CONSUMER's Fock-side
concern — `ExactExchangeParts()` states it): `b3lyp`, `pbe0`, `b3pw91`,
`mpw1pw91`, `bhandhlyp`, `b3p86` are global (`longRange = omega = 0`);
`cam_b3lyp` and `lc_blyp` are range-separated and need `ResolveFunctional` with
`ConsumerSupport::rangeSeparatedExchange`.

**Third-derivative coverage is per functional, through
`ThirdDerivativeMask()`.** The third-derivative tier is shipped for every
registered functional except the ten kinetic-energy entries:

| Served | Mask width |
|---|---|
| `slater`, `vwn5`, `vwn3`, `pw92`, `svwn`, `spw92` | 2 |
| `becke88`, `sr_becke88_w033`, `pw91_x`, `pbe_x`, `revpbe_x`, `rpbe_x`, `mpw91_x`, `pbesol_x`, `lyp`, `pbe_c`, `pw91_c`, `p86` | 5 |
| `pbe`, `pw91`, `revpbe`, `rpbe`, `mpw91`, `pbesol`, `pbe0`, `b3lyp`, `cam_b3lyp`, `lc_blyp`, `b3pw91`, `mpw1pw91`, `bhandhlyp`, `b3p86` (every term covered) | 5 |

The ten kinetic-energy entries (`tau_x`, `tpss_x`, `tpss_c`, `tpss`,
`r2scan_x`, `r2scan_c`, `r2scan`, `scan_x`, `scan_c`, `scan`) publish an empty
mask and refuse the third tier with `kRefusedUnsupportedCapability`.
A functional has a third tier only when its definition and tests include one.
The second-derivative tier is shipped for every functional.

**`tau_x`, `tpss_x`, `tpss_c`, `tpss`, `r2scan_x`, `r2scan_c`, `r2scan`,
`scan_x`, `scan_c` and `scan` are the ten shipped entries that read the
kinetic-energy densities.** `tau_x` itself
is the second-order gradient expansion of exchange in the iso-orbital (Pauli)
variables, per spin channel: with
tau_P = tau - |grad rho|^2 / (8 rho) and
tau_unif = (3/10)(6 pi^2)^(2/3) rho^(5/3),
e = e_x^LSDA(rho) * (1 + (1 - tau_P/tau_unif)/12). Two limits follow from the
form rather than from a fit: the uniform gas is the spin-scaled Slater kernel,
and the slowly varying gas carries the exact 10/81 coefficient of the exchange
gradient expansion. Its mask is all seven active components; of them the formula
reads six — `sigmaAb` is not among them. The bare expansion's
enhancement is unbounded above — the known failure of the second-order form where
tau runs high — so the entry is a shape reference rather than a production
functional. Its behavior is pinned by finite-difference and exact-condition
tests and by the hand-written derivation of the same expansion
([`src/meta_gga_reference.cpp`](../src/meta_gga_reference.cpp)) that the
registry tests cross-check the generated kernel against.

**`tpss_x` and `tpss_c` are the TPSS meta-GGA of Tao, Perdew, Staroverov and
Scuseria (Phys. Rev. Lett. 91, 146401 (2003)), exchange and correlation as
separate entries; `tpss` is their full functional.** Each takes the seven
collinear components, and the `tau`
inputs are Libxc's: the spin kinetic-energy density, exactly the quantity
`tau_x` takes. The point check is Libxc 5.2.3's `mgga_x_tpss` (202) and
`mgga_c_tpss` (231) to 1e-8 — energy density, all seven first derivatives and
all 28 tier entries — with the exact conditions (uniform gas, exchange scaling,
one-electron cancellation) asserted beside deliberately broken cases. Both
tiers stay finite at an exactly zero gradient: the correlation's tier squares
the PBE radical before differentiating rather than shifting its radicand, which
is what keeps the sigma-sigma entries analytic at `sigma = 0`. The publication's
domain `z = tau_W/tau <= 1` with `tau_W = sigma / (8 rho)` is assumed, as in
Libxc's formula: a consumer that feeds `tau` below `tau_W` gets the unclamped
expression (the kernel carries no branch), where Libxc's driver instead caps
`sigma` at `8 rho tau` before evaluating.

**`r2scan_x`, `r2scan_c` and `r2scan` are the regularized SCAN meta-GGA of
Furness, Kaplan, Ning, Perdew and Sun (J. Phys. Chem. Lett. 11, 8208 (2020),
with its 2020 correction 11, 9248 (2020)); `scan_x`, `scan_c` and `scan` are
the original SCAN of Sun, Ruzsinszky and Perdew (Phys. Rev. Lett. 115, 036402
(2015)).** Each entry takes the same seven collinear components as TPSS and
carries the order-1 kernel and the full 28-entry second-derivative tier; the
ten kinetic-energy entries, these six included, publish an empty third-tier
mask and refuse it. The exchange halves are spin-scaled and read only their
own spin's sigma; the correlation halves read the total sigma. Both
switch functions are continuous with continuous first derivative at their
joins (r2SCAN at alpha = 2.5); the r2SCAN second derivative has the finite
jump recorded by the tests. SCAN's switch is set to exactly zero with zero
derivatives in the neighbourhood of its essential singularity at alpha = 1,
where the value and first two derivatives are below 1e-30, and its g_x
helper is exactly one with zero derivatives below its own derived guard.
The point check is Libxc 7.0.0's `mgga_x_r2scan`, `mgga_c_r2scan`,
`mgga_x_scan` and `mgga_c_scan` to 1e-12 on energy density and 1e-10 on the
seven first derivatives over a ten-thousand-point grid, with exact-condition
and finite-difference checks in the test suite. The zero-gradient corner is
finite: the helper guards carry no NaN or infinity into the sigma
derivatives, and the spin-edge factors carry the same Tiny guards as the
other tau-tier entries.

**`pw91_c` and `p86` each differ from the point-check oracle, and both
differences are deliberate and cited.** `pw91_c` implements the PW91
correlation with the gradient coefficient `C(rho)` of the P86 paper (its
eq. 6, cubic `0.07389 rs^3` denominator term included), while the PW91
correlation's own published fit is the M. Rasolt and D. J. W. Geldart,
Phys. Rev. B 34, 1325 (1986) parametrization, whose denominator is
quadratic. Those are two published fits of the same coefficient, and the
difference is that one term and nothing else: removing our cubic reproduces
the oracle's `gga_c_pw91` to 3.5e-16 at the verification points, so neither
side is truncating the other. `p86` is the Perdew 1986 correlation (Phys. Rev. B 33,
8822) on the Perdew–Zunger 1981 LDA piece (Phys. Rev. B 23, 5048), which the
P86 paper specifies; PZ81 is piecewise at `rs = 1`, so `p86` is the tree's only
branch-carrying kernel — `tools/verify_pyscf.py` and
`xc_defs/excgrid_gga_piecewise_skeleton.ey` carry the detail, and the point
check reports `pw91_c`'s difference as a named, cited variant rather than as a
pass.

**VWN3/VWN5 are two separately-named kernels, never conflated.** Every hybrid
that uses VWN states which one in its documentation — **B3LYP uses VWN5** (the
modern majority convention; pyscf exposes the same functional as `b3lyp5`).

| Name | Recipe | ExchangeFraction |
|---|---|---|
| `svwn` | slater + vwn5 | 0 |
| `spw92` | slater + pw92 | 0 |
| `pbe` | pbe_x + pbe_c | 0 |
| `pw91` | pw91_x + pw91_c | 0 |
| `revpbe` | revpbe_x + pbe_c | 0 |
| `rpbe` | rpbe_x + pbe_c | 0 |
| `mpw91` | mpw91_x + pw91_c | 0 |
| `pbesol` | pbesol_x + pbe_c | 0 |
| `tpss` | tpss_x + tpss_c | 0 |
| `b3lyp` | 0.08 slater + 0.72 becke88 + 0.19 vwn5 + 0.81 lyp | 0.20 |
| `pbe0` | 0.75 pbe_x + pbe_c | 0.25 |
| `b3pw91` | 0.08 slater + 0.72 becke88 + 0.19 vwn5 + 0.81 pw91_c | 0.20 |
| `mpw1pw91` | 0.75 mpw91_x + pw91_c | 0.25 |
| `bhandhlyp` | 0.50 becke88 + 1.00 lyp | 0.50 |
| `b3p86` | 0.08 slater + 0.72 becke88 + 0.19 vwn5 + 0.81 p86 | 0.20 |
| `cam_b3lyp` | 0.35 becke88 + 0.46 sr_becke88_w033 + 0.19 vwn5 + 0.81 lyp | {0.19, 0.46, 0.33} |
| `lc_blyp` | 1.00 sr_becke88_w033 + 1.00 lyp | {0.0, 1.0, 0.33} |

`cam_b3lyp` is Yanai-Tew-Handy CAM-B3LYP (Libxc id 433): exact exchange
`0.19 K[1/r] + 0.46 K[erf(0.33 r)/r]`, which is Libxc's `(cam_alpha, cam_beta,
cam_omega) = (0.65, -0.46, 0.33)`.  Its VWN is VWN5 (Libxc 433); Libxc's own
B3LYP (402) uses VWN3 instead - compare `cam_b3lyp` against `camb3lyp`, not
against a bare "B3LYP" from another program.  `lc_blyp` is the conventional
long-range-corrected BLYP at omega = 0.33 bohr^-1: exact exchange
`1.00 K[erf(0.33 r)/r]`, paired with the short-range Becke 88 kernel at unit
weight and full LYP correlation, with no full-range B88 and no VWN term.

**Read the 0.08 as arithmetic, not as a typo.** The B3LYP family is published as
`0.80 E_x^LSDA + 0.72 dE_x^B88`, where `dE_x^B88 = E_x^B88 - E_x^LSDA` is the B88
*correction*. Every kernel in this table is the **full** functional instead
(`becke88` on its own is a usable functional, and it agrees with libxc's
`gga_x_b88` as a whole-SCF energy), so the published 0.72 needs the Slater term
folded in: `0.80 - 0.72 = 0.08`. This is how libxc writes the identical recipe
(its B3LYP resolves to `0.08 LDA_X + 0.72 GGA_X_B88`). The published `0.80`
against a full kernel double-counts `0.72 E_x^LSDA`, which was measured at
**5.953 Ha** on H2O/STO-3G against pyscf's `b3lyp5`. `bhandhlyp` follows the
same conversion and its two LSDA terms cancel outright, leaving
`0.50 becke88`.

## 5. Grid blocks (the other half of the boundary)

The library also owns molecular **block-grid construction** over its own minimal
geometry type (`excgrid::Geometry`, `excgrid::Atom` — plain aggregates: species +
Bohr positions, so a consumer is not obliged to adopt any other library's
molecule type). Output contract ([`include/excgrid/grid.hpp`](../include/excgrid/grid.hpp)):

- A `BlockGrid` is a flat sequence of `Block`s; each `Block` owns `pointCount`,
  `points` (3 * pointCount, Bohr), `weights` (pointCount), and `atomIndex`
  (pointCount — the owning atom, for consumer-side bookkeeping).
- `BlockGrid::CreateFromBlocks(blocks)` wraps an already ordered point, weight and
  atom-index set verbatim, without rebuilding or reordering it; it refuses an
  empty block list, a block with mismatched counts or a non-finite point or
  weight, and records the block count and point totals in `BuildRecord()`.
- Blocks are **spatially compact** (greedy nearest-neighbour re-batching after
  per-atom construction, ~1024 points per block) and are **trimmed**: points
  whose weighted contribution falls below the trimming threshold are dropped at
  build time.
- The consumer walks blocks, evaluates its AO values per point once, assembles
  rho/sigma per point, calls the frozen kernel API per point, and contracts Vxc
  per point — the block is the parallel unit.
- Per-point **significant-shell screening is the consumer's concern**, not the
  library's (the library has no basis set); the block's spatial compactness is
  what makes a per-block shell union useful.

### 5.1 Grid levels

A build may resolve a **level** per atom: `GridLevelId`,
`GridLevelDefinition{id, radialPoints, angularPoints, name, pruning}`,
`AtomGridLevel{atomIndex, level}` and `GridLevelSet{definitions, assignments}`
([`include/excgrid/grid_level.hpp`](../include/excgrid/grid_level.hpp)). An
empty assignment span means level 1 (75 radial x 302 angular) for every atom;
an explicit assignment must name exactly one entry per atom. The
`Create(geometry, params)` overload keeps its own parameterized code path;
with default `GridParams` it builds the same 75 x 302 grid.

The catalog carries three levels:

| ID | Definition | Points per atom |
|---|---|---|
| 1 | `kLegacyGridLevelDefinition` | 75 radial x 302 angular |
| 2 | `kFineGridLevelDefinition` | 90 radial x 434 angular |
| 3 | `kFinePrunedGridLevelDefinition` | 90 radial, shell-wise angular schedule |

The fine level is the unpruned 90 x 434 grid. On a fixed, analytically
integrable integrand suite over six fixtures (water, rotated water, ammonia,
methane, benzene, palladium), its worst-case error does not exceed the level-1
grid's on any fixture, while every 350-angular pair and the 75-radial pair
regress on benzene; `tests/grid_budget_test.cpp` asserts the contract.

A level may also carry a shell-wise angular **pruning** schedule: a non-empty
`std::span<const AngularRegion>` on `GridLevelDefinition`, where
`AngularRegion{upperRadiusRatio, angularPoints, rowGroup}` assigns shells with
`r / R_BS(Z)` at or below `upperRadiusRatio` (and above the previous region's
bound in the same row group) the given Lebedev count. The row groups are
hydrogen-helium (`kPruningRowHydrogenHelium`, Z <= 2), lithium-neon
(`kPruningRowLithiumNeon`, 3 <= Z <= 10) and heavier (`kPruningRowHeavier`,
Z > 10), with the SG-1 bounds 0.25/0.5/1.0/4.5, 0.1667/0.5/0.9/3.5 and
0.1/0.4/0.8/2.5, each ending at +infinity. Every row must be present and
closed, its bounds strictly increasing, every count a shipped Lebedev size not
above `angularPoints`, and the maximum count equal to `angularPoints`; a
malformed schedule refuses with `kInvalidArgument`, an unshipped size with
`kAngularSizeUnavailable`. An empty schedule is the unpruned level; the level-1
and fine grids are unpruned.

`kFinePrunedGridLevelDefinition` (id 3, "fine-pruned") is the shipped pruned
level: 90 radial points with the SG-1/NWChem shell-wise schedule in units of
the atom's Bragg-Slater radius. Its counts are 110/194/434/434/434 for H-He and
Li-Ne and 86/302/302/434/434 for heavier elements (434 in the valence and outer
regions); `tests/grid_budget_test.cpp` asserts the contract, including rotation
and symmetry checks.

`BlockGrid::BuildRecord()` states the final grid: each atom's level ID, both
point counts, the raw radial x angular product (for a pruned level, radial
times the resolved per-shell angular count), the retained points and a
per-shell angular-count histogram `(angular points, shells)`; plus the schedule
of every used pruned level (`levelSchedules`, so a pruned run is reproducible
without the catalog source), total raw and retained points, block count,
re-batching target, trim threshold and whether a caller-supplied angular rule
was used. The record states the final grid, never a provisional one a caller
evaluated before choosing its levels.

Refusals are by name: `kUnknownLevel` for an assignment without a definition,
`kAngularSizeUnavailable` for a non-Lebedev angular count or an unshipped
pruning size, `kInvalidArgument` for a malformed assignment, a malformed
pruning schedule, a custom rule whose size disagrees with a used level, or a
custom rule on a used pruned level (pruning is Lebedev-only), and
`kMissingBraggSlaterRadius` for an element outside the 46-entry Bragg-Slater
table — there is no silent 1.0 A fallback, and the derivative provider refuses
the same geometries.

All grid `Create` overloads and both `CreateGridDerivativeProvider` factories
first validate the common inputs: a non-empty geometry with finite nuclear
coordinates and atomic numbers in 1..118, a finite non-negative
`GridParams::trimWeight`, a positive `GridParams::blockTarget` and a supported
`GridParams::partition`.  Invalid inputs return `kInvalidArgument` before any
quadrature is allocated.  MHL-only inputs (`alpha`, `radialExponent` and
`radialPoints`) are checked only when at least one assigned radial grid uses
the MHL map; unassigned catalog levels are not built, so an all-M4 assignment
with otherwise unused MHL parameters remains valid.  `RadialGrid::Create`
requires a finite positive MHL `alpha` and a positive exponent and returns
`kNumericalFailure` when finite inputs nevertheless generate a non-finite or
non-positive node or weight.  The unit-scale M4 map ignores `alpha` and
`exponent`.

`CreateGridDerivativeProvider(geometry, params, levels, order)` builds the
derivative provider for a levelled grid, including a pruned level: each point's
radial index comes from its distance, the shell's angular size from `r/R_BS(Z)`
and the schedule, and its angular node by alignment against that size's basis.
The gradient path therefore differentiates the same grid the energy was
reported on. A provider built from `params` alone cannot describe a levelled
grid and refuses a levelled block with `kRefusedUndifferentiableGrid` — never a
wrong derivative.

`GridDerivativeProvider` is neither thread-safe nor re-entrant on one instance:
`Evaluate` and `EvaluateSparseWeights` reuse mutable per-provider scratch.
Create one provider per worker for concurrent block evaluation; separate
providers for the same immutable geometry and parameters may run concurrently
with independent output buffers.  `CheckedSizeOf` returns
`kInvalidArgument` when a dense `BlockDerivatives` element-count product
overflows `std::size_t`; the legacy `SizeOf` keeps its unchecked compatibility
arithmetic, and `Evaluate` refuses such an impossible request with
`kRefusedSizeOverflow` before writing output.

`GridDerivativeProvider::EvaluateSparseWeights(block, nuclearCoordinateCount,
derivatives)` returns the same first weight derivatives as
`Evaluate(block, {kWeights, kFirst, 3N}, ...)` in CSR-like
`BlockSparseWeightDerivatives` rows: `pointOffsets` has `pointCount + 1`
entries, `atomIndices` names every atom with a nonzero derivative component
sorted ascending within each row, and `values` carries three xyz derivatives
per entry, including the radial and angular quadrature factor.  It supports
both partition implementations and levelled grids without materialising a
`pointCount x 3N` dense output array, leaves the dense second-order `Evaluate`
path unchanged, and returns the same buffer and identity refusals as `Evaluate`.
The provider reuses internal scratch behind its const interface, so calls
are not re-entrant or thread-safe.  `AngularRuleView` is a synchronous,
caller-owned view; `ValidateAngularRule(rule, tolerance)` is an opt-in check of
finite unit nodes and finite weights summing to `4*pi`, allowing negative
weights and never renormalizing the caller's data.

## 6. Interval remainder tier

`include/excgrid/xc_remainder.hpp` is an additive, closed-shell API that
encloses the beyond-quadratic remainder `R3` of a functional's energy density
along every admissible perturbation path at one point:

```cpp
namespace excgrid {
    struct RemainderDirection {
        double a, b, gradNorm; // sigma is authoritative; gradNorm must match sqrt(sigma)
        // optional C2 data; all zero gives c2 = 0; nonzero requires rho > 0:
        double y1Density, y1Gradient; // y1 first-order radii
        double y2Density, y2Gradient; // y2 second-order radii
        double radius;                // s; diagonal radius e = y2 + s^2 y1
    };
    struct RemainderBoundOptions {
        int topOrder = 6;
        double densityFloor = 1e-14;
        int fallbackPathPieces = 8;
        int fallbackLadderRungs = 8;
        std::uint8_t method = 1; // 0 legacy centred, 1 path jet
        int pathSegments = 4;
        int maxPathSegments = 4; // above pathSegments enables bisection
    };
    struct RemainderBound {
        double lower;
        std::uint8_t route;  // 0 centred, 1 fallback, 2 refused, 3 path jet
        std::uint8_t reason; // 0 none, 1 density boundary, 2 non-finite
        int segments;
        double upper;        // R3 <= upper on the same certified routes
        double c2;           // non-negative diagonal second-order coefficient
    };
    std::string_view XcIntervalTierVersion(); // "excgrid-interval-tier-2"
    Result<RemainderBound> XcRemainderLowerBound(
        std::string_view functional, double rho, double sigma,
        const RemainderDirection& direction, const RemainderBoundOptions& = {});
    Result<void> XcRemainderLowerBoundBatch(...);

    struct XcEvaluationBounds {
        numeric::Interval energyDensity; // e_xc
        numeric::Interval vRho;          // de/drho
        numeric::Interval vSigma;        // de/dsigma
        numeric::Interval fRhoRho;       // d2e/drho2
        numeric::Interval fRhoSigma;     // d2e/drho dsigma
        numeric::Interval fSigmaSigma;   // d2e/dsigma2
        XcEvaluationBoundsProvenance provenance{};
    };
    enum class XcMathBackend : std::uint8_t {
        kRequireMpfrDirected = 0,        // default strict backend
        kLibmPlatformContract = 1        // explicitly non-certified legacy route
    };
    struct XcEvaluationBoundsOptions {
        XcMathBackend mathBackend = XcMathBackend::kRequireMpfrDirected;
    };
    struct XcEvaluationBoundsProvenance {
        std::string intervalProgramVersion;
        std::string transcendentalBackend;
        std::string transcendentalLibraryVersion;
        std::uint32_t precisionBits = 0;
        bool correctlyRoundedTranscendentals = false;
        bool ieeeArithmeticContractVerified = false;
        bool certificateCapable = false;
    };
    using XcEvaluationBoxBounds = XcEvaluationBounds;
    Result<XcEvaluationBounds> XcPointEvaluationBounds(
        std::string_view functional, double rho, double sigma);
    Result<XcEvaluationBounds> XcPointEvaluationBounds(
        std::string_view functional, double rho, double sigma,
        const XcEvaluationBoundsOptions& options);
    Result<XcEvaluationBoxBounds> XcEvaluationBoundsBox(
        std::string_view functional, numeric::Interval rho, numeric::Interval sigma,
        const XcEvaluationBoundsOptions& options = {});
```

The direction ranges are the S-metric bounds `a = 2 sqrt(2) s |psi|^2` and
`b = 4 sqrt(2) s |psi| |grad psi|_F` computed at radius `s`. The certified
admissible direction domain is the geometric gradient-perturbation set:
`|delta rho| <= a` and a gradient change vector `delta g` with Euclidean norm
`||delta g|| <= b` gives `X = g . delta g` and `Y = ||delta g||^2` satisfying
`|X| <= gradNorm b`, `0 <= Y <= b^2` and the Cauchy coupling
`X^2 <= gradNorm^2 Y`. The independent box over `(D, X, Y)` is used only as a
conservative outer enclosure inside interval arithmetic, never as an enlarged
certified domain. The base `sigma` is authoritative for `|grad rho|^2`:
`direction.gradNorm` must satisfy
`|gradNorm - sqrt(sigma)| <= 64 epsilon max(1, sqrt(sigma))`, or the call
returns `kInvalidArgument`; an accepted mismatch is canonicalised to
`sqrt(sigma)` before outward widening. With the default path-jet method,
routes `3` (path jet)
and `1` (its Case B fallback) return `lower <= 0` and `upper` satisfying
`lower <= R3 <= upper` for every admissible perturbation of radius at most `s`;
route `2` (refused) returns the placeholder `0.0` for both and claims no bound.
The non-negative input radii `a`, `b`, the canonicalised `gradNorm` and the C2
radii are widened by one ulp upward before any interval operation, and all
interval arithmetic and libm calls are outward-rounded.  Nonzero C2 data
require `rho > 0`: at
`rho = 0` the legacy all-zero direction shortcut (`a = b = 0`, no C2 data)
returns zero remainder and `c2 = 0`, while a nonzero direction is refused with
route `2` and reason `1` and a C2 request returns `kInvalidArgument`.  All
supplied C2 radii (`y1*`, `y2*`, `radius`) and `a`, `b` must describe the same
physical perturbation scale; the API cannot infer that provenance.  `c2`
bounds the diagonal-block
second-order energy density coefficient with absolute block norms
`N11 = |f_rr|/2`, `N12 = |f_rs| |grad rho|`,
`N22 = max(|f_s|, |f_s + 2 f_ss |grad rho|^2|)`:
`c2 = N11 (2 y1r er + er^2) + 2 N12 (y1r eh + er y1h + er eh)
+ N22 (2 y1h eh + eh^2)` with `e = y2 + s^2 y1`.  The caller multiplies
`lower/upper/c2` by the point weight (using `|w| max(-lower, upper)` and
`|w| c2` when negative weights are present) and divides the sum by `s^2`.
`XcPointEvaluationBounds` requires `rho > 0` and `sigma >= 0`.  It evaluates
the generated program over a zero-width input point box and returns
outward-rounded enclosures of the energy density, its first derivatives and
its second derivatives with provenance.  The three-argument overload keeps the
legacy `kLibmPlatformContract` backend (8-ulp widening for `exp`, `log`,
`log1p`, `expm1`, `atan` and real `pow`, 2 ulps for `sqrt`) and records
`certificateCapable == false` and `transcendentalBackend ==
"libm-8ulp-empirical"`.  The options overload defaults to
`kRequireMpfrDirected`.  `XcEvaluationBoundsBox` applies the same six-slot
enclosure to an input box using the generated interval programs and `Taylor2`
derivative machinery.  Its supported closed-shell box names are `slater`,
`vwn5`, `vwn3`, `pw92`, `svwn`, `spw92`, `pbe` and `pbe_c`; `pbe_x` and the
spin-resolved/total-spin PBE routes are outside this box API and return
`kUnsupported`, while unknown names return `kUnknownFunctional`.

The refusal codes are distinct.  A non-finite, reversed or malformed input box
returns `kInvalidBox`; `rho.lo <= 0`, `sigma.lo < 0` or an intermediate domain
failure returns `kOutOfDomain`; a non-finite intermediate or returned interval
returns `kNonFiniteResult`; an unknown or unsupported functional returns the
name refusal above; an invalid backend option returns `kInvalidArgument`; and a
strict request built without the MPFR backend or failing the binary64
arithmetic gate returns `kMathBackendUnverified`.  Points are never clamped or
silently dropped.  A strict evaluation refuses indeterminate NaN products and
denominator intervals crossing zero rather than masking them to zero.  The
default `XcEvaluationBoundsOptions` is `kRequireMpfrDirected`, which is built
when CMake option `EXCGRID_ENABLE_MPFR_CERTIFIED_MATH` is enabled and links the
system MPFR and GMP libraries.  Its provenance records
`transcendentalBackend = "mpfr-directed-v1"`, the MPFR library version,
`precisionBits = 128`, and the verified flags `correctlyRoundedTranscendentals`,
`ieeeArithmeticContractVerified` and `certificateCapable`.  Without MPFR the
strict request returns `kMathBackendUnverified` and never falls back to libm.
The directed route evaluates every transcendental with explicit MPFR directed
rounding and preserves exact rational exponents `numerator/denominator` with
directed MPFR division rather than a rounded double exponent; generated
interval programs pass every transcendental argument through `Num(...)` so
scalar literals cannot select the scalar double overload.  The legacy
`kLibmPlatformContract` route is available only by explicit selection and is
never certificate-capable.  The runtime binary64 gate checks IEEE binary64,
round-to-nearest and gradual underflow; the build also refuses unsafe
floating-point flags and `__FAST_MATH__`.  A degenerate box evaluated with the
same backend equals the corresponding point bounds slot by slot.  The box
evaluator bounds the functional only; certified AO/density input boxes and
overlap/transform enclosures remain the consumer's responsibility. The legacy centred
method
(`method = 0`) returns non-certified comparison values regardless of route,
including its fallback route. The default path-jet route evaluates the scalar path
`h(t) = F(rho + t D, sigma + 2 t X + t^2 Y)` with a univariate
`Taylor1<Interval, N>` jet over `t` segments and weights
`W_j = (1 - t_j)^N - (1 - t_{j+1})^N`;
it returns route `3` with the segment count. A path whose density interval
reaches or crosses zero is refused with route `2` and reason `1`, and a
strictly positive path whose interval enclosure is non-finite uses the
value-only and path-piece fallback (route `1`) or is refused with reason `2`.
The legacy centred bivariate route (`method = 0`) remains selectable only as
an explicit non-certified comparison baseline; no route from that method is
certified. The shipped interval programs
cover the closed-shell LDA names `slater`, `vwn5`, `vwn3`, `pw92`, `svwn` and
`spw92` and the PBE-family
names `pbe`, `pbe_x` and `pbe_c`; other registry names return `kUnsupported`
and unknown names `kUnknownFunctional`.

The runtime under `include/excgrid/interval/` (`Interval`, `Taylor1<T, N>` and
`Taylor2<T, N>`) rounds every operation outward in round-to-nearest mode and
needs no floating-point rounding-mode control. The generated straight-line
programs are emitted by the `TierInterval` pass (`tools/regenerate.py`, sources
`xc_defs/*_interval.ey`).  The shipped closed-shell programs cover the names
above; known registry names without a generated program return `kUnsupported`,
and unknown names return `kUnknownFunctional`.

### Spin-polarised point bounds and path remainder

`include/excgrid/xc_spin_remainder.hpp` adds the open-shell correlation and LDA
API over the canonical variables `(rho_A, rho_B, gamma)` with
`gamma = sigma_AA + 2 sigma_AB + sigma_BB`. Generated spin programs are
`generated/spin_lda_energy.hpp` (`SlaterExchangeEnergySpin`,
`Vwn5CorrelationEnergySpin`, `Vwn3CorrelationEnergySpin`,
`Pw92CorrelationEnergySpin`, `SvwnEnergySpin`, `Spw92EnergySpin` and their
explicit `*OneSpin` fully-polarised branches) and
`generated/spin_pbe_correlation.hpp` (`PbeCorrelationEnergySpin`,
`PbeCorrelationOneSpin`). The spin functions evaluate over `double`, `Interval`,
`Taylor1<Interval, N>` and `Taylor2<Interval, 2>`; the emitted programs contain
no branches, maxima or clipping. Spin fractions use positive density ratios
(`u_A = 2/(1 + rho_B/rho_A)`, `u_B = 2 rho_B/(rho_A + rho_B)`,
`z = (1 - rho_B/rho_A)/(1 + rho_B/rho_A)`, and
`1 - z^4 = u_B(1+z)(1+z^2)`), the public exact
`D_2 = 4/[9(2^{1/3}-1)]`, and the guarded interval `[1 - 2^-53, 1]` for
`1 - Tiny`; the final PBE correlation term is written in the algebraically
identical positive-argument form
`log1p(1/(1+b) - 1 + r + r^2) - log(1 + r + r^2)` with `r = x/b`, so an
interval box over `(rho_A, rho_B, gamma)` keeps the logarithm arguments
positive.

```cpp
namespace excgrid {
    struct SpinRemainderDirection {
        double aAminus, aAplus, aBminus, aBplus;
        double bA, bB, gradNormTotal;
    };
    struct SpinEdgeGuard {
        int rankA = 1, rankB = 1;
        double perturbationScale = 0.0, psiNormA = 0.0, psiNormB = 0.0;
    };
    struct XcSpinEvaluationBounds {
        numeric::Interval energyDensity;
        numeric::Interval vRhoA, vRhoB, vGamma;
        numeric::Interval fRhoARhoA, fRhoARhoB, fRhoBRhoB;
        numeric::Interval fRhoAGamma, fRhoBGamma, fGammaGamma;
        std::uint8_t spinBranch; // two-spin, one-spin A/B, or both empty
    };
    struct XcSpinSigmaEvaluationBounds { /* linear (1, 2, 1) sigma map */ };
    XcSpinSigmaEvaluationBounds XcSpinSigmaBounds(const XcSpinEvaluationBounds&);
    Result<XcSpinEvaluationBounds> XcSpinPointEvaluationBounds(
        std::string_view functional, double rhoA, double rhoB,
        double sigmaAA, double sigmaAB, double sigmaBB,
        const SpinEdgeGuard& guard = {});
    Result<RemainderBound> XcSpinRemainderLowerBound(
        std::string_view functional, double rhoA, double rhoB, double gammaGrad,
        const SpinRemainderDirection& direction, const SpinEdgeGuard& guard = {},
        const RemainderBoundOptions& options = {});
    Result<void> XcSpinRemainderLowerBoundBatch(...);
    std::string_view XcSpinRemainderReasonName(std::uint8_t reason);
    std::string_view XcSpinEdgeRefusalName(ErrorCode error);
}
```

The shipped spin names are `slater`, `vwn5`, `vwn3`, `pw92`, `svwn`, `spw92`
and `pbe_c`; `pbe_x` and `pbe` are known closed-shell registry names without a
spin interval program and return `kUnsupported` because the spin exchange is
composed by exact spin scaling outside this correlation API.

`XcSpinPointEvaluationBounds` canonicalises the spin pair (larger density first,
with the sigma triple ordered consistently) and evaluates the energy and its
first and second derivatives in the canonical variables with three pairwise
`Taylor2<Interval, 2>` passes: `(rho_A, rho_B)`, `(rho_A, gamma)` and
`(rho_B, gamma)`. Repeated enclosures are intersected; equal-spin points
intersect the corresponding symmetric slots so the result is bit-identical
under spin exchange. `XcSpinSigmaBounds` maps the canonical derivatives to
`(rho_A, rho_B, sigma_AA, sigma_AB, sigma_BB)` with `v_sigma = J^T v_q` and
`H_sigma = J^T H_q J`, weights `(1, 2, 1)` and the full factor of two on
`sigma_AB`.

A structurally empty spin channel (`rank == 0`, zero density, zero sigma entries
in point mode and zero direction radii) routes to the explicit fully-polarised
one-spin program; it is not the unpolarised closed-shell limit. A non-empty
channel requires `rho_s > 0`, the strict spin-edge condition
`S |psi_s| < sqrt(rho_s)` at a point, and on a path the same condition at the
minimum channel density `rho_s - a_s^-` together with the separate box
requirement `rho_s - a_s^- > 0`. A pointwise node or edge failure is a named
refusal: point calls return `ErrorCode::kSpinEdgeA` or `kSpinEdgeB` (named by
`XcSpinEdgeRefusalName`), while remainder calls return route `2` with reason
`kRemainderReasonSpinEdgeA` or `kRemainderReasonSpinEdgeB` (named by
`XcSpinRemainderReasonName` as `xc.remainder.spin-edge.A` or `.B`). A
minority fraction of `1e-16` stays in the two-spin program when the guards pass.

The spin path uses `Taylor1<Interval, N>` over
`rho_A(t) = rho_A + t r_A`, `rho_B(t) = rho_B + t r_B` and
`gamma(t) = gamma_0 + 2 t x + t^2 y`, with asymmetric density intervals and
`x in [-sqrt(gammaGrad) b, sqrt(gammaGrad) b]`, `y in [0, b^2]`,
`b = bA + bB`. `gammaGrad` is the authoritative gradient invariant for the x
enclosure; the redundant `direction.gradNormTotal` must match
`sqrt(gammaGrad)` within a tight rounding tolerance or the call returns
`kInvalidArgument`. Point terms `c_3..c_{N-1}` and the segmented top
coefficient `c_N` use the same Taylor-Lagrange weights as the closed-shell path
jet, with the `gamma` enclosure intersected with `[0, +infinity)` before the
generated program reads it. A non-finite spin jet returns route `2` with
reason `kRemainderReasonNonFinite`. Of the `RemainderBoundOptions` fields,
`topOrder`, `method`, `pathSegments` and `maxPathSegments` are used;
`densityFloor`, `fallbackPathPieces` and `fallbackLadderRungs` are validated for
contract compatibility but unused by the spin route, and no value-only fallback
is claimed. `method = kRemainderMethodCentred` remains a non-certified
comparison baseline.

## 7. D3 dispersion

`excgrid::GrimmeD3` (the energy and its gradient, a `D3Result`) and
`excgrid::GrimmeD3Energy` (the energy alone) over the same `Geometry` type:
closed forms, hand-written — the one energy gradient the library ships, because
gradients are the unit any optimizer needs. Parameters are the caller's (`s6`,
`s8`, and `rs6`/`alpha6` = a1/a2 of the R^6 damping with `rs8`/`alpha8` the same
pair for R^8) per the DFT-D3 (Grimme 2010) zero-damping scheme; `D3Parameters`
is that struct, and `D3Preset(name)` returns the published set of a method
family. A set belongs to exactly one damping: the fields the other form reads
must sit at their struct defaults (`a1`/`a2` at 0 for zero damping;
`rs6`/`rs8` at 1 and `alpha6`/`alpha8` at 14/16 for Becke-Johnson), and every
entry refuses a set carrying the other form's values with `kInvalidArgument`
(`D3DampingMatches` is the predicate). The default preset is the zero-damping
set, bitwise. An element above the table's range is `kUnsupported` — a refusal,
never an extrapolation. The preset table follows the published parameter data, so it
names method families the kernel registry does not ship (`blyp`, `bp86`, `bpbe`,
`b97d`, `hf`, for instance): the two API surfaces are independent, and a
consumer may pair D3 with a method it brings from elsewhere.

## 8. Stability promise

- The value schema is versioned separately from the library. A `SchemaVersion`
  rides with every result, `ContractVersion()` reports the one this build speaks
  (1.1 today), and two versions exchange values only while their major numbers
  agree (`SchemaVersion::CompatibleWith`). A major change alters an identifier's
  meaning, reorders the component table, exhausts its capacity or changes the
  composition semantics; a minor change activates a reserved identifier or
  request, or adds a functional over reserved ones. Identifiers `0` to `6` keep
  the positions they arrived in. The third-derivative request
  `Request::kThirdDerivativeContraction` (value 3) uses the `contracted` span
  whose layout is defined in section 3.
- Aggregate field names above are API; adding fields is a minor release, changing
  semantics a major one (SemVer).
- A shipped name's meaning is part of the contract. A change of meaning is a
  semantic break: at 0.x it takes a MINOR bump and an entry here. A family name
  is the full functional (`pbe` is `pbe_x` + `pbe_c`), and an exchange half
  carries the `_x` suffix; the same rule holds for every family in section 4.
- Kernel numerics are generated, not hand-edited
  ([`tools/regenerate.py`](../tools/regenerate.py); committed generated output,
  checked against its sources) and are pinned by the Libxc point checks via
  pyscf plus the finite-difference and exact-condition tests in this repository.
- No Eigen, no basis sets, no density matrices, no foreign framework types anywhere
  in the public surface — the boundary test (anything needing them belongs to the
  consumer).
