# Range-separated hybrids, CAM-B3LYP and the short-range Becke 88 kernel (0.27.0)

This record carries the contract change for range-separated hybrids, the
CAM-B3LYP recipe, the new short-range Becke 88 kernel and the evidence for
excgrid 0.27.0.  The range-separated contract was planned for release 0.26.0; the
0.26.0-0.26.5 releases carried the D4 fixes and deposit refreshes, so the
range-separated contract ships as 0.27.0.

## The contract

A range-separated hybrid needs two exchange operators from its consumer:
`K_total = fullRange * K[1/r] + longRange * K[erf(omega r)/r]`.  The library
states the three coefficients and the consumer never derives one:

- `ExactExchange { fullRange, longRange, omega }` and
  `XcFunctional::ExactExchangeParts()` (default
  `{ExchangeFraction(), 0, 0}`), with `IsRangeSeparated()` true when
  `longRange != 0`.  `ExchangeFraction()` stays the full-range part; it is
  unchanged for every existing name.
- `ConsumerSupport { rangeSeparatedExchange }` and
  `ResolveFunctional(name, support)`: `kUnknownFunctional` (new `ErrorCode`)
  for a name not in the registry, `kUnsupported` for a range-separated name
  asked without support.  `FindFunctional` is unchanged in signature and
  returns `nullptr` for a range-separated name, so a consumer built before
  this release cannot receive one and silently build only 0.19 K.
- The folding rule is checked at compile time for every recipe and again at
  construction by `RefuseFoldedRecipe`: the LSDA and full-range GGA exchange
  weights sum to `1 - fullRange - longRange`, the short-range GGA exchange
  weights sum to `longRange`, and every short-range term carries the
  functional's own omega bitwise.

| Convention | CAM-B3LYP | Meaning |
|---|---|---|
| Yanai-Tew-Handy (2004) | alpha = 0.19, beta = 0.46, mu = 0.33 | HF fraction alpha + beta erf(mu r) |
| Libxc `cam_alpha`, `cam_beta`, `cam_omega` | 0.65, -0.46, 0.33 | K = alpha K(1/r) + beta K(erfc(omega r)/r) |
| pyscf `rsh_coeff` (Libxc's) | (0.33, 0.65, -0.46) | ordered (omega, alpha, beta) |
| excgrid `ExactExchange` | {0.19, 0.46, 0.33} | K = fullRange K(1/r) + longRange K(erf(omega r)/r) |

The mapping is `libxc_alpha = fullRange + longRange`, `libxc_beta =
-longRange`, `libxc_omega = omega`; it is stated in the header.

## CAM-B3LYP

Yanai, Tew, Handy, Chem. Phys. Lett. 393, 51 (2004); Libxc id 433
`hyb_gga_xc_cam_b3lyp`.  The published coefficients act on FULL kernels, so
there is no separate LSDA term:

| Libxc component | weight | excgrid kernel |
|---|---|---|
| `gga_x_b88` | 0.35 | `Becke88Exchange` |
| `gga_x_ityh` (omega = 0.33) | 0.46 | `SrBecke88ExchangeW033` (new) |
| `lda_c_vwn` (VWN5) | 0.19 | `Vwn5Correlation` |
| `gga_c_lyp` | 0.81 | `LypCorrelation` |

`cam_b3lyp` carries exact exchange `{0.19, 0.46, 0.33}`.  Its VWN is VWN5
(component 7 in Libxc 433); Libxc's own B3LYP (id 402) uses VWN3
(`lda_c_vwn_rpa`) instead, so a comparison against a bare "B3LYP" from
another program meets the VWN3/VWN5 difference.  excgrid's own `b3lyp`
already maps to `b3lyp5` (VWN5) in `tools/verify_pyscf.py`.

`tools/verify_rsh_controls.py` checks the composition against Libxc at six
spin-polarised points and the wrong-split negative control (the short-range
weight on the full-range B88, 0.81 B88 and no short-range term):

| Check | Worst relative | Bar |
|---|---|---|
| composition vs Libxc `camb3lyp` | 3.41e-16 | 2e-6 |
| wrong-split control | 3.21e-1 | must exceed 2e-4 |

The CI step runs the script on the linux pyscf legs.  `tests/registry_test.cpp`
checks the weighted sum of the four kernels against `cam_b3lyp` at tiers 1
and 2 and in the materialised third tensor, the `ResolveFunctional` gate, the
`FindFunctional` refusal, and the folding-rule positive and negative cases.

## The short-range kernel

`SrBecke88ExchangeW033` is the Iikura-Tsuneda-Yanai-Hirao (J. Chem. Phys.
115, 3540 (2001)) short-range Becke 88 exchange at omega = 0.33 bohr^-1 with
the Tawada et al. attenuation (J. Chem. Phys. 120, 8425 (2004)).  It is
spin-separable and each channel branches on its own range ratio:

```
x = sqrt(sigma) / (rho + Tiny)^(4/3)
K = 3 (3/(4 pi))^(1/3) + 2 beta x^2 / (1 + 6 beta x asinh(x)),   beta = 0.0042
a = omega / (2 sqrt(9 pi / K) (rho + Tiny)^(1/3))
F(a) = 1 - (8/3) a [sqrt(pi) erf(1/(2a)) + (2a - 4a^3) exp(-1/(4a^2)) - 3a + 4a^3]
e_sigma = rho^(4/3) g(x) F(a),   g the B88 exchange energy factor
```

The spin-piecewise skeleton `xc_defs/excgrid_gga_spin_piecewise_skeleton.ey`
emits two independent if/else blocks, one per spin channel, accumulating into
the result; a channel fills only its own entries of the second-tier matrix
and third-tier tensor, and the cross-spin entries are exact zeros.

### The branch switch

The closed form cancels at large a; the kernel uses the closed form for
a < 1 and the exact even series `F = sum_{k=1..12} c_k t^(2k)`, t = 1/(2a),
for a >= 1 (c = {1/9, -1/60, 1/420, -1/3240, 1/27720, -1/262080,
1/2721600, -1/30844800, 1/379209600, -1/5029516800, 1/71610739200,
-1/1089728640000}).  Measured in binary64 against 60-digit mpmath:

| a | closed form, relative error | 12-term series |
|---|---|---|
| 0.5 | 1.3e-15 | 5.5e-13 |
| 0.8 | 9.6e-15 | 1.1e-16 |
| 1.0 | 1.1e-15 | 4.6e-17 |
| 1.35 | 2.2e-13 | 2.3e-17 |
| 3 | 9.2e-12 | 3.8e-17 |
| 10 | 7.8e-9 | 2.1e-16 |
| 100 | 3.1e-2 | 1.4e-17 |

### The sigma channel: the bracket that cancels

The generic symbolic derivative of the channel with respect to sigma writes

```
de/dsigma = rho^(4/3) (dg/dsigma) [F(a) + (a/2) F'(a)].
```

The bracket is not a victim of the outer closed form: F and (a/2)F' cancel
against each other at large a (their t^2 terms cancel, leaving t^4/60; about
2.7e5 at a = 100), and near a = 1 in the closed form.  The 50-digit oracle
exposed it before release: the first generated kernel failed 6 of 30 rows at
2.5e-11 relative on vsigma (a near 0.995 and a = 50, 100), against the tier-1
contract bar of 1e-12, while exc and vrho passed.

The bracket and its two a-derivatives are carried as helpers in
`include/excgrid/internal/sr_b88_sigma.hpp` (the energy expression itself uses
the Yacas definitions `X'SrB88FClosed` and `X'SrB88FSeries` in
`xc_defs/excgrid_defs.ys`, symbolically differentiated).  The omega literal
lives in `hOmega` and both the energy expression and the hand ratio derive
from it, so the omega = 0 test generation is a one-line override:

```
B0(a) = F(a) + (a/2) F'(a),   B1 = B0',   B2 = B0''
B0 closed (a < 0.5):
  (32 a^4 - 8 a^2) e + (-32 a^4 + 16 a^2 + 1) - 4 sqrt(pi) a erf(1/(2a))
B0 series (a >= 0.5):  sum_{k=2..20} b_k t^(2k),  b_k = (1 - k) c_k
B1 = sum (-4k) b_k t^(2k+1),   B2 = sum 8k(2k+1) b_k t^(2k+2)
```

Measured against 50-digit mpmath over a grid of each branch: B0/B1/B2 closed
within 1.9e-14 relative, series within 4.0e-16.  The generator differentiates
the opaque helper symbols through the rules B0 -> B1 -> B2 and
`X'AsinhOverX -> Deriv -> Deriv2 -> Deriv3`.  The hand entries are:

- the first sigma derivative `hSig` of each spin channel, branch-aware through
  B0 alone (the kernel's a < 1 branch and the B helpers' a < 0.5 branch are
  independent);
- the second-tier (rho, sigma) and (sigma, sigma) entries, one and two
  derivatives of `hSig`, served by B1 and B2;
- the third-tier mixed entries derived from those hand pairs, and the
  (sigma, sigma, sigma) third entry one derivative of the cleaned hand pair.

Only the (rho, rho) second entry and the (rho, rho, rho) third entry are
differentiated symbolically from the energy expression.

The hand sigma derivatives pass through `x = Sqrt(sigma)`, so the symbolic
derivative carries matching `Sqrt(sigma)` factors in numerator and denominator;
CSE printed them separately and the zero-gradient corner was 0/0.  The source
applies `ExCancelSumQuotients` to the hand second entries and supplies the
cleaned `(sigma, sigma, sigma)` third entries verbatim, which cancels the
radical factors before CSE.  The `erf` derivative
rule is supplied in `xc_defs/excgrid_defs.ys` (Yacas 1.8.0 carries none),
`xc_math::erf` wraps `std::erf` on the host, and the tier guard is unchanged.

## Device policy

The dispatch table gains a `host-only` row form.  Two names are host-only:
`sr_becke88_w033` and `cam_b3lyp` (device `erf` bounds are unmeasured on the
GPU).  The generated `DeviceIsHostOnly` reports them, the device batch entry
points return `XcStatus::kInvalidFunctional` before any point is written, the
host arm composes nothing, and the parity harness skips the rows so the
measured bounds table is unchanged.  `tests/cuda_dispatch_test.cpp` checks
that every registered name resolves to a device entry or a host-only row and
that the host-only list is exactly those two names.  When erf bounds are
measured on the GPU a later release flips the rows and adds the bounds
entries.

## Evidence

The checks below were run on the release tree on 2026-12-17: Windows MSVC
Release for ctest, WSL Ubuntu (gcc 15.2.0) for the pyscf and numeric-contract
legs.  pyscf 2.14.0 bundles Libxc 7.0.0; numpy 2.5.2; dftd4 4.3.1.

| Channel | Check | Result |
|---|---|---|
| A | `python3 tools/verify_pyscf.py` through the kernel probe | 360 point evaluations, 20 functionals; `sr_becke88_w033` worst 7.04e-15 (vsigmaBb) against `gga_x_ityh` with omega = 0.33; `cam_b3lyp` worst 2.60e-14 (vsigmaBb) against `camb3lyp`; bars 2e-6 (exc) and 2e-7 (derivatives) unchanged.  The 42 named-variant `pw91_c` deviations are pre-existing and reported, not passes. |
| A/F | `python3 tools/verify_rsh_controls.py` | composition vs Libxc `camb3lyp`: worst relative 3.41e-16 (bar 2e-6); wrong-split control (0.81 full-range B88, no short-range term): worst relative 3.21e-1, above 100x the bar (2e-4) as required. |
| B | `python3 tools/numeric_contract_compare.py` against `tests/numeric_contract/reference/linux-gcc-release.json` | reference regenerated on WSL Ubuntu, gcc 15.2.0, Release, contraction off; 35 functionals x 33 points x 2 tiers = 2310 results (was 2178); the new names are `sr_becke88_w033` and `cam_b3lyp`; comparison passes at the tier-1 (max(1e-12|ref|, 1e-14)) and tier-2 (max(1e-10|ref|, 1e-12)) bars. |
| C | `tests/sr_b88_test.cpp` against the 30-row 50-digit mpmath oracle | 30 rows (fixtures plus the dense a in [0.3, 100] switch sweep), 0 failures, worst 7.388e-2 of the tier-1 slack (row 10, vsigmaAa). |
| D | `python3 tools/verify_second_derivatives_sympy.py --group blocking` | 12 blocking kernels pass at the 1e-12 / 1e-14 bars; `sr_becke88_w033` 75 entries OK, worst entry (rhoB, sigmaBb); broken-entry control (`EXCGRID_TEST_CORRUPT_D2=1`) reports the injected mismatch and exits 0. |
| D | `python3 tools/verify_third_derivatives.py` | `sr_becke88_w033`: 444 entries compared, 186 zero-gradient corners, worst 1.76e-13; `cam_b3lyp`: worst 1.29e-13; tolerance 1e-8; 24/24 other registry names refused by name. |
| E | `tests/sr_b88_test.cpp` (test-only omega = 0 generation, `tools/gen_sr_b88_omega0_test.py` and `tests/data/generated/sr_b88_omega0_test.cpp`) | the same kernel source generated with `hOmega := 0`, first-derivative tier only, equals `Becke88Exchange` on all 30 oracle rows within the tier-1 bars; the committed generated file is checked against a fresh generation (`--check` OK). |
| - | `ctest` on the Windows MSVC Release build | 248/248 tests pass, including the 5 SrB88 tests (oracle, bracket branches, omega-zero generation, omega-zero channel, spin separability), the registry/ResolveFunctional/folding tests, the host-only dispatch test, and the second/third-tier zero-gradient corner tests. |
| - | `python tools/regenerate_test.py`; `python tools/check_freshness.py`; `python tools/gen_cuda_dispatch.py --check`; `python tools/gen_sr_b88_switch_oracle.py --check` | self-test 5/5; freshness 27 codegen inputs; dispatch matches its table; oracle header current. |

Regeneration cost measured on 2026-12-17 (vendored Yacas 1.8.0, clang-format
22.1.3, development machine, host and device passes run concurrently on
separate processes): host 1125.8 s, device 1117.7 s.  The host output was
byte-identical to the independently pruned and formatted pre-flight build
used for the oracle checks.

Two generator pipeline gaps surfaced with the spin-piecewise skeleton and are
fixed here: `tools/regenerate.py`'s kernel-shape check now accepts accumulating
assignments (`result.exc += ...`) and the reachability prune treats a compound
assignment as a root; `tools/regenerate_test.py` covers both (5/5).

The zero-gradient corner check exposed that the hand sigma derivatives, taken
through `x = sqrt(sigma)`, carried matching `sqrt(sigma)` factors in numerator
and denominator that CSE printed separately (0/0 at sigma = 0).  The `.ey` now
cleans the hand second entries with `ExCancelSumQuotients` and supplies the
cleaned `(sigma, sigma, sigma)` third entries verbatim; both corner tests pass.

## What this record does not claim

- The two host-only rows have no device parity or device accuracy evidence;
  the CUDA job compiles the sources and device-links them, nothing more.
- omega is a compile-time constant of the kernel and the recipe; optimally
  tuned omega is out of scope.  omegaB97X is deferred.
- The hand-derived entries cover the sigma-containing pairs, the mixed third
  entries and the triple-sigma third entry; the (rho, rho) and (rho, rho, rho)
  entries remain symbolic derivatives of the energy expression and are covered
  by the SymPy cross-check and the numeric contract, not by the 50-digit switch
  oracle.
