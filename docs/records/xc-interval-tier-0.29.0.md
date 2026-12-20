# The interval remainder tier (0.29.0)

This record carries the additive interval-arithmetic XC remainder tier released in
excgrid 0.29.0: its runtime, the `TierInterval` generation pass, the public
`xc_remainder.hpp` API, the validity and rounding checks, the water rows and the
diffuse-basis failure.

## What ships

- `include/excgrid/interval/interval.hpp`: outward-rounded `Interval` arithmetic
  valid in round-to-nearest mode, with bit-exact adjacent-double rounding equivalent
  to `std::nextafter` (no `fesetround`, no library call in the rounded operations);
  `log1p` is included as a primitive beside `log`, `exp`, `sqrt` and `powr`.
- `include/excgrid/interval/taylor2.hpp`: truncated bivariate Taylor arithmetic
  `Taylor2<T, N>` over any coefficient type `T`; unary composition uses
  range-aware derivatives over the constant-term interval, with rational and
  integer powers, direct series division, and restricted-degree power products in
  unary composition.
- `include/excgrid/xc_remainder.hpp` and `src/xc_remainder.cpp`: the closed-shell
  remainder API `XcRemainderLowerBound` / `XcRemainderLowerBoundBatch`, options
  (`topOrder = 6` default, `densityFloor = 1e-14`, `fallbackPathPieces = 8`,
  `fallbackLadderRungs = 8`), `XcIntervalTierVersion() = "excgrid-interval-tier-1"`.
  The centred Lagrange enclosure uses point tensors for the lower orders and a box
  tensor for the top order; the path-piece/zeroth-order fallback is used when the
  centred top-order enclosure is non-finite.
- The `TierInterval` generation pass: `xc_defs/excgrid_interval_generate.ys`,
  `xc_defs/excgrid_interval_defs.ys` and `xc_defs/pbe_interval.ey` emit
  `generated/pbe_energy.hpp` (straight-line templated closed-shell PBE exchange,
  correlation and total programs) through `tools/regenerate.py`. The generated
  header is covered by the committed freshness manifest and by the regeneration
  check (`python tools/regenerate.py --check --only pbe_energy`). Tier-1
  kernels are unchanged.
- The correlation program uses the analytic de-cancellation
  `ec + H = gamma * log1p(-b^3 / (d (1 + b)))` with
  `b = exp(-ec/gamma) - 1`, `x = (beta/gamma) t^2`, `d = x (x + b) + b^2`.
  This is algebraically identical to the guarded tier-1 expression; it exists
  only in the interval program to keep the interval value and derivatives tight
  when `ec` and `H` would otherwise cancel. Double-precision agreement against
  the tier-1 kernels over `rho` in `10^-12..10^2` and seven `sigma` values:
  `pbe` worst relative difference `1.91e-15`, `pbe_x` `3.16e-16`, `pbe_c`
  worst absolute `9.99e-16` (relative `1.63` only where `|e_c| < 1e-10`, which
  is tier-1 cancellation noise; where `|e_c| > 1e-10` the relative difference is
  at most `3.26e-11`).
- `tools/xc_remainder_probe.cpp` (point mode, grid mode and version mode),
  `tools/verify_xc_remainder.py`, and `tests/xc_remainder_test.cpp` (rounding,
  interval/Taylor arithmetic, API refusals, batch equality, top orders, and a
  small V1 path-integral check).

The interval generation pass currently emits the closed-shell PBE family
(`pbe`, `pbe_x`, `pbe_c`). Other known registry names return `kUnsupported` and
unknown names return `kUnknownFunctional`; the meta-GGA class and the remaining
LDA/GGA functionals are not in this release's generated set.

## Validity and rounding evidence

- **Rounding.** `RoundDown`/`RoundUp` were compared bit-for-bit against repeated
  `std::nextafter` over 1.6 million random and special doubles (steps 1, 2, 4;
  subnormals, signed zero, infinities, NaN): zero mismatches. The same test runs
  in `IntervalRounding.MatchesNextafterBitForBit`.
- **Direct series division and composition.** On the water 6-31G fixture
  (63,162 points, `s = 5.8e-5`, all centred), controlled ablations of the runtime
  were measured on the same fixture:
  - original `std::nextafter` / generic convolution / reciprocal-product runtime:
    `C_xc = 0.152441568403`;
  - only the bit-exact nextafter-equivalent rounding changed: bit-identical
    `C_xc = 0.152441568403`;
  - original operators with direct series division only: `0.103248332747`;
  - restricted-degree unary composition with reciprocal product (no direct
    division): `0.160963360928`;
  - full new runtime with the earlier non-log1p correlation program:
    `0.107750571`.
  The earlier drop relative to the prototype was therefore from direct series
  division and restricted unary composition; replacing `std::nextafter` with the
  bitwise equivalent changed no result. The final log1p generated program gives
  `0.073954716` on the same fixture.
- **V1, ordinary 2000 samples** (`rho` log-uniform `1e-7..10`, boundary directions
  every fifth sample), exact `R3` by 12-point Gauss-Legendre from independent
  double analytic PBE second derivatives: `0` failures, `2000/2000` checked,
  routes centred 1410 / fallback 590 / refused 0, worst `lower - R3 = -2.40e-23`.
- **V1, guard-band 708 samples** (600 random in `rho` `1e-14..1e-8`, plus 108
  deterministic boundary samples around both `Tiny` thresholds): `0` failures,
  `708/708` checked, routes all centred, 269 boxes below the exchange guard
  scale, 110 below the correlation guard scale, 73 floor-clamped, worst
  `lower - R3 = -1.90e-274`.
- **V1 on the water row**: 2000 samples at top orders 6, 5 and 4, `0` failures
  each (worst `lower - R3` `-9.11e-25`, `-1.00e-24`, `-5.78e-24`).

## Water rows

Fixture: H2O / 6-31G / `(75, 302)` unpruned grid, 63,162 points with
`rho > 1e-10`, `s = 5.8e-5`; fixture digest
`53855a7e1cf95f59fe18799f5b68a346f4d0469bbb4ef18eb1e27f7a0dd71177`.
All points took the centred route and the fallback share was 0.

| row | top order | s | C_xc (Eh) | margin (0.58/C_xc) | notes |
|---|---:|---:|---:|---:|---|
| prototype calibration band (before log1p) | 6 | 5.8e-5 | in [0.130, 0.153] | — | pre-registered prototype range |
| final | 6 | 5.8e-5 | 0.073954716 | 7.84 | recalibrated, valid tighter enclosure |
| order ladder | 5 | 5.8e-5 | 0.074254447 | 7.81 | prototype pre-log1p value 0.517; now passes |
| order ladder | 4 | 5.8e-5 | 0.079538188 | 7.29 | prototype pre-log1p value 3.07; now passes on this row |
| small radius | 6 | 2.0e-5 | 0.025433515 | 22.80 | prototype measured 0.0257 |
| large radius | 6 | 2.0e-4 | 0.297944720 | 1.95 | monotone `C_xc(2e-5) <= C_xc(5.8e-5) <= C_xc(2e-4)` |

The `[0.130, 0.153]` band was the prototype calibration band for the
pre-log1p expression; the final valid enclosure is tighter and sits below it.
`N = 6` remains the recorded default; the order-ladder recalibration does not
change the default. The naive expanded-derivative hull on the same fixture is
`C_xc = 217.761173 Eh` (`>= 50`, and `>= mu`), the negative control that shows a
loose enclosure is refused.

## Diffuse-basis row (failed tightness row)

Grid: shipped fine-pruned grid level 3 (`90` radial, maximum angular `434`,
15-region shell schedule; `raw 78540`, `retained 67066`, blocks `1983`,
trim `1e-15`, block target `1024` for H2O). pyscf evaluates the PBE density and
S-metric direction ranges on these points; points with `rho <= 1e-10` are
screened.

| system | basis | s1 | kept points | raw / retained | C_xc (Eh) | routes (c/f/r) | fallback share | max per-point | V1 checked / failed |
|---|---|---:|---:|---|---:|---|---:|---:|---|
| H2O | 6-31+G* | 1.18e-4 | 53380 | 78540 / 67066 | 3.070925e152 | 53376 / 4 / 0 | 6.68e-155 | 7.68e151 | 2000 / 0 |
| NH3 | 6-31+G* | 7.95e-5 | 70001 | 104904 / 83418 | 2.384952e36 | 70001 / 0 / 0 | 0 | 1.04e36 | 2000 / 0 |
| CH4 | 6-31+G* | 4.0e-5 | 86556 | 131268 / 98468 | 1078.169737 | 86556 / 0 / 0 | 0 | 8.97 | 2000 / 0 |
| HF | 6-31+G* | 4.9e-5 | 36165 | 52500 / 48176 | 2.680914 | 36165 / 0 / 0 | 0 | 0.168 | 2000 / 0 |
| CO | 6-31+G* | 1.705e-4 | 35896 | 49680 / 46970 | 9.497583e129 | 34661 / 1235 / 0 | 5.41e-128 | 9.51e128 | 1981 / 0 |

The CO V1 row checked 1981 of 2000 samples because 19 sampled physical directions
left the non-negative-sigma domain; all 1981 checked samples passed. Diffuse-row
V1 worst `lower - R3` values: H2O `-1.93e-22`, NH3 `-1.05e-23`, CH4
`-1.56e-17`, HF `-2.79e-21`, CO `-2.14e-16`. Fixture digests of this run:
H2O `a7aa63aa87b226415507e0926303037c289b138262fce479b4788f5c057d32a6`,
NH3 `76f70db92a6ef8e2c277e1fba3c2f7c13c3f10c3e47981c160589015a8c4631e`,
CH4 `13b34c9cf1de8dcd04b4e3ecff6fda875762f25bbf3c84deaa291944795aaea8`,
HF `592f2ce7fd304eb7671fc0de1b84fd150eec5524a70001fbfde256a387c9cc54`,
CO `ed4902ccfa359d1c0c63810830d296959bb04c264308b46313d897a5b75bd860`.
The digest hashes the pyscf fixture arrays; BLAS/SCF rounding can change its last
digits between machines, so the fixture parameters above are the reproducible
identity.

Without the log1p de-cancellation rewrite (the original guarded monomial
program), the same H2O diffuse fixture gives `C_xc = 2.879023490994127e204`,
routes 53372 centred / 8 fallback / 0 refused, fallback share `2.94e-205`.
Thus log1p tightens the finite centred value by about 52 orders of magnitude on
this fixture but does not cure the wide-box failure.

**Status: all five diffuse-basis rows fail / are refused.** Every `C_xc` is
above `mu = 0.58` and `mu/2 = 0.29` (the smallest, HF, is `2.68`); the tiny or
zero fallback share does not rescue any row because the centred enclosure is
finite and astronomically loose on diffuse-tail boxes where `a/rho` approaches
1. The cause is the range-aware
interval Taylor box coefficients on wide `(rho, sigma)` boxes (for example at
`rho = 2.86e-6`, `sigma = 3.54e-11`, `a/rho = 0.247`, `b/g = 0.173`, the true box
range of `f_ss` is `[3.0e10, 1.7e12]` while the order-2 box tensor gives
`[-2.7e13, 1.3e13]`, and `f_rr` true `[-3.5e3, -2.1e3]` against
`[-9.0e5, 7.5e5]`). A consumer admission rule refuses a run whose certified
accumulation reaches `mu` (named `XcCurvatureExceedsMu` for a finite value, or
`XcIntervalBoxNonFinite` for a non-finite accumulation) and warns above a 10%
fallback share. The 18-bit radii used for the five diffuse systems are
provisional R-B prototype values: H2O `1.18e-4`, NH3 `7.95e-5`, CH4 `4.0e-5`,
HF `4.9e-5`, CO `1.705e-4`.

## Reproduction

```
python tools/regenerate.py --check --only pbe_energy
python tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe --rows v1,water,diffuse
```

The water run takes about 160 s (it prints the JSON summary and writes
`--out`); V1 alone takes about 8 s after SymPy import. The probe's
`grid 3` mode builds the fine-pruned grid for the diffuse rows; its record is
copied into the JSON output. `tests/xc_remainder_test.cpp` runs in the main test
binary.
