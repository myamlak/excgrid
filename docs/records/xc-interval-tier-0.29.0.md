# The interval remainder tier (0.29.0): PBE-family increment

This record carries the additive interval-arithmetic XC remainder tier released in
excgrid 0.29.0 as the closed-shell PBE-family increment: its runtime, the
`TierInterval` generation pass, the public `xc_remainder.hpp` API, the validity
and rounding checks, the water rows, the diffuse-basis failure and the alkane ladder.  It is not
the completion of the full functional and LDA-row programme:
the remaining closed-shell LDA/GGA programs (including the LDA rows of the
project table) are follow-up work, and open-shell is outside this release.

## What ships

- `include/excgrid/interval/interval.hpp`: outward-rounded `Interval` arithmetic
  valid in round-to-nearest mode, with bit-exact adjacent-double rounding equivalent
  to `std::nextafter` (no `fesetround`, no library call in the rounded operations);
  `log1p` is included as a primitive beside `log`, `exp`, `sqrt` and `powr`.
  Integer powers enclose the crossing-zero case for even positive exponents
  (`[-1, 1]^4` contains 0) and the corresponding non-negative inverse powers
  (`[-1, 1]^-4` is `[1, +inf)`, not the whole line).  Rational powers enclose the
  exponent representation error: `p/q` is evaluated at the bracketing double
  exponents `e - delta` and `e + delta` with `delta` half the neighbour spacing of
  the rounded quotient, so the enclosure covers the exact rational exponent.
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
  tensor for the top order; the box lower edge is never clamped above the path.
  A point whose box lower edge reaches `densityFloor` (`rho - a <= floor`) uses the
  fallback, whose path boxes run down to `max(rho - t a, 0)`; a path box that
  reaches zero and is non-finite on both routes is returned as route 2 (refused).
  The centred route is used when the box is above the floor and finite.  At
  `rho == 0` only the trivial zero-direction case (`a == 0` and `b == 0`) returns
  the direct zero bound; any non-zero direction returns route 2 refused, since
  the path can leave zero density and `R3 = 0` is not a guaranteed lower bound.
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
  `0.074001498` on the same fixture after the power/floor primitive fixes.
- **V1, ordinary 2000 samples** (`rho` log-uniform `1e-7..10`, boundary directions
  every fifth sample), exact `R3` by 12-point Gauss-Legendre from independent
  double analytic PBE second derivatives: `0` failures, `2000/2000` checked,
  routes centred 1410 / fallback 590 / refused 0, worst `lower - R3 = -2.40e-23`.
- **V1, guard-band 714 samples** (600 random in `rho` `1e-14..1e-8`, 108
  deterministic boundary samples around both `Tiny` thresholds, and 6 targeted
  samples with `rho` just above `1e-14` and `a = 0.95 rho` whose paths cross
  below the floor while remaining positive): `0` failures, `714/714` checked,
  routes centred 635 / fallback 79 / refused 0, 275 boxes below the exchange
  guard scale, 116 below the correlation guard scale, 79 boxes floor-reaching
  (61 crossing the floor from above), worst `lower - R3 = -6.48e-319`.  The
  floor-crossing samples take the route-1 fallback and pass; the earlier
  floor-clamped centred enclosure happened to pass the random guard samples
  because its loose coefficient widths dominated, which is why the targeted
  and deterministic boundary cases were added.
- **V1 on the water row**: 2000 samples at top orders 6, 5 and 4, `0` failures
  and 0 refused each (worst `lower - R3` `-9.20e-25`, `-9.99e-25`, `-4.99e-24`).
- **Libm error bound.** The interval operations widen `log`, `log1p`, `exp` and
  real `pow` by 8 ulps and `sqrt` by 2 ulps.  `sqrt` is correctly rounded by IEEE
  754 hardware on the supported targets.  On the verification Linux leg (glibc libm) the measured maximum error against
  60-digit mpmath, reproducible with
  `python tools/verify_xc_remainder.py --rows libm`, was 0.50 ulp for `log`,
  0.63 ulp for `log1p`, 0.50 ulp for `exp`, 0.50 ulp for `sqrt`, and 0.50 ulp
  for `pow` at a fixed double exponent (the rational-power exponent rounding is
  bounded separately by the bracketing exponent interval).  MSVC's UCRT math
  library targets the same under-1-ulp accuracy; the 8-ulp widening keeps a
  margin over both implementations, but the enclosure claim rests on the host
  libm meeting that assumption.

## Water rows

Fixture: H2O / 6-31G / `(75, 302)` unpruned grid, 63,162 points with
`rho > 1e-10`, `s = 5.8e-5`; fixture digest of the final run
`c01029695de65be67c67da7c38d8951b1f09ab4241fe755706a074bfac449de7` (the
digest is a hash of the pyscf arrays; BLAS/SCF rounding can change it between
machines). All points took the centred route and the fallback share was 0.

| row | top order | s | C_xc (Eh) | margin (0.58/C_xc) | notes |
|---|---:|---:|---:|---:|---|
| prototype calibration band (before log1p) | 6 | 5.8e-5 | in [0.130, 0.153] | — | pre-registered prototype range |
| final | 6 | 5.8e-5 | 0.074001498 | 7.84 | recalibrated, valid tighter enclosure |
| order ladder | 5 | 5.8e-5 | 0.074252779 | 7.81 | prototype pre-log1p value 0.517; now passes |
| order ladder | 4 | 5.8e-5 | 0.078701989 | 7.37 | prototype pre-log1p value 3.07; now passes on this row |
| small radius | 6 | 2.0e-5 | 0.025439481 | 22.80 | prototype measured 0.0257 |
| large radius | 6 | 2.0e-4 | 0.287602768 | 2.02 | monotone `C_xc(2e-5) <= C_xc(5.8e-5) <= C_xc(2e-4)` |

The `[0.130, 0.153]` band was the prototype calibration band for the
pre-log1p expression; the final valid enclosure is tighter and sits below it.
`N = 6` remains the recorded default; the order-ladder recalibration does not
change the default. The naive expanded-derivative hull on the same fixture is
`C_xc = 211.407324 Eh` (`>= 50`, and `>= mu`), the negative control that shows a
loose enclosure is refused.

## Diffuse-basis rows (failed / refused tightness rows)

Grid: shipped fine-pruned grid level 3 (`90` radial, maximum angular `434`,
15-region shell schedule; `raw 78540`, `retained 67066`, blocks `1983`,
trim `1e-15`, block target `1024` for H2O). pyscf evaluates the PBE density and
S-metric direction ranges on these points; points with `rho <= 1e-10` are
screened.

| system | basis | s1 | kept points | raw / retained | status | C_xc (Eh) | routes (c/f/r) | fallback share | max per-point / partial | V1 checked / bound violations / refused |
|---|---|---:|---:|---|---|---:|---|---:|---|---|
| H2O | 6-31+G* | 1.18e-4 | 53380 | 78540 / 67066 | refused | partial 5.014328e138 | 53376 / 0 / 4 | — | 1.25e138 | 2000 / 0 / 0 |
| NH3 | 6-31+G* | 7.95e-5 | 70001 | 104904 / 83418 | failed | 1.758189e33 | 70001 / 0 / 0 | 0 | 7.37e32 | 2000 / 0 / 0 |
| CH4 | 6-31+G* | 4.0e-5 | 86556 | 131268 / 98468 | failed | 523.256544 | 86556 / 0 / 0 | 0 | 4.26 | 2000 / 0 / 0 |
| HF | 6-31+G* | 4.9e-5 | 36165 | 52500 / 48176 | failed | 1.737764 | 36165 / 0 / 0 | 0 | 0.0853 | 2000 / 0 / 0 |
| CO | 6-31+G* | 1.705e-4 | 35896 | 49680 / 46970 | refused | partial 3.281885e119 | 34661 / 0 / 1235 | — | 3.13e118 | 1919 / 0 / 81 |

The H2O and CO rows are explicitly refused because boxes reaching zero
(`rho - a <= densityFloor`) are routed out under the floor rule: 4 refused
points for H2O and 1235 for CO; the `C_xc` shown for them is the partial sum
over the non-refused points and no total is claimed. On the pre-floor-fix runtime the
same H2O log1p row gave a finite `C_xc = 3.070925e152`, routes 53376 / 4 / 0,
fallback share `6.68e-155`, and per-point maximum `7.68e151`; the CO row gave
`9.497583e129`, routes 34661 / 1235 / 0, fallback share `5.41e-128`. Without log1p, on the final
runtime H2O gives partial centred `C_xc = 8.845915e195` with routes
53372 / 4 / 4 (4 refused), fallback share `3.73e-197` (raw routes count before
floor routing 53372 / 8 / 0 with `C_xc = 2.879023e204`). The remaining diffuse
rows fail the tightness gate (`C_xc > mu = 0.58` and `mu/2 = 0.29`).

The CO V1 row checked 1919 of 2000 samples: 81 sampled directions hit refused
points (counted as failures by the harness) and the remaining 1919 had zero
bound violations; H2O 2000/2000 checked with zero violations. Diffuse-row V1
worst `lower - R3` values on checked points: H2O `-1.92e-22`, NH3 `-1.05e-23`,
CH4 `-7.18e-18`, HF `-2.67e-21`, CO `-2.14e-16`. Fixture digests of this run:
H2O `0d65490904187d45aa77ca3e3f20458ceb78d36c957adee44eb56c3dc52b2931`,
NH3 `744d4159be37a23f28c4dfe7551fa4a32dc7c2ae179f3e2cefc82a72811cb8df`,
CH4 `50f632bdab763f156bd45842d3f355e374df67bbd498d4c0dd91c69ecde342d2`,
HF `1bab5f607bc98fc63b32ebccf1aa618996d6c0a5a4328601d087ef4a730777ba`,
CO `296fad0b5c5c801ca3e00c1e5b2f9b5205a14bae05b27e7ba42089e7ac003b16`.
The digest hashes the pyscf fixture arrays; BLAS/SCF rounding can change its last
digits between machines, so the fixture parameters above are the reproducible
identity.

**Status: all five diffuse-basis rows fail or are refused.** Every reported
`C_xc` is above `mu = 0.58` and `mu/2 = 0.29` (the smallest finite total, HF, is
`1.737764`); the tiny or zero fallback share does not rescue any row because the
centred enclosure is finite and astronomically loose on diffuse-tail boxes
where `a/rho` approaches 1. The cause is the range-aware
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

## Alkane ladder (provisional radius)

C4..C10 / def2-SVP on the shipped fine-pruned grid level 3 at the provisional
18-bit scale radius `1.0e-4` (the per-system certificate radius is not yet
available for this ladder).  pyscf evaluates the PBE density and direction
ranges on each excgrid grid; the acceptance comparison is per atom,
`C_xc/n_atoms <= mu/2 = 0.29`, and the per-atom log-log slope across the
ladder is recorded.

| molecule | atoms | kept points | status | C_xc (Eh) | C_xc/n_atoms | fallback share | routes (c/f/r) |
|---|---:|---:|---|---:|---:|---:|---|
| C4H10 | 14 | 224180 | ok | 4.20314 | 0.300224 | 0 | 224180 / 0 / 0 |
| C5H12 | 17 | 270767 | ok | 5.23143 | 0.307731 | 0 | 270767 / 0 / 0 |
| C6H14 | 20 | 317354 | ok | 6.26928 | 0.313464 | 0 | 317354 / 0 / 0 |
| C7H16 | 23 | 363942 | ok | 7.31033 | 0.317841 | 0 | 363942 / 0 / 0 |
| C8H18 | 26 | 410530 | ok | 8.35402 | 0.321309 | 0 | 410530 / 0 / 0 |
| C9H20 | 29 | 457118 | ok | 9.39861 | 0.32409 | 0 | 457118 / 0 / 0 |
| C10H22 | 32 | 503706 | ok | 10.4439 | 0.326372 | 0 | 503706 / 0 / 0 |

Per-atom log-log slope: `0.1006`.

**Status: fails the per-atom design-margin target.** Every row has
`C_xc/n_atoms` above `mu/2 = 0.29` (0.300224 for C4H10 through 0.326372 for
C10H22; all totals exceed `mu = 0.58` as well). All points took the centred
route, the fallback share is 0, and the per-atom log-log slope is 0.1006 (slow
superlinear growth). No radius reduction was applied.

Per-row V1 sampling (2000 random path samples on each row's own fixture,
top order 6) passed on every alkane: no bound violations and no refused
samples, and all samples took the centred route (`2000 / 0 / 0`).

| molecule | V1 checked / samples | bound violations | refused samples | worst lower-R3 |
|---|---:|---:|---:|---:|
| C4H10 | 2000 / 2000 | 0 | 0 | -2.805e-21 |
| C5H12 | 2000 / 2000 | 0 | 0 | -5.976e-21 |
| C6H14 | 2000 / 2000 | 0 | 0 | -2.032e-19 |
| C7H16 | 2000 / 2000 | 0 | 0 | -3.699e-21 |
| C8H18 | 2000 / 2000 | 0 | 0 | -7.846e-21 |
| C9H20 | 2000 / 2000 | 0 | 0 | -1.563e-19 |
| C10H22 | 2000 / 2000 | 0 | 0 | -2.687e-21 |

Each row's `v1_row` object carries these fields alongside the tightness
metrics. The tightness row remains a recorded failure against
`C_xc/n_atoms <= 0.29`; V1 validity is separate and passes.

Reproduce with `python tools/verify_xc_remainder.py --rows alkanes --alkane-radii 1e-4`.

## Reproduction

```
python tools/regenerate.py --check --only pbe_energy
python tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe --rows v1,water,diffuse
python tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe --rows libm
python tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe --rows alkanes --alkane-radii 1e-4
```

The water and diffuse run takes about 5 minutes on the verification machine
(it prints the JSON summary and writes `--out`); V1 alone takes about 8 s after
SymPy import, and the libm row about 3 s. The alkane run (tightness plus
per-row V1) takes about 39 minutes. The probe's
`grid 3` mode builds the fine-pruned grid for the diffuse rows; its record is
copied into the JSON output. `tests/xc_remainder_test.cpp` runs in the main test
binary.
