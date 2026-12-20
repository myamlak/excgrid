# The interval remainder tier (0.30.0): closed-shell LDA programs and rows

## Scope

Release 0.30.0 extends the interval-tier remainder enclosure of 0.29.0 to the
closed-shell LDA functionals.  The shipped interval programs now cover the
pure names `slater`, `vwn5`, `vwn3` and `pw92` and the composites `svwn`
(Slater + VWN5) and `spw92` (Slater + PW92), alongside the
`pbe`, `pbe_x` and `pbe_c` programs of 0.29.0.  The public remainder API
accepts these names; other registry names still return `kUnsupported` and
unknown names `kUnknownFunctional`.  Open-shell functionals and the remaining
closed-shell GGA programs are not in this release.

The 0.29.0 PBE-family program bytes and the interval-tier version string
(`excgrid-interval-tier-1`) are unchanged.

## Runtime: arc tangent

The LDA correlation forms use arc tangent.  `include/excgrid/interval/`
adds `atan` for `Interval` and for `Taylor2<T, N>`:

- an interval encloses the endpoint arctangents outward, widened by 8 ulps
  (the same convention as `log`, `log1p`, `exp` and real powers);
- the Taylor form composes `atan` range-aware from derivatives obtained by
  differentiating `(1 + u^2) y' = 1`, namely
  `y^(k) = -(2(k-1) u y^(k-1) + (k-1)(k-2) y^(k-2)) / (1 + u^2)`.

The host-libm check measures the maximum error of the primitives against
60-digit mpmath over 5000 samples each: `log` 0.500 ulp, `log1p` 0.635 ulp,
`exp` 0.502 ulp, `sqrt` 0.500 ulp, `atan` 0.501 ulp and the same-exponent
power 0.504 ulp, all inside the outward widening.

## Generated programs

`xc_defs/lda_interval.ey` emits `generated/lda_energy.hpp` through the same
`TierInterval` pass.  Each program is a univariate templated function of
`rho`; `sigma` is not used by an LDA functional.

- Slater exchange uses the closed-shell monomial form
  `Cx * rho * rho^(1/3)`.
- VWN3 and VWN5 are rewritten in `y = 1 / sqrt(r_s)`:
  `ln(x^2 / X) = -log1p(B y + C y^2)`,
  `ln((x - X0)^2 / X) = 2 log1p(-X0 y) - log1p(B y + C y^2)` and
  `atan(Q / (2x + B)) = atan(Q y / (2 + B y))`.  This form stays finite as
  `rho -> 0` and avoids cancellation in the far tail.
- PW92 uses `P = b1 y^3 + b2 y^2 + b3 y + b4`,
  `u = y^4 / (2 A P)` and
  `Gc = -(y^2 + a1) (y^2 / P) log1p(u) / u`.

The double-precision generated energy agrees with the first-tier kernels on
closed-shell inputs over `rho = 1e-10 .. 1e4` (worst relative difference where
`|E| > 1e-12`, and absolute difference below `1e-13` for `|E| <= 1e-12`):

| functional | worst relative difference |
|---|---:|
| `slater` | 9.05e-16 |
| `vwn5` | 1.26e-15 |
| `vwn3` | 1.63e-15 |
| `pw92` | 5.75e-14 |
| `svwn` | 1.60e-15 |
| `spw92` | 5.56e-14 |

`tests/xc_remainder_test.cpp` checks these comparisons, the `atan` interval
and Taylor series, the zero-density behaviour and small analytic path checks
for `svwn`.

## Validity rows for the LDA programs

`python tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe --rows lda`
samples 2000 ordinary and 600 guard-band random `(point, direction)` paths
per functional; the exact `R3` comes from an independent SymPy expression for
the published closed-shell LDA energy density and 12-point Gauss-Legendre
integration.  Every sample passes: zero bound violations and zero refused
points.

| functional | ordinary checked | guard checked | guard routes (c/f/r) | guard floor reached | worst lower - R3 ordinary | worst lower - R3 guard |
|---|---:|---:|---|---:|---:|---:|
| `slater` | 2000 / 2000 | 600 / 600 | 552 / 48 / 0 | 48 | -1.37e-22 | -2.70e-23 |
| `vwn5` | 2000 / 2000 | 600 / 600 | 560 / 40 / 0 | 40 | -1.11e-23 | -2.91e-22 |
| `vwn3` | 2000 / 2000 | 600 / 600 | 561 / 39 / 0 | 39 | -3.13e-22 | -2.92e-21 |
| `pw92` | 2000 / 2000 | 600 / 600 | 556 / 44 / 0 | 44 | -6.44e-28 | -5.81e-21 |
| `svwn` | 2000 / 2000 | 600 / 600 | 566 / 34 / 0 | 34 | -1.19e-23 | -8.12e-22 |
| `spw92` | 2000 / 2000 | 600 / 600 | 561 / 39 / 0 | 39 | -1.52e-19 | -1.45e-21 |

## Closed-shell LDA rows on molecular grids

The twelve rows below are closed-shell SVWN fixtures on H2O, NH3, CH4, HF, N2
and CO in 6-31G and 6-31G* on a fixed level-1 PySCF grid.  The density and
direction ranges come from the 18-bit reduced-precision SCF state used by the
earlier interval-difference measurements; the row radius is the row's
`s_box` and `C_xc` is `sum_g w_g max(0, -lower_g) / s_box^2` at top order 6
with the default density floor.  The previous column is the value returned
by the earlier mean-value interval-difference bound on the same points.

| basis | molecule | s_box | points | previous C_xc | new C_xc | new / previous | routes (c/f/r) | fallback share | V1 checked | V1 bound violations | V1 refused | worst lower-R3 |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 6-31g | H2O | 8.25e-05 | 10128 | 0.06083 | 0.00692707 | 0.114 | 9683 / 445 / 0 | 1.09e-11 | 2000 / 2000 | 0 | 0 | 1.17e-21 |
| 6-31g | NH3 | 0.000165 | 12536 | 0.1416 | 0.0164012 | 0.116 | 12121 / 415 / 0 | 3.23e-12 | 2000 / 2000 | 0 | 0 | 6.5e-22 |
| 6-31g | CH4 | 2.85e-05 | 15072 | 0.02094 | 0.00259262 | 0.124 | 14502 / 570 / 0 | 2.9e-12 | 2000 / 2000 | 0 | 0 | 4.08e-23 |
| 6-31g | HF | 0.000178 | 7776 | 0.06998 | 0.0105337 | 0.151 | 7292 / 484 / 0 | 2.72e-11 | 2000 / 2000 | 0 | 0 | 6.37e-21 |
| 6-31g | N2 | 0.000169 | 10240 | 0.05707 | 0.00747787 | 0.131 | 9602 / 638 / 0 | 4.01e-15 | 2000 / 2000 | 0 | 0 | 2.46e-21 |
| 6-31g | CO | 9.9e-05 | 10360 | 0.03458 | 0.00463232 | 0.134 | 9510 / 850 / 0 | 9.96e-11 | 2000 / 2000 | 0 | 0 | 6e-22 |
| 6-31g* | H2O | 0.000125 | 10128 | 0.1216 | 0.0141913 | 0.117 | 9683 / 445 / 0 | 1.05e-11 | 2000 / 2000 | 0 | 0 | 6.94e-22 |
| 6-31g* | NH3 | 9.8e-05 | 12536 | 0.1 | 0.0120094 | 0.120 | 12122 / 414 / 0 | 2.89e-12 | 2000 / 2000 | 0 | 0 | 2.1e-22 |
| 6-31g* | CH4 | 3.1e-05 | 15072 | 0.0282 | 0.00363879 | 0.129 | 14502 / 570 / 0 | 2.38e-12 | 2000 / 2000 | 0 | 0 | 2.94e-23 |
| 6-31g* | HF | 9.3e-05 | 7776 | 0.0718 | 0.0082978 | 0.116 | 7292 / 484 / 0 | 2.2e-11 | 2000 / 2000 | 0 | 0 | 4.96e-22 |
| 6-31g* | N2 | 7.3e-05 | 10240 | 0.04906 | 0.00716653 | 0.146 | 9602 / 638 / 0 | 2.81e-15 | 2000 / 2000 | 0 | 0 | 4.24e-22 |
| 6-31g* | CO | 0.000129 | 10360 | 0.09883 | 0.0140489 | 0.142 | 9506 / 854 / 0 | 1.82e-10 | 2000 / 2000 | 0 | 0 | 6.85e-22 |

All twelve rows have `new C_xc` below the previous interval-difference value
(ratios 0.114 to 0.151) and no refused points.  The fallback route covers the
far-tail points whose lower box edge reaches the density floor or whose
`a / rho` ratio can exceed one; its share of `C_xc` is below `2e-10` on every
row.  Each row's 2000 V1 samples pass with zero bound violations and zero
refused samples; the small positive `worst lower-R3` entries are within the
`1e-12 |f0|` numerical tolerance used by the check.

Recomputing the bound ratios with the new `C_xc` under the same state and
radius procedure as the previous rows (same states and observed relaxation)
lowers both ratios on every row:

| basis | molecule | previous B/relax | new B/relax | previous min(B,B2)/relax | new min(B,B2)/relax |
|---|---|---:|---:|---:|---:|
| 6-31g | H2O | 6.13 | 5.554 | 1.319 | 1.238 |
| 6-31g | NH3 | 5.95 | 4.382 | 2.100 | 1.426 |
| 6-31g | CH4 | 2.41 | 2.366 | 1.020 | 1.018 |
| 6-31g | HF | 5.16 | 3.978 | 1.362 | 1.324 |
| 6-31g | N2 | 4.23 | 3.852 | 1.413 | 1.307 |
| 6-31g | CO | 3.36 | 3.213 | 1.174 | 1.152 |
| 6-31g* | H2O | 5.93 | 4.825 | 1.751 | 1.400 |
| 6-31g* | NH3 | 5.03 | 4.199 | 1.490 | 1.284 |
| 6-31g* | CH4 | 1.75 | 1.699 | 1.021 | 1.020 |
| 6-31g* | HF | 4.28 | 3.877 | 1.257 | 1.192 |
| 6-31g* | N2 | 3.95 | 3.904 | 1.221 | 1.194 |
| 6-31g* | CO | 4.42 | 3.878 | 1.531 | 1.355 |

## Reproduction

The molecular row measurements and the committed row tool were run with
PySCF 2.14.0 and NumPy 2.5.2 on Linux; the level-1 grid and the fixture
arrays depend on those versions.

```
python tools/regenerate.py --check --only lda_energy,pbe_energy
python tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe --rows lda
python tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe --rows libm
python tools/verify_lda_rows.py --probe build/excgrid-xc-remainder-probe --jobs 4 --check --out lda_rows.json
```

`tools/verify_lda_rows.py` builds the twelve closed-shell SVWN rows
deterministically from PySCF (the level-1 grid, the 18-bit reduced-precision
SCF state and the S-metric direction ranges), replays the probe, recomputes
each row's `C_xc`, the per-row V1 samples and the replacement B ratios, and
prints the values in the two tables above.  `tests/xc_remainder_test.cpp` runs
in the main test binary.
