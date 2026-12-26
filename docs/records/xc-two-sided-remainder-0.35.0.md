# Two-sided XC remainder bounds, diagonal C2 term and point evaluation bounds

This record carries the closed-shell interval-tier additions that make the
pointwise XC remainder usable with signed grid weights and supply the explicit
evaluation-error enclosures needed by downstream certificates.

## What changed

- `RemainderBound` gains `upper` and `c2`.  For the certified path-jet and
  fallback routes, `lower <= R3 <= upper` on the same domain as before; `c2` is
  a non-negative upper bound on the diagonal-block second-order energy density
  coefficient formed from absolute block norms
  `N11 = |f_rr|/2`, `N12 = |f_rs| |grad rho|` and
  `N22 = max(|f_s|, |f_s + 2 f_ss |grad rho|^2|)`:
  `c2 = N11 (2 y1r er + er^2) + 2 N12 (y1r eh + er y1h + er eh)
  + N22 (2 y1h eh + eh^2)`, with `e = y2 + s^2 y1`.
- `RemainderDirection` gains optional `y1Density`, `y1Gradient`,
  `y2Density`, `y2Gradient` and `radius`; all zero reproduces the old API and
  returns `c2 = 0`.
- Non-negative input radii are widened upward by one ulp before interval
  evaluation; exact zero remains zero.  The path-jet and centred routes now
  track both endpoints of every valid enclosure, and the fallback route
  returns a finite upper bound from the full-box path pieces.
- `XcPointEvaluationBounds(functional, rho, sigma)` returns outward-rounded
  zero-width interval enclosures of the energy density `e_xc`, first
  derivatives `(vRho, vSigma)` and second derivatives
  `(fRhoRho, fRhoSigma, fSigmaSigma)` for the same closed-shell LDA and PBE
  names as the remainder API.

A caller with signed grid weights uses `sum_g |w_g| max(-lower_g, upper_g)`
for the cubic term and `sum_g |w_g| c2_g` for the diagonal term, dividing by
`s^2`.  The old lower-only sum over positive weights is not a bound when
negative weights are present.

## Evidence

`tests/xc_remainder_test.cpp` (31 tests in the remainder/interval suites
passing locally):

- random path remainders lie inside `[lower, upper]`;
- a density-boundary direction one ulp below `rho` is refused after outward
  rounding;
- the LDA C2 value matches the analytic Slater closed form, the PBE C2 value
  is positive, and a zero-C2 record check is refused;
- the zero-width point evaluation intervals enclose independently evaluated
  PBE values and second derivatives and cover all shipped LDA names; unknown
  and unsupported names refuse by name.

Local high-precision gate (`tools/verify_xc_remainder_two_sided.py` with
mpmath): 10,000 random PBE points/directions and 2,000 Slater points checked,
zero refusals, zero violations; minimum lower/upper slack
`1.121e-15`/`1.566e-15` for PBE and `1.938e-15`/`2.864e-15` for Slater.

Water on PySCF 75 x 230 and 75 x 266 unpruned grids (negative weights present):

| angular points | points | negative weights | old positive-only sum | new signed lower | new signed upper | new abs bound |
|---:|---:|---:|---:|---:|---:|---:|
| 230 | 47,812 | 1,212 | 0.119438991 | -0.148085715 | 0.148178901 | 0.148228928 |
| 266 | 55,470 | 3,718 | 0.094230115 | -0.097647513 | 0.097740699 | 0.097757192 |

## What remains

Open-shell spin-polarised interval programmes are a separate change.  The
closed-shell API and its existing fixtures remain behaviour-compatible when the
new C2 fields are left zero.
