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
  returns `c2 = 0`.  Nonzero C2 data require a positive-density point:
  `rho = 0` with any nonzero C2 field returns `kInvalidArgument` instead of a
  false zero coefficient.  The legacy zero-density constant-path shortcut
  (`a = b = 0`, no C2 data) is preserved and returns zero remainder with
  `c2 = 0`.  All supplied C2 radii, `a`, `b` and `radius` must describe the
  same physical perturbation scale; the API cannot infer that provenance.
- The base `sigma` is authoritative for `|grad rho|^2`.
  `direction.gradNorm` must satisfy
  `|gradNorm - sqrt(sigma)| <= 64 epsilon max(1, sqrt(sigma))`; disagreement
  returns `kInvalidArgument` (single and batch), and an accepted discrepancy is
  canonicalised to `sqrt(sigma)` before outward widening.
- Non-negative input radii are widened upward by one ulp before interval
  evaluation; exact zero remains zero.  The path-jet and centred routes now
  track both endpoints of every valid enclosure, and the fallback route
  returns a finite upper bound from the full-box path pieces.
- `XcPointEvaluationBounds(functional, rho, sigma)` evaluates the shipped
  program over a zero-width input point box and returns outward-rounded
  enclosures of the energy density `e_xc`, first derivatives `(vRho, vSigma)`
  and second derivatives `(fRhoRho, fRhoSigma, fSigmaSigma)`.  The input point
  box has zero width; the result intervals have small nonzero widths that bound
  the pointwise evaluation error.  It requires `rho > 0` and `sigma >= 0`
  (zero density returns `kInvalidArgument`), and it returns
  `kInvalidArgument` if any of the six outputs is non-finite.

A caller with signed grid weights uses `sum_g |w_g| max(-lower_g, upper_g)`
for the cubic term and `sum_g |w_g| c2_g` for the diagonal term, dividing by
`s^2`.  The old lower-only sum over positive weights is not a bound when
negative weights are present.

**Binary ABI note.**  `RemainderDirection` and `RemainderBound` both grew
(five trailing C2 fields and two trailing `upper`/`c2` fields), changing
`sizeof` and member offsets.  Source aggregate initialisation such as
`RemainderDirection{a, b, gradNorm}` and
`RemainderBound{lower, route, reason, segments}` remains valid through the
defaulted trailing members, but pre-compiled binary consumers must rebuild
against 0.35.0.

## Evidence

`tests/xc_remainder_test.cpp` (33 tests in the remainder/interval suites
passing locally):

- random path remainders lie inside `[lower, upper]`;
- a density-boundary direction one ulp below `rho` is refused after outward
  rounding;
- `gradNorm` substantially too small or too large returns `kInvalidArgument`
  in single and batch calls, while a roundoff-level discrepancy is accepted and
  canonicalised to the `sqrt(sigma)` result;
- zero-density calls with any nonzero C2 field return `kInvalidArgument`, at
  both zero and positive `sigma`, while the legacy all-zero direction returns
  zero remainder and `c2 = 0`;
- the LDA C2 value matches the analytic Slater closed form; the PBE C2 value
  matches an independent long-double bivariate second-order AD block-norm
  reference with all three blocks contributing; zero C2 fields give `c2 = 0`;
- point-evaluation intervals for all nine shipped names cover all six slots
  and are finite; Slater, `pbe_x`, `pbe_c` and `pbe` are checked against the
  independent analytic/AD oracle in addition to generated double evaluation;
  zero-density Slater and PBE calls return `kInvalidArgument`; non-finite
  point evaluations at positive inputs also return `kInvalidArgument`; unknown
  and unsupported names refuse by name.

Local high-precision gate (`tools/verify_xc_remainder_two_sided.py` with
mpmath): 10,000 random PBE points/directions and 2,000 Slater points checked,
zero refusals, zero violations; minimum lower/upper slack
`1.121e-15`/`1.566e-15` for PBE and `1.938e-15`/`2.864e-15` for Slater.  The
deterministic fallback gate passes two fixed low-density points whose path jet
is non-finite: both return route `1` and their high-precision `R3` lies inside
`[lower, upper]`.  The PBE C2 gate independently obtains the block norms and
polynomial terms with all three blocks positive: reference
`N11 = 0.505538520828`, `N12 = 0.044145862417`, `N22 = 0.013392522959` and
`c2 = 4.2037926380037e-8` versus the reported `4.2037926380068e-8`
(relative error `7.32e-13`); zero Slater C2 inputs give `c2 = 0`.

Water on PySCF 75 x 230 and 75 x 266 unpruned grids (negative weights present),
from
`python3 tools/verify_xc_remainder_two_sided.py --probe build/excgrid-xc-remainder-probe --water-grid pyscf --jobs 4`
(the water-grid default is now `pyscf`; the gate fails closed on any API error
or refused route and reports zero refusals):

| angular points | points | negative weights | old positive-only sum | new signed lower | new signed upper | new abs bound |
|---:|---:|---:|---:|---:|---:|---:|
| 230 | 47,812 | 1,212 | 0.119438991 | -0.148085715 | 0.148178901 | 0.148228928 |
| 266 | 55,470 | 3,718 | 0.094230115 | -0.097647513 | 0.097740699 | 0.097757192 |

## What remains

Open-shell spin-polarised interval programmes are a separate change.  Apart
from enforcing the `sigma`/`gradNorm` invariant and rejecting C2 requests at
zero density, the closed-shell API and its existing fixtures remain
behaviour-compatible when the new C2 fields are left zero.
