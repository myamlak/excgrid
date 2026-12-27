# Spin-polarised interval-tier correlation and remainder (0.39.0)

The interval tier gains spin-polarised LDA and PBE correlation programs, spin
point evaluation bounds, and a spin-resolved path-remainder API on top of the
0.35.0 closed-shell two-sided remainder, C2 and point-evaluation additions, the
0.36.0 sparse grid weight-derivative additions, the 0.37.0 grid/XC
public-contract hardening and the 0.38.0 LC-BLYP and fixed-grid additions.  The
closed-shell programs and their fixtures are unchanged relative to 0.38.0.

## Algebra and generated programs

The spin correlation interface is canonical in `(rho_A, rho_B, gamma)` with
`gamma = |grad rho_A + grad rho_B|^2 = sigma_AA + 2 sigma_AB + sigma_BB`.
Generated straight-line programs are:

- `generated/spin_lda_energy.hpp`: `SlaterExchangeEnergySpin`,
  `Vwn5CorrelationEnergySpin`, `Vwn3CorrelationEnergySpin`,
  `Pw92CorrelationEnergySpin`, `SvwnEnergySpin`, `Spw92EnergySpin`, and the
  explicit fully-polarised `*OneSpin` branches.
- `generated/spin_pbe_correlation.hpp`: `PbeCorrelationEnergySpin` and
  `PbeCorrelationOneSpin`.

The optional small-`p` even-series helper for `F_z` was deferred; the direct
rational-power form remains a sound enclosure.  No three-variable Taylor type
was added: point bounds use the three pairwise bivariate passes.

The definitions in `xc_defs/excgrid_interval_defs.ys` use positive density
fractions: `u_A = 2/(1 + rho_B/rho_A)`, `u_B = 2 rho_B/(rho_A + rho_B)`,
`z = (1 - rho_B/rho_A)/(1 + rho_B/rho_A)`, and the exact factored
`1 - z^4 = u_B(1+z)(1+z^2)`.  The ratio form keeps the interval enclosure of
`z` and `u_A` tight when `rho_A` and `rho_B` vary over a path box.  The spin
stiffness is the exact public `D_2 = 4/[9(2^{1/3}-1)]`, not the rounded
`1.709921`; the Tiny guard encloses both conventions as
`[1 - 2^-53, 1]`; the compiled scalar uses `1 - 2^-53`.

PBE correlation uses the exact compressed `expm1` form with
`r = ((beta/gamma_P) t^2)/b` and
`log1p(1/(1+b) - 1 + r + r^2) - log(1 + r + r^2)`.  This is algebraically equal
to `log1p(-b^3/(D(1+b)))` but keeps both logarithm arguments positive for
interval boxes over the spin densities and gradient invariant, where the
unrewritten argument enclosure can cross `-1`.  The generator printer gained
`ExpM1`, `SpinGuard` and `SpinTiny`, and spin-arity emitters; the closed-shell
interval outputs are unchanged and still regenerate identically.

## Point bounds and remainder routing

`include/excgrid/xc_spin_remainder.hpp` and `src/xc_spin_remainder.cpp` add:

- `XcSpinPointEvaluationBounds`: three pairwise `Taylor2<Interval, 2>` passes
  `(rho_A, rho_B)`, `(rho_A, gamma)` and `(rho_B, gamma)`; repeated enclosures
  are intersected, factorial factors are restored (`f_AA = 2 c_20`), and
  `Taylor2` remains bivariate.  Equal-spin points intersect the symmetric
  derivative slots and the spin pair is canonicalised so spin swap is
  bit-identical.
- `XcSpinSigmaBounds`: the `(1, 2, 1)` sigma Jacobian mapping
  `v_sigma = J^T v_q`, `H_sigma = J^T H_q J`.
- `XcSpinRemainderLowerBound` and its batch form: a `Taylor1<Interval, N>`
  path over `rho_A(t) = rho_A + t r_A`, `rho_B(t) = rho_B + t r_B`,
  `gamma(t) = gamma_0 + 2 t x + t^2 y`, asymmetric density intervals, and
  Taylor-Lagrange weights, with `x in [-sqrt(gammaGrad) b, sqrt(gammaGrad) b]`;
  `gammaGrad` is authoritative and `direction.gradNormTotal` is rejected as
  `kInvalidArgument` when it disagrees with `sqrt(gammaGrad)` beyond a tight
  rounding tolerance.  Point terms `c_3..c_{N-1}` and segmented `c_N` are
  evaluated with the interval `gamma` enclosure intersected with `[0, inf)`.
  The returned `RemainderBound` populates `lower`, `route`, `reason` and
  `segments`; the closed-shell `upper` and `c2` fields remain at their `0.0`
  placeholders and claim no upper or C2 bound for the spin API.
- `SpinEdgeGuard` / `SpinRemainderDirection`: structural empty spin
  (`rank == 0`, zero density and zero radii) routes to the explicit
  fully-polarised one-spin program; a non-empty channel requires
  `rho_s > 0`, the path-minimum guard `S |psi_s| < sqrt(rho_s - a_s^-)` and
  the separate density-box requirement `rho_s - a_s^- > 0` (the point API
  checks `S |psi_s| < sqrt(rho_s)` at the point).  Edge failures are named
  `xc.remainder.spin-edge.A` / `.B` through `ErrorCode::kSpinEdgeA/B`
  (values 7 and 8, appended after `kNumericalFailure = 6`;
  `XcSpinEdgeRefusalName`) or `RemainderBound` reason `3`/`4`
  (`XcSpinRemainderReasonName`).  A non-finite spin jet returns refused route
  `2` with reason `2`; no value-only fallback is claimed for the spin API.
  `RemainderBoundOptions::densityFloor`, `fallbackPathPieces` and
  `fallbackLadderRungs` are validated but unused on the spin route.

Supported spin names are `slater`, `vwn5`, `vwn3`, `pw92`, `svwn`, `spw92` and
`pbe_c`.  `pbe_x` and `pbe` return `kUnsupported`: the spin exchange is
composed externally by the exact spin-scaling identity, while this API carries
the correlation/LDA interval programs.

## Verification

Independent high-precision fixture table (energy densities in Hartree/bohr^3,
`rho = rho_A + rho_B = 1`, `gamma = 0.05` for PBE, exact `c = 1 - 10^-16`
convention); the generated double programs agree with the published values to
at most `2.8e-17` absolute:

| rho_A | rho_B | VWN5 | VWN3 | PW92 | PBE correlation |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.5 | -0.0715926123067906597 | -0.0918004225662869518 | -0.0712003135983903252 | -0.0709890324029872838 |
| 0.6 | 0.4 | -0.0706530883220097350 | -0.0906628813441333842 | -0.0702545713075142397 | -0.0700442468596988982 |
| 0.9 | 0.1 | -0.0537984066465731812 | -0.0722584218672016469 | -0.0534540391391789027 | -0.0532618671811482605 |

Fully-polarised one-spin fixtures at `rho_A = 1`, `rho_B = 0`, `gamma = 0.05`
also agree to at most `3e-17`: VWN5 `-0.0373592113165607127`, VWN3
`-0.0586618119627831522`, PW92 `-0.0374279447531902690`, PBE correlation
`-0.0372611100765838343`.

Tests in `tests/xc_spin_interval_test.cpp` and
`tests/xc_spin_remainder_test.cpp` cover the interval primitives (`expm1`
Taylor composition, `spin_guard`, `spin_tiny`), fixtures, closed-shell
reduction, wide polarised interval boxes, one-spin routing, spin-edge refusals,
bitwise spin swap, sigma mapping, three-pass `Taylor2` extraction, batch
equality, segment/top-order validity and invalid domains.

The independent verifier `tools/verify_xc_spin_remainder.py` samples actual
spin-density and spin-gradient changes, retains the geometric coupling
`x = g . (h_A + h_B)`, `y = ||h_A + h_B||^2`, evaluates the published formula
with three-variable automatic differentiation and 16-point Gauss-Legendre
integration, and checks every certified lower bound against the path remainder.
It also checks 1/2/4/8 segment validity, spin swap, empty-spin and edge
refusals, deliberately broken controls (rounded `D_2`, `1 - zeta` loss, omitted
`phi` from `t^2`, omitted `phi^3`, half spin fractions, omitted `2 y f_gamma`),
and an optional PySCF/Libxc numeric oracle.

Protocol invariants: `F_z(0)=0` and `phi(0)=1` follow from the generated
spin forms and are exercised through the closed-shell reduction test; evenness
of the spin energies, the factored identity
`1 - z^4 = u_B(1+z)(1+z^2)` and the `gammaGrad = 0` closed-shell PBE reduction
are asserted directly in `AlgebraicSpinInvariants`; `f''_z(0)` is the public
exact `D_2 = 4/[9(2^{1/3}-1)]`, emitted as `1.70992093416136561755` rather than
the rounded `1.709921`; the compressed PBE expression reduces to
`rho * epsilon_c^{PBE,LDA}` at `gammaGrad = 0` by the generated identity
`r = x/b = 0` giving `log1p(1/(1+b)-1) - log(1) = -log(1+b) = -q`.  The
minimum-density spin-edge guard and the `gradNormTotal` reconciliation are
covered by dedicated point/remainder tests and verifier refusal rows.

The final verification run used 256 geometric-path samples for each of
`pbe_c`, `vwn5`, `vwn3`, `pw92`, `slater`, `svwn` and `spw92`, with zero bound
violations in all seven, zero failures in the point, refusal, level and control
rows, and zero failures in the optional PySCF oracle row.

## Reproduce

```sh
python tools/regenerate.py --check --only pbe_interval,lda_interval,spin_lda_interval,spin_pbe_correlation
python tools/check_freshness.py
cmake --build build --target excgrid-xc-spin-remainder-probe excgrid-tests
./build/excgrid-tests --gtest_filter='IntervalPrimitive*:XcSpin*'
python tools/verify_xc_spin_remainder.py --probe build/excgrid-xc-spin-remainder-probe \
    --rows all --samples 256 --functional all
```
