# r2SCAN and SCAN meta-GGAs (0.32.0)

This record adds the r2SCAN and SCAN meta-GGA exchange, correlation and
combined entries, with order-1 kernels and full 28-entry second-derivative
tiers, and with the third-derivative tier refused through an empty mask.  It
also adds the one-variable piecewise helper mechanism those switching
functions need and the GGA-skeleton arity refusal that stops a seven-variable
definition from entering the five-variable path.

## Scope

The six registry names:

- exchange halves: `r2scan_x`, `scan_x`;
- correlation halves: `r2scan_c`, `scan_c`;
- combined entries at unit weight: `r2scan`, `scan`.

The registry grows from 35 to 41 names.  All six belong to the tau tier (the
same seven collinear components as TPSS), so the tau-tier set is now ten
names: `tau_x`, `tpss_x`, `tpss_c`, `tpss`, `r2scan_x`, `r2scan_c`, `r2scan`,
`scan_x`, `scan_c`, `scan`.  Every one publishes an empty
`ThirdDerivativeMask()` and refuses the third tier with
`kRefusedUnsupportedCapability`; the served third-tier set stays at 31 names.

The formulas are transcribed from the published r2SCAN (Furness, Kaplan, Ning,
Perdew and Sun, J. Phys. Chem. Lett. 11, 8208 (2020), with the 2020 correction
11, 9248 (2020)) and SCAN (Sun, Ruzsinszky and Perdew, Phys. Rev. Lett. 115,
036402 (2015)) definitions as carried by Libxc 7.0.0's maple sources.  The
SCAN correlation's PBE-like term uses the Hu-Langreth beta(rs), as Libxc's
SCAN does, not the constant beta of `pbe_c`; the r2SCAN correlation uses the
same beta(rs) and the regularized gradient correction through `p` and the
`Delta` constants.

The piecewise switching functions are one-variable helpers emitted in the
generated kernel file (`struct ExHelper2 { double v, d1, d2; }` and one inline
function per helper); each region's value and first two derivatives are
produced by yacas differentiating that region's one-variable expression.  The
SCAN switch cutoffs and the `g_x` guard are derived in `excgrid_generate.ys`
as the largest argument at which the value and first two derivatives fall
below 1e-30 by bisection on the closed forms.  The generator also refuses a
`tauA`/`tauB` carrying definition passed through the five-variable GGA
skeleton, and `tools/regenerate_test.py` drives that reproduced failure.

## Device policy

The six names are `host-only` rows in `cuda/xc_dispatch_table.txt`: their
device parity bounds are unmeasured on the GPU, so the device batch API
refuses them by name with `kInvalidFunctional`, as it does for the two
range-separated rows, and the measured parity bounds table is unchanged.  The
four device kernels are generated and compiled into `excgrid-xc-device` for a
later bounds measurement to flip the rows without regenerating them.
`tests/cuda_dispatch_test.cpp` pins the host-only list to the eight names
`sr_becke88_w033`, `cam_b3lyp`, `r2scan_x`, `r2scan_c`, `r2scan`, `scan_x`,
`scan_c` and `scan`.

## Evidence

- `tests/scan_test.cpp`: Libxc 7.0.0 reference rows at three generic points for
  all four halves and the two composites (1e-12 on energy density, 1e-10 on
  the seven first derivatives); the 28-entry tier against central finite
  differences of its own first derivatives; uniform-gas, exchange
  uniform-scaling and one-electron self-interaction exact conditions each
  beside a broken control; the r2SCAN switch at its 2.5 join (value and slope
  with their recorded rounded-coefficient offsets, and the second-derivative
  jump recorded as 1.816369214161628e-09); zero-gradient and spin-edge
  finiteness;
  and a deterministic log-grid sweep.
- `tools/verify_scan.py`: ten thousand points over (rho, gradient, alpha),
  including alpha -> 0, alpha = 1 +- 1e-6, alpha = 2.5 +- 1e-9, zero gradient
  and one spin empty, compared against Libxc 7.0.0 through
  `pyscf.dft.libxc.eval_xc`.  The one-spin-empty points are finiteness checks
  rather than oracle comparisons: Libxc's driver clamps an individual spin
  density and tau to its own thresholds, which moves the empty-spin
  derivatives.
- `tools/regenerate_test.py`: the arity-refusal case was added beside the two
  exit-0 reproduced failures.
- The numeric-contract reference was regenerated for 41 functionals x 33
  points x 2 tiers = 2706 results (was 2310).

Local runs (2026-12-21, Linux, gcc 15.2.0, Release): the full test suite
passes 282/282 tests in 52 suites (76.7 s).  `tools/verify_scan.py` checks
10,000 points against Libxc 7.0.0 (pyscf 2.14.0) with 0 failures for all six
entries: worst relative deviations `r2scan_x` 1.224e-11, `r2scan_c` 9.397e-14,
`r2scan` 1.485e-11, `scan_x` 2.599e-11, `scan_c` 4.134e-14 and `scan`
3.117e-11, with 110 finite one-spin-empty checks per entry.
`tools/verify_third_derivatives.py` reports 10/10 refused registry names
refused by name.  The regenerated numeric-contract reference (41 functionals x
33 points x 2 tiers = 2706 results; gcc 15.2.0, x86_64-64, Release, fp off,
revision `ddee70b5`) self-compares with 0 violations, and the 2310 former
records differ from the previous reference by 0.  `tools/regenerate_test.py`
passes 6/6 checks, `tools/check_freshness.py` reports the 35 codegen inputs
current, `tools/gen_cuda_dispatch.py --check` matches its table,
`tools/regenerate.py --check --only tau_x,slater_exchange,pbe_exchange`
regenerates both host and device outputs byte-identically,
`tests/scan_test.cpp` is clang-format clean, and `git diff --check` is clean.

## Residuals

- The rSCAN polynomial coefficients are the published 12-decimal values
  Libxc 7.0.0 carries.  They leave a small discontinuity at the 2.5 join:
  2.9400190528793155e-10 in value and 7.883013718801534e-10 in the first
  derivative, with a 1.816369214161628e-09 second-derivative jump.  The
  exact coefficients derived from the published conditions make the join
  continuous to 1e-14 but differ from Libxc 7.0.0's rounded polynomial (for
  example by 4.76e-11 in the exchange energy density at the join); the shipped
  coefficients match the oracle and the offsets are pinned by the test.
- The kernels do not reproduce Libxc's driver-level Fermi-hole clamp
  `sigma <= 8 rho tau`; as with TPSS, the unclamped expression is evaluated.
  The point-check sample uses nonnegative spin alphas, the physical region
  where the clamp is inactive.
- The SCAN switch cutoff is the derived 1e-30 guard; Libxc 7.0.0 cuts where
  the exponential reaches machine epsilon, so the two differ only inside the
  narrow neighbourhood of alpha = 1 where both values and derivatives are
  negligibly small.  The point check covers alpha = 1 +- 1e-6.

## Generation and freshness

The four new `.ey` sources, their host targets and their device targets are
regenerated by `tools/regenerate.py`; the freshness manifest is rewritten by
the full run.  Measured serial host regeneration times: `r2scan_correlation`
330.7 s, `scan_correlation` 172.0 s, `scan_exchange` 58.0 s and
`r2scan_exchange` 47.3 s.  The serial host total grows from about 105 to about
115 minutes, and the `--check` mode regenerates into a temporary tree at about
twice that cost; the codegen-freshness job timeout is therefore raised from
240 to 300 minutes to keep about 30% margin over the check run.
