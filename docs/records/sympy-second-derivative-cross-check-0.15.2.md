# The SymPy second-derivative cross-check

This record carries the evidence infrastructure of Q-653: an independent
symbolic differentiation of each kernel's `.ey` energy, compared entry by entry
with the C++ materialised second-derivative matrix. It ships with 0.15.2.

> Amended 2026-12-03: the two TPSS transcriptions landed and are checked —
> `tpss_x` symbolically, `tpss_c` on the numeric route with a measured kernel
> bound; see "The TPSS transcriptions".

## What the check certifies

For each covered kernel the script differentiates the energy transcribed from
`xc_defs` at 40-digit mpmath precision and compares every packed
upper-triangle entry with the probe's matrix:

    |H_cpp - H_sympy| <= max(abs_floor, rel * |H_sympy|)

The default is relative 1e-12 with an absolute floor 1e-14. The comparison
names the worst entry, and a per-cell override (P86's sigma-sigma cells,
below) is stated with its measured reason.

What it certifies is the `.ey` expression and its differentiation â€” not the
physics. A wrong energy that both sides share would pass unchanged.

## The probe contract

`tools/kernel_probe.cpp`'s `second <name> <point>` mode prints one JSON Lines
record per point:

- `schema` (`excgrid_kernel_probe_d2_v1`), `kernel`, `status`;
- `active_components`: the identifiers in identifier order, `active_count`;
- `layout` (`upper_row_major_packed`), `upper_count`, and every `upper` entry
  (zeros included) at `max_digits10`.

Refusals are explicit records (`status: refused`), never an all-zero matrix.
Widths and entry counts follow the public contract: 2/3 (LDA), 5/15 (GGA),
7/28 (tau).

## The five points

Closed shell `(0.31, 0.31)`, open shell `(0.31, 0.22)`, dense `(1.00, 0.80)`,
dilute `(0.02, 0.01)`, and a large-gradient point
`(0.31, 0.22; sigma = 1.0, 0.5, 0.8)`. The gradients are non-zero: the raw
symbolic second derivative of a GGA energy divides by `sqrt(sigma)`, and the
zero-gradient corner is the kernels' guarded limit, covered by the C++ corner
tests, not by this generic-point check.

## Coverage and cost

The plan's three-way split: the blocking group runs on every PR, the advisory
group nightly (the expensive GGA correlation forms), and the tau tier nightly.

| Generated kernel | Width | Entries | Group | Status |
|---|---:|---:|---|---|
| slater | 2 | 3 | blocking | checked |
| vwn5 | 2 | 3 | blocking | checked |
| vwn3 | 2 | 3 | blocking | checked |
| pw92 | 2 | 3 | blocking | checked |
| becke88 (hand-derived sigma-sigma included) | 5 | 15 | blocking | checked |
| pw91_x | 5 | 15 | blocking | checked |
| pbe_x | 5 | 15 | blocking | checked |
| revpbe_x | 5 | 15 | blocking | checked |
| rpbe_x | 5 | 15 | blocking | checked |
| mpw91_x | 5 | 15 | blocking | checked |
| pbesol_x | 5 | 15 | blocking | checked |
| lyp | 5 | 15 | advisory | checked |
| pbe_c | 5 | 15 | advisory | checked |
| pw91_c | 5 | 15 | advisory | checked |
| p86 (piecewise, per-cell bound) | 5 | 15 | advisory | checked |
| tau_x | 7 | 28 | nightly | checked |
| tpss_x | 7 | 28 | nightly | checked (symbolic) |
| tpss_c | 7 | 28 | nightly | checked (numeric route, kernel bound) |

Measured on the development machine (WSL, Python 3.14/SymPy 1.14.0): the
blocking group is about three minutes for the eleven kernels; the advisory
group is 15 min 16 s for the four GGA-correlation kernels (P86 alone is 45 s);
tau_x is about a minute; tpss_x symbolically and tpss_c on the numeric route
are each well under a minute.

| Group | Kernels | Measured |
|---|---|---|
| blocking | 11 | ~2.5-3.5 min |
| advisory | 4 | 15 min 16 s |
| nightly | tau_x, tpss_x, tpss_c | about a minute each |

## P86's sigma-sigma cells

P86's piecewise LDA piece is mirrored as a SymPy `Piecewise` on the kernel's
own `rs >= 1` condition, so each point selects the same branch. The six
sigma-sigma cells are the generically differentiated gradient term; their
double evaluation carries cancellation noise against the exact reference:
measured 2026-12-01, worst 7.4e-12 relative at the dilute point. Those six
cells carry a per-cell bound of 1e-10 (the cells are checked, not exempted);
every other entry keeps the default bound.

## The TPSS transcriptions

`tpss_x` is checked symbolically like the other kernels.  `tpss_c` is not: its
symbolic composition (the two spin-channel PBE-correlation substitutions and
their sums, `excgrid_defs.ys:547-565`) did not complete in measured runs
(more than twelve hours of CPU on one core), so the transcription is
evaluated numerically — the PBE piece lambdified once, the rest in plain
mpmath arithmetic with every TINY addition where the source has it — and
differentiated by Richardson-extrapolated central differences at 120 digits
with steps 1e-9 / 5e-10 (truncation ~1e-25, round-off ~1e-50).  The numeric
differentiation was calibrated against the symbolic route on `pbe_x`: the two
agree to 1e-13 of the default bar.

The kernel's own double evaluation of the tpss_c second derivatives carries a
measured worst of 1.24e-10 relative on the committed points (the dilute point,
the (rhoB, sigmaBb) cell): the generated expressions pass through the
spin-channel correlations at rho = 0, where the TINY (1e-16) denominators
condition them.  The kernel therefore carries a measured bound of 1e-9 / 1e-12
(eight times the measured worst); a transcription error is O(1e-2) and still
fails.  The corrupt-entry control is exercised on this path too.

## The corrupt-entry control

`EXCGRID_TEST_CORRUPT_D2=1` perturbs one entry per point; the run must then
report mismatches and its corrupt-mode exit encodes the control (success means
the injected error was caught). `ci.yml` runs the control on the oracle leg.

## CI

- `requirements-verif.txt` pins `sympy==1.14.0` and `mpmath==1.3.0`.
- `ci.yml`, oracle leg: the blocking group plus the corrupt-entry control.
- `.github/workflows/sympy-d2-scheduled.yml`: the advisory and nightly groups on
  a schedule, with a 240-minute job bound (to be tightened from the measured
  advisory time).
