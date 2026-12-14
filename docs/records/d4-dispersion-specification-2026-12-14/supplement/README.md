# Frequency and timing records

This directory holds the stationary-point frequency records, their scripts and
the timing table behind the accompanying manuscript.

## Stationary-point dimer frequencies

The two frequency records in this directory are the inputs and outputs of the
frequency calculations:

- `frequency_stationary_def2tzvp.json` — the PBE-D4/def2-TZVP minimum of the
  S22 water dimer (PySCF and geomeTRIC), its twelve harmonic frequencies, the
  direct D4 shift from the analytic D4 Hessian (first order and exact
  diagonalisation), and the analytic-versus-reference agreement.
- `frequency_pbe_only_def2tzvp.json` — the plain-PBE/def2-TZVP minimum used
  for the total D4 effect (the difference between the two sets of
  frequencies).
- `freq_stationary_basis.py` — the script that produced both records.

The two frequency records are the pre-release measurements. At the v0.26.1
release the direct shifts agree with the analytic Hessian under review for
dftd4 and with the reference program's finite differences to $1.6\times10^{-8}$
cm$^{-1}$, where the pre-release agreement was $1.1\times10^{-7}$; the printed
frequencies and shifts do not change.

- `frequency_methane_dimer_def2tzvp.json` — the PBE-D4/def2-TZVP minimum of
  the S22 methane dimer (same recipe), its 24 harmonic frequencies, the direct
  D4 shift (first order and exact) from the excgrid v0.26.1 analytic Hessian,
  from the dftd4 PR #410 analytic Hessian and from dftd4 4.3.1 finite
  differences (largest disagreement 1.6e-7 cm-1). Plain PBE was not optimised
  for this dimer.
- `freq_dimer.py` — the script for the methane record (`freq_stationary_basis.py`
  with the system name as a sixth argument).

## Per-element convention figure

`figures/element-errors.pdf` (Fig. 1) is drawn by `figures/make_fig.py` from
`figures/element_errors.json`: the 425 element-probe energies of
`tests/data/generated/d4_element_probe_oracle.hpp` evaluated with
`excgrid-d4-variant-energies` built at v0.26.1 for each value of
`EXCGRID_D4_CONVENTIONS`, reduced to the largest relative difference per
element.

## Hessian timing

- `hessian_timing.json`, in the deposit's `measurements/` directory, holds the
  timing record behind the timing table of the manuscript: six systems from water (3 atoms) to a
  polyalanine oligomer (203 atoms), the analytic Hessian against central
  finite differences of the same analytic gradient, with the build block
  (excgrid tag and the driver's source and binary SHA-256), the per-system
  charges and pass counts, and the finite-difference noise at the two steps.
- `table-hessian-timing.tex` is the same table as a standalone LaTeX file
  (booktabs required).
- The driver (`measurement/hessian_timing.cpp`) and the runner
  (`tools/hessian_timing.py`) are in this deposit; the driver source's
  SHA-256 equals the record's `driver_source_sha256`.

## The benchmark-geometry deposit

The benchmark-geometry demonstration (the earlier S22-geometry calculation at
PBE/6-31G) is deposited in the public excgrid repository at
`docs/records/d4-frequency-demonstration-2026-12-13/`; the stationary-point
calculation above supersedes it for the frequency application.
