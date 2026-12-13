# D4: the reference-data conventions and the three-body Hessian term (0.26.0)

This record carries the corrections an element-wise comparison with the
reference program (dftd4 4.3.1) exposed after 0.24.0: four data conventions
the library had not reproduced, and a missing term in the analytic Hessian.
The reference data now come from the reference program's 4.3.1 tag, not its
main branch, and the two generated tables are rebuilt from the generators.

## The element-wise probe

For every element the reference data supports (Z = 1..85), five geometries:
XH at the covalent distance and at 1.5 times it, X2, tetrahedral XF4 and
octahedral XF6.  PBE-D4 with the three-body term, neutral geometries: 425
reference energies, measured with the dftd4 4.3.1 Python interface, on
geometries built from the mctc-lib v0.7.0 `covalent_rad_2009` table.
`tools/gen_d4_element_probe.py` regenerates the record and the generated
header; `tests/d4_element_probe_test.cpp` evaluates every row through
`D4Evaluate` and holds the energies to 1e-6 relative.

Before these corrections the probe measured twelve elements above the bar —
Li 5.8e-2, Na 3.0e-3, Sc 2.0e-2, Ti 3.0e-2, V 5.3e-2, Cr 2.4 (octahedral
CrF6), Y 3.3e-3, Nb 6.6e-2, Ba 1.6e-1, La 3.6e-3, Hf 3.2e-3, Ta 5.3e-2 — and
the 54-fixture suite saw none of them, because its fixtures cover fourteen
elements.  After the corrections the worst over the 425 rows is 5.7e-8
(Z = 37, X2), and the fixture residuals do not get worse: the oracle energy
residual is 3.04e-8 relative, the gradient 7.1e-11, the charges 6.4e-13 e and
the coordination numbers 1.9e-11.

## The four reference-data conventions

1. **Count column.** The Gaussian counts are binned by the reference
   program's `refcn` column, not by the weighting `refcovcn` that the table
   had carried alone.  `gen_d4_reference.py` now emits that column as
   `binningCoordinationNumber`, and `gen_d4_reference_counts.py` bins on it.
   The counts become 169 states at one Gaussian and 92 at three (84 in the
   CN-0 bin and eight in four shared bins), against the previous 159/102.
2. **Zero clip.** The reduced reference polarizability is clipped at zero per
   frequency after the subtraction.  Every derivative of the polarizability is
   proportional to the clipped value, so the clip is also the reference
   derivative.
3. **Secondary index as atomic number.** The charge scaling of a secondary
   reference system uses the effective charge and hardness of the element
   whose index the reference system carries (11 for the fluoride references,
   9 for the oxides, 8 for Cr(CO)6), not the chemical partner the formula
   names.  The emitted `xElement` is that index.
4. **Secondary reference charge zero.** The reference charge of the secondary
   system in the scaling is zero, not the published `secq`; only the
   chromium hexacarbonyl reference carries a nonzero one, and the emitted
   `xReferenceCharge` is zero for every state.

The coordination numbers and reference charges are also carried at full
double precision now rather than at seven decimals; that alone moves the
oracle energy residual from 4.55e-8 to 3.04e-8.  The regenerated tables equal
the independently prepared proof values over every field that enters the
model, and the Gaussian counts equal the proof's exactly; one inert entry
differs — the OC state's secondary reference charge is zero here and one in
the proof artifacts, unused there because its scale is zero.

## The three-body Hessian term

Since 0.23.0 the three-body coefficients are the zero-charge C6, but the
Hessian's coefficient-curvature block still carried only the two-body
coefficient's C6 curvature.  The missing term is
`threeBodyCoefficient[a,b] * d2C6(0)/dCN dCN` over the CN-CN entries (no
charge columns, because the three-body term takes no charge response).

At 0.24.0 the gradient-versus-Hessian finite-difference ladder shows a
step-independent error of 2.60e-9 (benzene, PBE) and 3.52e-9 (benzene, B3LYP)
at every step, hidden by the 1e-8 bar then in force.  With the term the ladder
stays below 5e-14 at every step over the eight fixtures and two functionals:
3.9e-14 in the worst entry on MSVC and 4.7e-14 on GCC, the last digit being
platform-dependent (the 8e-4 column's own worst is 9.6e-15).  The bar is now
1e-11, and the old code fails it by more than two orders of magnitude, so the
bar catches the missing term.

Against the converged dftd4 4.3.1 finite-difference Hessians, benzene's worst
entry falls from 2.59e-9 to 3.9e-11, inside the reference's own step
disagreement of 2.9e-10.  An independent analytic Hessian (dftd4 pull request
#410) agrees with this implementation to 3.95e-11 over seven molecules at the
released full-precision reference data; the pre-release proof-tree cross-check
that produced these corrections measured 2.7e-11 on the same seven.

## What this record does not claim

- The conventions are what the reference program does, not what the papers
  print; the element probe holds the implementation to the program.  A reader
  reimplementing from the papers alone would not necessarily reproduce the
  twelve elements, which is the point of the probe.
- The probe's geometries are the five environments above, not a chemistry
  set; the element coverage is the statement, not molecular accuracy.
- The full-precision data close part of the former residual, not all of it:
  3.0e-8 relative remains against the reference program's energies, and it is
  recorded, not absorbed.
