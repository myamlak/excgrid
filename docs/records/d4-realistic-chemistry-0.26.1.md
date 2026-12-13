# D4 realistic-chemistry conventions record (v0.26.1)

This record separates the D4 reference conventions corrected in v0.26.0 on a
chemistry set: eight molecular collections of mstore v0.4.0, evaluated at each
record's own total charge, with every convention reverted alone and all six
reverted together (the paper's stated model), against the reference program
(dftd4 4.3.1).  The switches that make this possible are internal to the
dispersion build and add nothing to the consumer surface.

## The variants

The release model is the reference program's 4.3.1 behaviour ("fixed").  A
measurement build selects one of eight other values with the cache option
`EXCGRID_D4_CONVENTIONS`, which reaches only the dispersion sources:

- `papers` — all six reverts at once: the charge model's coordination-number
  cap replaced by the identity (slope one, curvature zero), reference counts
  binned by the weighting CN, no zero clip of the reduced reference
  polarizability, the chemical element as the secondary `xElement`, the
  secondary molecule's own reference charge, and the reference CN and charge
  at the pre-0.26.0 emission's precision.
- `ablate-cap`, `ablate-counts`, `ablate-clip`, `ablate-xelement`,
  `ablate-charge`, `ablate-precision` — each reverts exactly one of those six.

The reverted per-row values live in `src/d4_reference_variants.inc` (written by
`tools/gen_d4_reference.py`) and `kLegacyReferenceGaussianCount` in
`src/d4_reference_counts.inc` (written by `tools/gen_d4_reference_counts.py`).
Both generators reproduce the v0.25.0 values byte for byte; the fixed tables
are unchanged by this release.  A normal build defines nothing and reads none
of the variant arrays.

## The record set

All records of heavy28, il16, but14diol, upu23, amino20x4, mb16_43, f_block
and rc21: 425 records, of which 400 are evaluated.  The 25 excluded records
are the f_block entries containing an element beyond the transcribed reference
data, which stops at Z = 85; the geometry-only check `D4Evaluate` refuses such
an atom.  dftd4 itself evaluates 24 of the 25 (it refuses only `Fr_to_Lr`,
Z = 104), so the restriction is the transcribed data's coverage, not a
limitation of the reference program.  The evaluated counts are heavy28 38,
il16 48, but14diol 65, upu23 24, amino20x4 100, mb16_43 60, f_block 24, rc21
41.  Every record runs at its own total charge from mstore (il16 carries
neutral pairs with +1/-1 ion records, upu23 is -1 throughout); the charge
model is the only charge-dependent ingredient.

## The anchor

The fixed build against dftd4 4.3.1 over the 400 records: worst relative
difference 5.5e-8 (f_block/La2), largest absolute 5.4e-10 Eh, median relative
2.8e-9.  That is the accuracy the oracle comparisons already established,
reproduced on molecules up to 59 atoms.

## What each convention moves

Against the fixed energies over the 400 records, largest absolute change and
number of records moved by more than a bit:

- `papers`: 1.31e-4 Eh, 393 records.
- `ablate-cap`: 3.28e-5 Eh, 383 records.
- `ablate-counts`: 1.31e-4 Eh, 2 records (f_block/La2 and f_block/LaCl3 —
  the ten count rows the binning change touches belong to V, Ni, Y, Ba and La,
  and only La occurs in the set).
- `ablate-clip`: 1.33e-4 Eh, 14 records (the clip binds rarely; the affected
  rows are the light-metal and fluoride reference states).
- `ablate-precision`: 9.25e-10 Eh, 393 records (low-order bits only).

Two switches are data-null on this chemistry:

- `ablate-xelement`: no record moves.  The chemical-versus-index difference is
  live only in reference rows that carry neighbour counts at nonzero scale:
  the oxide states of Be, Mg, Ca, Sr and Ba and the fluoride states of Sc, Ti,
  V, Zr, Nb, Hf and Ta.  Only Be and Mg occur in the set, and their oxide rows
  sit at CN 8.5 and 14.0 and are never weighted.  A constructed TiF4 does move
  (1.3e-13 Eh), so the switch itself is live; the chemistry does not reach it.
- `ablate-charge`: no record moves.  The pre-0.26.0 secondary reference charge
  is nonzero in only two rows: the OC row of carbon, whose neighbour scale is
  zero and which the evaluation guard skips, and the CrO6C6 row of chromium,
  an element absent from the set.

Per-set errors against dftd4 are the paper's to report; this record fixes the
variant definitions and the numbers above.

## Reproducing

The energies come from `tools/d4_variant_energies.cpp`, built in a top-level
build.  For each variant, configure and build:

    cmake -S . -B build -DEXCGRID_D4_CONVENTIONS=<variant>
    cmake --build build --target excgrid-d4-variant-energies

The driver reads blocks of `record <collection>/<name> <charge> <uhf> <nat>`
followed by `nat` lines of `Z x y z` in Bohr on standard input, evaluates
PBE-D4 with the ATM three-body term on at that charge, and prints one JSON
object per line.  The record's two evidence files are committed beside it, in
`docs/records/d4-realistic-chemistry-0.26.1/records/`:

- `d4_variant_energies.json`, sha256
  `02b4b1d8f39bb8740686bb2a221dc4f3b87ee075427510d7c59fab4f921e6fd9`;
  the drivers' output for the nine variants, the charges block from mstore,
  and the excluded block.
- `dftd4_reference_energies.json`, sha256
  `bfd5cd3ea571e5732e9f42ec06a73f617a218fd064e3de40114c9975e4211eff`,
  from dftd4 4.3.1's Python interface (`DampingParam(method="pbe")`,
  `DispersionModel(numbers, positions, charge=...)`, energies at
  `get_dispersion(..., grad=False)["energy"]`).

The driver outputs are bit-identical whether it is built by the project's
CMake flags or by hand with the same compiler; the JSON above was regenerated
with the in-tree target and the measured effects are unchanged.  The release
also builds every variant in CI (`d4-variants`), so the option space cannot
silently rot.

## What remains open

The set exercises the conventions on molecules up to 59 atoms from these eight
collections.  It does not reach the Be/Mg oxide or transition-metal fluoride
reference states that would make `ablate-xelement` and `ablate-charge` move;
those switches are verified live by probe geometries only.
