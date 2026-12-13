# D4 Hessian and water-dimer frequency demonstration: a public deposit

This deposit records two measurements: the agreement of the excgrid analytic D4 Hessian with a
finite-difference Hessian of the dftd4 reference gradient, and the D4 contribution to the harmonic
frequencies of the S22 water dimer. It is a deposit, not a library
release; the scripts regenerate the records at the revision named below.

## Provenance

- Measured 2026-12-13 against excgrid 0.24.0, commit `39322cb` (the dispersion library is built
  from that revision with CMake and a C++23 compiler).
- Reference program: dftd4 4.3.1, through its public Python interface; the finite-difference Hessian
  uses central differences of the analytic gradient at 1e-3 and 5e-4 Bohr with Richardson
  extrapolation (the ladder of the public dispersion oracle record).
- DFT Hessians: PySCF (2.14.0 used for the frequency record; 2.15.1 reproduces it), PBE/6-31G.
- Geometries: the S22 water and methane dimers of excgrid's public fixture set
  (`tests/data/dispersion_fixtures.json`), in Bohr at their published geometries.

## Method

`scripts/d4_probe.cpp` evaluates the excgrid D4 energy, gradient and Hessian at one geometry and
prints JSON. Build it against the excgrid dispersion library:

```
g++ -std=c++23 -O2 -I <excgrid>/include -I <excgrid>/build/generated/include \
    d4_probe.cpp <excgrid>/build/libexcgrid-dispersion.a -fopenmp -o d4_probe
```

`scripts/reference_hessians.py` reads the fixtures, runs the probe, and computes the dftd4
finite-difference Hessian; `scripts/frequencies.py` adds a PySCF PBE/6-31G Hessian, projects out the
six rigid modes, and reports the D4 contribution to each vibrational mode from both D4 Hessians.
The contribution of a mass-weighted Hessian shift `dlambda` to a frequency `nu` is
`dnu = dlambda * F^2 / (2 nu)` with `F = 5140.51 cm^-1` per `sqrt(Eh/(bohr^2 amu))`.

Both scripts read and write the sibling `records/` directory:

```
python3 scripts/reference_hessians.py <excgrid>/tests/data/dispersion_fixtures.json
python3 scripts/frequencies.py
```

For this deposit the two Python scripts take the fixture path as an argument and use the sibling
`records/` directory; the measurements and the JSON records are unchanged.

## Measurements

D4 Hessian, excgrid analytic against dftd4 4.3.1 finite differences (Hartree/bohr^2):

| dimer | atoms | max entry difference | reference step disagreement |
| --- | --- | --- | --- |
| water | 6 | 2.1e-10 | 4.0e-10 |
| methane | 10 | 1.2e-9 | 4.3e-10 |

The differences are at the reference's own finite-difference floor.

Water dimer, PBE/6-31G plus D4, S22 published geometry, rigid modes projected; the positive modes
and the D4 shifts (cm^-1):

| nu | D4 shift, analytic | D4 shift, reference | difference |
| --- | --- | --- | --- |
| 279 | -0.879 | -0.879 | 1.1e-8 |
| 1559 | -0.119 | -0.119 | 1.3e-8 |
| 1585 | -0.248 | -0.248 | 2.4e-8 |
| 3789 | -0.113 | -0.113 | -3.2e-9 |
| 3876 | -0.198 | -0.198 | 5.7e-7 |
| 3983 | -0.043 | -0.043 | 1.5e-8 |
| 4008 | -0.074 | -0.074 | -6.0e-7 |

The largest difference over all modes is 6.0e-7 cm^-1.

## What this deposit does not establish

- The frequencies are computed at the published S22 geometry, not at a PBE stationary point; the
  geometry's lowest modes are imaginary and only the positive modes are reported. The quantity
  compared is the D4 contribution, which does not depend on the DFT part of the Hessian.
- The basis is 6-31G and the functional PBE; another basis or functional would move the absolute
  frequencies, while the D4 contribution's agreement is a property of the D4 Hessian.
- The methane dimer's frequency table is not reported (the PySCF analytic Hessian exceeded the
  measurement machine's allocation); its Hessian comparison is.
- One functional's D4 parameters (PBE) and one reference-program version.

## Files and digests (SHA-256)

```
9450bd377b4b3f536cf87a0e0c4161286026db604e600892e66c002ccfb2d2cf  scripts/d4_probe.cpp
04b4d59f541b84524944a2ab351d0b9bbafcf3477d0dd00dc034423db32bd9f6  scripts/reference_hessians.py
6b4d6b47152e80d607fe9da7b606ea7557de413b000a7d825c28ad593b8b2cf4  scripts/frequencies.py
27a9f49d6c4a96c20a71b538dfd161deb5b40e83758e4570d95eb311a0d6e9ef  records/reference_hessians.json
473177e436620072c1a91dd32d2d1b4b5748456a9085cfbce3b5fdf3aacb47de  records/frequency_record.json
```
