# Maintainer guide

## Layout

| Directory | Content |
| --- | --- |
| `include/excgrid` | Public headers. `vector/` has the functionals as templates; `internal/` is not part of the interface |
| `src` | Grids, dispersion, registry of functionals, guaranteed bounds |
| `cuda` | The CUDA library and its tests |
| `xc_defs`, `generated` | Formulas of the guaranteed bounds, and the headers that Yacas makes from them |
| `tests` | GoogleTest tests, reference data, and a program that uses the installed library |
| `measure` | Programs that measure accuracy and speed |
| `tools` | Generators of tables, comparisons with Libxc and SymPy, programs that ran dftd3 and dftd4 |

`src/evaluators_*.cpp` compile the same templates for each instruction set, and `src/instruction_set.cpp` chooses one at run time.
Only these files get the compiler options of an instruction set. CMake divides each into 16 files that compile in parallel.

The library compiles formulas and not functionals. `src/functional_parts.inc` lists the types; the parameters are data. The 494
functionals are weighted sums of 147 formulas, and another functional with a known formula costs no compile time.

## Add a functional

1. **Formula.** Take it from the publication, not from the source of another program. Write it in
   a header of `include/excgrid/vector` with the reference in the comment;
   [Functionals as templates](own-functionals.md#write-a-functional) describes the forms. Add its type to `src/functional_parts.inc`. A
   functional with other parameters or a new combination needs no code.
2. **Name.** Add one line to `include/excgrid/vector/catalogue_more.inc`. The registry, the vector code, the CUDA code and the measuring
   programs read this file. `catalogue.inc` has the common functionals; on a GPU each of them has a kernel of its own, while the
   others are evaluated term by term.
3. **Accuracy.** Run `excgrid-accuracy <name>`. Rewrite the formula if an error is much larger than those of similar functionals,
   then add the errors to `measure/published_errors.inc`, and to the table in [Accuracy](accuracy.md#rounding-errors).
4. **Comparison.** Run `tools/gen_libxc_values.py`, which writes `tests/data/libxc_values.inc`, if Libxc has the functional. Write
   in the pull request what confirms it if Libxc does not have it. The comparison programs print the Libxc and PySCF
   citations listed in [Accuracy](accuracy.md#citations-for-the-oracles), so every log carries them.
5. **Pages.** Add the functional with its publication or composition to the [list of functionals](functional-list.md).

A common functional needs more: a line in the lists of `tests/registry_test.cpp`, `tests/second_derivative_test.cpp`,
`tests/third_derivative_test.cpp`, `tools/verify_pyscf.py` and `tools/verify_third_derivatives.py`, and in the tables of the [README](../README.md) and
[Functionals](functionals.md).

## Guaranteed bounds

The bounds need the formulas as templates over intervals. Yacas writes them from `xc_defs`:

```sh
python tools/regenerate.py            # writes generated/*.hpp
python tools/regenerate.py --check    # compares; CI runs this
```

`tools/yacas` has Yacas 1.8.0 for Windows. On another system build Yacas 1.8.0 and name it with `--yacas`. Commit the formulas and
the headers together. Raise `XcIntervalTierVersion()` with every change that can move a bound.

## Regenerating the angular tables

`tools/gen_lebedev.py` re-derives the Lebedev-Laikov tables in
`include/excgrid/internal/lebedev_tables.hpp` from the moment conditions
(octahedral symmetry + polynomial exactness). The published orbit structure and
the values seeding the solve are carried in the script itself, so it needs no
input beyond a checkout. The solve runs in 80-digit arithmetic (mpmath) and
prints a per-size certificate — max |moment residual| at the published
positions — which is a statement about the *solve*, not about the shipped
table: the committed values are the double-precision rounding of a
high-precision result, so their own moment residuals sit at double precision.
Regenerate and re-certify only when a new size is added.

## Regenerating the D3 tables

`tools/gen_d3_tables.py` transcribes the committed DFT-D3 parameter data
(`tools/data/`, provenance in `D3_DATA_PROVENANCE.md`) into
`src/d3_tables.inc` — a one-time transcription step per data change, never per
build.

## Regenerating the D4 tables

`tools/gen_d4_reference.py` rebuilds `src/d4_reference.inc` from the reference
program's 4.3.1 tag (its `reference.inc`): the weighting and binning
coordination numbers, the charge, the secondary-system index used as an
atomic number and the zero secondary reference charge, with the CN and charge
values at full precision. It also writes `src/d4_reference_variants.inc`, the
per-row values of the four reverted conventions that the internal
`EXCGRID_D4_CONVENTIONS` measurement option selects; a normal build reads none
of them. `tools/gen_d4_reference_counts.py` rebuilds
`src/d4_reference_counts.inc` from that table with the program's own
`set_refgw_num` rule (`nint` of the binning CN, a bin of n states giving each
member n(n+1)/2 functions); it writes the alternative weighting-CN counts as
the second array beside it. Both generators have `--check` modes and fetch their
source; they are run per data change, never per build.

`tools/gen_d4_element_probe.py` rebuilds the all-element oracle,
`tests/data/d4_element_probe.json` and the generated header
`tests/data/generated/d4_element_probe_oracle.hpp`: every element Z = 1..85 in
five environments, PBE-D4 with the three-body term, the energies from the
dftd4 4.3.1 Python interface and the geometries from the mctc-lib v0.7.0
`covalent_rad_2009` table. Run it where dftd4 4.3.1 is installed;
`tests/d4_element_probe_test.cpp` holds the implementation to 1e-6 relative on
all 425 rows.

## Reference results of dftd3 and dftd4

`tests/data/oracles` has results of dftd3 1.7.0 and dftd4 4.3.1. The programs in `tools/oracle` made them, and `build_*_header.py` turned
them into the headers in `tests/data/generated`. They need both packages from PyPI and run only when a molecule is added or
the reference version changes.

## Release

1. Raise the version in `CMakeLists.txt`, `Doxyfile` and `CITATION.cff`.
2. Run the CUDA tests on a computer with a GPU, see [CUDA](gpu.md#tests).
3. Measure the speed and renew the tables in [Accuracy and speed](accuracy.md) if the functionals changed.
4. Tag `vX.Y.Z` on `main` after CI has passed. The tag publishes the API reference.

## Continuous integration

In a pull request, one Linux job compiles all functionals and the others only the common ones (`EXCGRID_ALL_FUNCTIONALS`). On `main`
the test jobs compile all of them.

| Job | Checks |
| --- | --- |
| `linux`, `windows`, `macos` | Build and all tests, among them the published rounding errors. On Linux also the comparisons with Libxc and SymPy |
| `linux-sanitizers` | All tests with the address and undefined-behaviour sanitizers |
| `generated-files` | `generated` and the D4 tables match their sources |
| `d4-variants` | The variants of D4 that `EXCGRID_D4_CONVENTIONS` selects can be built |
| `cuda` | The CUDA code compiles and links |
| `docs` | The API reference has no warning |
| `package-*` | Programs that use the installed library, static and shared |
