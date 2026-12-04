# The dispersion oracle records

Independent reference data from the pinned reference programs, consumed
offline by the tests through the generated headers in `tests/data/generated/`.
Each JSON carries its provenance (program version, interface, host, Python,
fixture-file hash, units); the reference programs are oracles only, and no
source of them is read into this tree.

## The records

- `dftd3_1.7.0_zero.json`, `dftd3_1.7.0_bj.json`, `dftd3_1.7.0_derivatives.json`:
  the 13 shipped D3 families on water, benzene, CsF and the equilateral argon
  trimer, both damping forms; energies, gradients and analytic Hessians.
- `dftd4_4.3.1_properties.json`: per-atom coordination numbers, partial
  charges, C6 coefficients and polarizabilities for all 54 fixtures, charged
  ones with their total charge.
- `dftd4_4.3.1_derivatives.json`: energies and gradients with the three-body
  term off and on for all 54 fixtures; converged numerical Hessians (finite
  difference of the oracle's analytic gradient at 1e-3 and 5e-4 Bohr,
  Richardson-extrapolated, both steps' disagreement recorded) for water,
  benzene, CsF, H3O+ and acetate.

## Regeneration

The records are regenerated only in a controlled environment with the pinned
programs installed (dftd3 1.7.0 and dftd4 4.3.1), never in CI:

    python tools/oracle/run_dftd3_oracles.py --fixtures tests/data/dispersion_fixtures.json \
        --out-dir tests/data/oracles
    python tools/oracle/run_dftd4_properties.py --fixtures tests/data/dispersion_fixtures.json \
        --out tests/data/oracles/dftd4_4.3.1_properties.json
    python tools/oracle/run_dftd4_derivatives.py --fixtures tests/data/dispersion_fixtures.json \
        --out tests/data/oracles/dftd4_4.3.1_derivatives.json

The headers are rebuilt from the records with the matching
`tools/oracle/build_*_header.py` scripts:

    python tools/oracle/build_dftd3_oracle_header.py --records tests/data/oracles \
        --output tests/data/generated/dftd3_oracle.hpp
    python tools/oracle/build_dftd4_properties_header.py \
        --record tests/data/oracles/dftd4_4.3.1_properties.json \
        --output tests/data/generated/dftd4_properties_oracle.hpp
    python tools/oracle/build_dftd4_derivatives_header.py \
        --record tests/data/oracles/dftd4_4.3.1_derivatives.json \
        --output tests/data/generated/dftd4_derivatives_oracle.hpp

Regenerating a record changes committed data: do it in a PR that states which
values moved and why.
