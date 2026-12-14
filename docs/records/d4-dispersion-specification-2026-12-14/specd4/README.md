# specd4: the specification test (Table III of the paper)

`specd4.py` is a second implementation of the default D4 model (PBE parameters, three-body
term on) written only from Sec. II and Appendix A of the paper. It reads the numerical tables
from the files distributed with dftd4 4.3.1 and multicharge, and calls no routine of either.

    sh fetch_data.sh            # downloads the tables into data/ (needs curl)
    python3 -I check_spec.py --data data --probe d4_element_probe.json \
        --fixtures dispersion_fixtures.json --oracle dftd4_4.3.1_derivatives.json --out spec_test.json

Needs Python 3.9+ and numpy only; runs in a few seconds. Expected first lines:

    as specified   54 molecules (108 energies)  worst 8.60e-13
    as specified   85 elements (425 energies)   worst 5.04e-12

followed by one line per reverted convention. `spec_test.json` is the recorded output.

The three JSON inputs come from the excgrid repository (tests/data/), tag v0.26.3:
the 54 molecules with their dftd4 4.3.1 energies, and the 425 element-wise probe energies.

## Gradient test

    python3 -I grad_spec.py --specd4 . --fixtures dispersion_fixtures.json \
        --oracle dftd4_4.3.1_derivatives.json --out grad_test.json

Richardson-extrapolated central differences (steps 1e-3 and 5e-4 bohr) of the specd4 energy
against the dftd4 4.3.1 analytic gradients, 54 molecules, three-body term off and on (108 rows).
Recorded worst difference 2.9e-13 Eh/bohr (adenine-thymine, two-body). Takes about 2 minutes.
