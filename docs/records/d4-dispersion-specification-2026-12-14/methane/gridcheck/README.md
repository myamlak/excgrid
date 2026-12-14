# Methane-dimer grid and pairing check

Repeats the PBE/def2-TZVP Hessians at the PBE-D4 and PBE minima (at the grid-3 geometries) on grid
level 5 (the paper uses 3), checks the pairing of the intermolecular modes by normal-mode overlaps,
and computes the counterpoise-corrected PBE binding at the PBE minimum.

    python methane_grid_check.py ../frequency_methane_dimer_def2tzvp.json ../frequency_methane_pbe_only_def2tzvp.json <excgrid d4_probe> grid_check.json
    python methane_direct_grid5.py ../frequency_methane_dimer_def2tzvp.json ../frequency_methane_pbe_only_def2tzvp.json <excgrid d4_probe> direct_grid.json
    python methane_cp.py ../frequency_methane_pbe_only_def2tzvp.json > cp.json

Results: absolute intermolecular frequencies move by up to 7 cm-1; total D4 effect 10-31 cm-1 at
grid 5 (12-32 at grid 3, pairing by overlap); exact direct D4 shifts change by at most 0.18 cm-1;
CP-corrected PBE binding 0.16 kcal/mol (0.19 without). `<excgrid d4_probe>` is the
`measurement/d4_probe.cpp` driver built against excgrid v0.26 (v0.26.1 and v0.26.2 give identical D4 numbers).

Pairing note: the `total` arrays in `grid_check.json` are differences of the frequency-ordered
mode lists. The paper's grid-5 range (10 to 31 cm-1) uses the overlap pairing: each PBE-D4 mode is
paired with the plain-PBE mode of largest overlap, which at grid 5 matches the three lowest PBE-D4
modes with columns 3, 1 and 2 of the overlap matrix (shifts 9.70, 24.16 and 24.04 cm-1). At grid 3
both pairings agree to 0.06 cm-1, because the two modes at 17.14 and 17.20 cm-1 are nearly
degenerate and mix within the pair, so either gives 12 to 32 cm-1.
