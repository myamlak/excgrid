# Accuracy

excgrid is compared with independent sources whenever it changes, and its rounding errors are measured against 32 digits.

| Quantity | Compared with | Largest difference |
| --- | --- | --- |
| Energy and first derivatives of the functionals | Libxc 7.1.2, through pyscf 2.15.1 | 2·10⁻¹³ relative; `pw92` 2·10⁻⁹ (Libxc has 7 digits of one constant) |
| `scan` and `r2scan` | Libxc 7.1.2 | 2·10⁻¹¹ |
| Range-separated functionals | Libxc 7.1.2 | 2·10⁻¹⁶ |
| The [other functionals](functional-list.md), energy and first derivatives | Libxc 7.1.2 | 10⁻¹⁰ for exchange, 10⁻⁸ for correlation, 2·10⁻⁴ for the six that contain `pw91_c` |
| Second derivatives | The same formulas derived by SymPy and evaluated with mpmath | see `tools/verify_second_derivatives_sympy.py` |
| Third derivatives | Libxc 7.1.2, where it has them | see `tools/verify_third_derivatives.py` |
| Guaranteed bounds | mpmath at random points | none; the exact value must lie inside |
| D3 energies | dftd3 1.7.0 | 10⁻¹⁰ hartree, for benzene 2·10⁻⁹ |
| D3 gradients and Hessians | dftd3 1.7.0 | 10⁻⁸ in each component |
| D4 energies | dftd4 4.3.1, 54 molecules | 10⁻⁶ relative |
| D4 gradients and Hessians | dftd4 4.3.1 | 10⁻⁸ in each component; Hessians at the accuracy of its numerical derivatives |
| Grids and derivatives of their weights | Known integrals, and numerical derivatives | in the tests |

`pw91_c` differs from Libxc on purpose, because Libxc uses another published variant.
[Functionals](functionals.md#composition) explains this. Where a result differs from Libxc, the
formula is checked against the publication or a higher-precision evaluation; the comparison
reports the difference and does not follow Libxc when Libxc uses another definition or rounds
differently.

## Citations for the oracles

Libxc and PySCF are independent comparison oracles, never linked into excgrid. When using these results, cite both projects as their pages request:

- S. Lehtola, C. Steigemann, M. J. T. Oliveira, and M. A. L. Marques, *Recent developments in Libxc — A comprehensive library of functionals for density functional theory*, SoftwareX 7, 1–5 (2018), <https://doi.org/10.1016/j.softx.2017.11.002>. For the reporting of functionals and benchmarks: L. Lehtola and M. A. L. Marques, *Reproducibility of density functional approximations: how new functionals should be reported*, J. Chem. Phys. 159, 114116 (2023), <https://doi.org/10.1063/5.0167763>. Software release: S. Lehtola, M. A. L. Marques, M. J. T. Oliveira, X. Andrade, D. Strubbe, et al., *Libxc: a library of exchange, correlation, and kinetic-energy functionals for density-functional theory*, version 7.1.2 (2026), <https://gitlab.com/libxc/libxc>.
- Q. Sun et al., *The Python simulations of chemistry framework: 10 years of an open-source quantum chemistry project*, J. Chem. Phys. 165, 102502 (2026), <https://doi.org/10.1063/5.0337441>; Q. Sun et al., *Recent developments in the PySCF program package*, J. Chem. Phys. 153, 024109 (2020), <https://doi.org/10.1063/5.0006074>; Q. Sun et al., *PySCF: the Python-based simulations of chemistry framework*, WIREs Comput. Mol. Sci. 8, e1340 (2018), <https://doi.org/10.1002/wcms.1340>. The projects' citation pages are <https://libxc.gitlab.io/> and <https://pyscf.org/about.html#how-to-cite>.

The verification programs print the same citations into their logs.

## Citations for the oracles

Libxc and PySCF are independent comparison oracles, never linked into excgrid. When using these results, cite both projects as their pages request:

- S. Lehtola, C. Steigemann, M. J. T. Oliveira, and M. A. L. Marques, *Recent developments in Libxc — A comprehensive library of functionals for density functional theory*, SoftwareX 7, 1–5 (2018), <https://doi.org/10.1016/j.softx.2017.11.002>. For the reporting of functionals and benchmarks: L. Lehtola and M. A. L. Marques, *Reproducibility of density functional approximations: how new functionals should be reported*, J. Chem. Phys. 159, 114116 (2023), <https://doi.org/10.1063/5.0167763>. Software release: S. Lehtola, M. A. L. Marques, M. J. T. Oliveira, X. Andrade, D. Strubbe, et al., *Libxc: a library of exchange, correlation, and kinetic-energy functionals for density-functional theory*, version 7.0.0 (2024), <https://gitlab.com/libxc/libxc>.
- Q. Sun et al., *The Python simulations of chemistry framework: 10 years of an open-source quantum chemistry project*, J. Chem. Phys. 165, 102502 (2026), <https://doi.org/10.1063/5.0337441>; Q. Sun et al., *Recent developments in the PySCF program package*, J. Chem. Phys. 153, 024109 (2020), <https://doi.org/10.1063/5.0006074>; Q. Sun et al., *PySCF: the Python-based simulations of chemistry framework*, WIREs Comput. Mol. Sci. 8, e1340 (2018), <https://doi.org/10.1002/wcms.1340>. PySCF 2.14.0 was used in the comparisons; the projects' citation pages are <https://libxc.gitlab.io/> and <https://pyscf.org/about.html#how-to-cite>.

The verification programs print the same citations into their logs.

## Rounding errors

The table has the largest rounding errors at 10,000 random points: densities between 10⁻¹⁰ and 10³ electrons per cubic bohr, reduced
gradients between 0 and 5, every polarisation. An error of a derivative is multiplied by the variables it is taken by and divided by
the energy, so all columns are relative errors of the energy.

| Functional | Closed: energy | first | second | third | Open: energy | first | second | third |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `slater` | 3·10⁻¹⁶ | 6·10⁻¹⁶ | 3·10⁻¹⁶ | 2·10⁻¹⁶ | 4·10⁻¹⁶ | 6·10⁻¹⁶ | 3·10⁻¹⁶ | 2·10⁻¹⁶ |
| `vwn5` | 3·10⁻¹⁴ | 4·10⁻¹⁴ | 3·10⁻¹⁴ | 6·10⁻¹⁴ | 3·10⁻¹⁴ | 2·10⁻¹⁴ | 2·10⁻¹⁴ | 4·10⁻¹⁴ |
| `vwn3` | 9·10⁻¹⁵ | 1·10⁻¹⁴ | 7·10⁻¹⁵ | 1·10⁻¹⁴ | 9·10⁻¹⁵ | 7·10⁻¹⁵ | 6·10⁻¹⁵ | 9·10⁻¹⁵ |
| `pw92` | 9·10⁻¹⁶ | 1·10⁻¹⁵ | 1·10⁻¹⁵ | 4·10⁻¹⁵ | 2·10⁻¹⁵ | 2·10⁻¹⁵ | 1·10⁻¹⁵ | 2·10⁻¹⁵ |
| `becke88` | 4·10⁻¹⁶ | 7·10⁻¹⁶ | 2·10⁻¹⁵ | 2·10⁻¹⁴ | 4·10⁻¹⁶ | 7·10⁻¹⁶ | 3·10⁻¹⁵ | 1·10⁻¹⁴ |
| `sr_becke88_w033` | 1·10⁻¹⁵ | 2·10⁻¹⁵ | 3·10⁻¹⁵ | 1·10⁻¹⁴ | 1·10⁻¹⁵ | 2·10⁻¹⁵ | 4·10⁻¹⁵ | 2·10⁻¹⁴ |
| `pw91_x` | 6·10⁻¹⁶ | 1·10⁻¹⁵ | 7·10⁻¹⁵ | 4·10⁻¹⁴ | 6·10⁻¹⁶ | 1·10⁻¹⁵ | 6·10⁻¹⁵ | 4·10⁻¹⁴ |
| `pbe_x` | 4·10⁻¹⁶ | 7·10⁻¹⁶ | 1·10⁻¹⁵ | 1·10⁻¹⁴ | 4·10⁻¹⁶ | 7·10⁻¹⁶ | 1·10⁻¹⁵ | 1·10⁻¹⁴ |
| `revpbe_x` | 4·10⁻¹⁶ | 8·10⁻¹⁶ | 2·10⁻¹⁵ | 1·10⁻¹⁴ | 4·10⁻¹⁶ | 7·10⁻¹⁶ | 2·10⁻¹⁵ | 1·10⁻¹⁴ |
| `rpbe_x` | 4·10⁻¹⁶ | 1·10⁻¹⁵ | 7·10⁻¹⁵ | 7·10⁻¹⁴ | 4·10⁻¹⁶ | 7·10⁻¹⁶ | 6·10⁻¹⁵ | 7·10⁻¹⁴ |
| `mpw91_x` | 4·10⁻¹⁶ | 1·10⁻¹⁵ | 3·10⁻¹⁵ | 2·10⁻¹⁴ | 4·10⁻¹⁶ | 9·10⁻¹⁶ | 3·10⁻¹⁵ | 2·10⁻¹⁴ |
| `pbesol_x` | 5·10⁻¹⁶ | 7·10⁻¹⁶ | 1·10⁻¹⁵ | 1·10⁻¹⁴ | 4·10⁻¹⁶ | 9·10⁻¹⁶ | 1·10⁻¹⁵ | 8·10⁻¹⁵ |
| `lyp` | 6·10⁻¹³ | 6·10⁻¹² | 7·10⁻¹² | 2·10⁻¹¹ | 4·10⁻¹³ | 6·10⁻¹³ | 1·10⁻¹² | 5·10⁻¹² |
| `pbe_c` | 2·10⁻¹³ | 4·10⁻¹³ | 3·10⁻¹² | 3·10⁻¹¹ | 5·10⁻¹³ | 2·10⁻¹² | 1·10⁻¹¹ | 9·10⁻¹¹ |
| `pw91_c` | 7·10⁻¹⁴ | 1·10⁻¹³ | 1·10⁻¹² | 1·10⁻¹¹ | 2·10⁻¹³ | 6·10⁻¹³ | 4·10⁻¹² | 4·10⁻¹¹ |
| `p86` | 2·10⁻¹² | 1·10⁻¹² | 2·10⁻¹² | 3·10⁻¹¹ | 1·10⁻¹¹ | 1·10⁻¹¹ | 2·10⁻¹¹ | 1·10⁻¹⁰ |
| `tau_x` | 9·10⁻¹⁶ | 2·10⁻¹⁵ | 1·10⁻¹⁴ | 6·10⁻¹⁴ | 7·10⁻¹⁶ | 2·10⁻¹⁵ | 7·10⁻¹⁵ | 5·10⁻¹⁴ |
| `tpss_x` | 4·10⁻¹⁶ | 1·10⁻¹⁵ | 9·10⁻¹⁵ | 1·10⁻¹³ | 5·10⁻¹⁶ | 1·10⁻¹⁵ | 8·10⁻¹⁵ | 1·10⁻¹³ |
| `tpss_c` | 2·10⁻¹³ | 4·10⁻¹³ | 4·10⁻¹² | 4·10⁻¹¹ | 1·10⁻¹² | 2·10⁻¹¹ | 8·10⁻¹¹ | 1·10⁻⁹ |
| `r2scan_x` | 2·10⁻¹⁵ | 8·10⁻¹⁴ | 5·10⁻¹² | 4·10⁻¹⁰ | 2·10⁻¹⁵ | 3·10⁻¹⁴ | 2·10⁻¹² | 3·10⁻¹⁰ |
| `r2scan_c` | 1·10⁻¹⁴ | 3·10⁻¹³ | 2·10⁻¹¹ | 2·10⁻⁹ | 1·10⁻¹³ | 2·10⁻¹² | 2·10⁻¹⁰ | 2·10⁻⁸ |
| `scan_x` | 7·10⁻¹⁶ | 6·10⁻¹⁴ | 5·10⁻¹¹ | 9·10⁻⁸ | 7·10⁻¹⁶ | 9·10⁻¹⁴ | 1·10⁻¹⁰ | 3·10⁻⁸ |
| `scan_c` | 3·10⁻¹⁵ | 2·10⁻¹³ | 2·10⁻¹⁰ | 2·10⁻⁷ | 1·10⁻¹³ | 2·10⁻¹² | 3·10⁻¹⁰ | 2·10⁻⁷ |

The largest errors occur where terms of a functional nearly cancel; at most points they are far smaller. For a sum such as `pbe` the
errors add up.

The [other functionals](functional-list.md), 228 of which consist of a single formula, at 60,000 points:

| Largest error of | half of them below | nine of ten below | all below |
| --- | --- | --- | --- |
| energy | 2·10⁻¹⁵ | 4·10⁻¹¹ | 2·10⁻⁸ |
| first derivatives | 1·10⁻¹⁴ | 9·10⁻¹¹ | 2·10⁻⁷ |
| second derivatives | 3·10⁻¹⁴ | 7·10⁻¹⁰ | 3·10⁻⁶ |
| third derivatives | 2·10⁻¹³ | 2·10⁻⁸ | 4·10⁻⁵ |

The largest errors are those of `tpssloc_c`, `tm_pbe_c` and `rscan_c`, and of the correlation of the Minnesota functionals, at points where the correlation
energy itself is almost zero.

The baseline, AVX2, AVX-512 and NEON code and the CUDA code contain the same operations in the same order, without fused
multiply-add. They return the same bits, and the table holds for all of them.

CI measures the errors on every system and fails when one is larger than its limit in
[`measure/published_errors.inc`](../measure/published_errors.inc). [Measuring](measuring.md#accuracy) shows how to run the program, also for your
own functional.

## Error of the grid

The error of an energy usually comes from the grid and not from the functional. Compare two sizes of grid for a molecule of the
kind that you study. The integral of the density is a cheap first test: it must be the number of electrons.

## Speed

Nanoseconds per point on one core of an Intel Xeon at 2.6 GHz, GCC 13, closed shell:

| Functional | SSE2: to 1st | to 2nd | to 3rd | AVX2: to 1st | to 2nd | to 3rd | AVX-512: to 1st | to 2nd | to 3rd |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `slater` | 10 | 11 | 12 | 5 | 6 | 7 | 3 | 4 | 5 |
| `svwn` | 53 | 61 | 75 | 28 | 31 | 39 | 19 | 25 | 31 |
| `pbe` | 94 | 125 | 161 | 48 | 63 | 88 | 32 | 44 | 64 |
| `b3lyp` | 144 | 183 | 229 | 72 | 95 | 131 | 48 | 66 | 90 |
| `cam_b3lyp` | 264 | 333 | 427 | 134 | 166 | 237 | 106 | 133 | 166 |
| `tpss` | 208 | 311 | 639 | 106 | 164 | 323 | 83 | 116 | 226 |
| `scan` | 181 | 274 | 505 | 89 | 153 | 268 | 69 | 110 | 195 |
| `r2scan` | 245 | 427 | 772 | 131 | 246 | 500 | 117 | 227 | 449 |

"To 2nd" means the energy with all first and second derivatives. An open shell takes between 1.5 and 6 times as long, because it has more
variables.

[Measuring](measuring.md#speed-on-the-processor) shows how to repeat this.

## Repeat the comparisons

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
ctest --test-dir build                                   # all tests; D3 and D4 compare with stored results

python3 -m pip install -r requirements-verif.txt         # Python 3.12 on Linux
python3 tools/verify_pyscf.py                            # against Libxc
python3 tools/verify_scan.py
python3 tools/verify_rsh_controls.py                     # range-separated functionals
python3 tools/verify_third_derivatives.py
python3 tools/verify_second_derivatives_sympy.py --group blocking
python3 tools/verify_xc_remainder_two_sided.py --probe build/excgrid-xc-remainder-probe --samples 10000 --jobs 4
python3 tools/verify_xc_spin_remainder.py --probe build/excgrid-xc-spin-remainder-probe --rows all --samples 256 --functional all
```

The stored results of dftd3 and dftd4 are in `tests/data/oracles`. The programs in `tools/oracle` made them.
[The maintainer guide](maintainer-guide.md) describes how to renew them.
