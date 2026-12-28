# List of functionals

[Functionals](functionals.md#composition) has the common functionals. This page has the others. A library that was configured
with `-DEXCGRID_ALL_FUNCTIONALS=OFF` does not contain them.

The formulas were written from the publications, and the results agree with Libxc 7.1.2. Two functionals can have the same name in
the literature and different numbers, so the second column names the functional of Libxc that was compared. Each row cites the
publication or the composition it implements; the Libxc and PySCF oracles and their citations are in
[accuracy.md](accuracy.md#citations-for-the-oracles).

The suffixes `_x` and `_c` mean exchange and correlation. A name without a suffix is complete, except for the part in the column
"Exact exchange": the fraction of exact exchange, that of the long range with the interaction erf(ωr)/r, and the parameters of the nonlocal
correlation VV10, which the calling program computes ([Hybrids](functionals.md#hybrids)). For a name with `_x` the column has the
fraction that the exchange was fitted with.

## Local density

| Name | Libxc | Publication or composition |
| --- | --- | --- |
| `bj89_c` | `lda_c_bj89` | [B. Barbiellini and T. Jarlborg, J. Phys.: Condens. Matter 1, 8865 (1989)](https://doi.org/10.1088/0953-8984/1/45/012) |
| `br78_c` | `lda_c_br78` | [G. Brual Jr. and S. M. Rothstein, J. Chem. Phys. 69, 1177-1183 (1978)](https://doi.org/10.1063/1.436705) |
| `chachiyo_c` | `lda_c_chachiyo` | [T. Chachiyo, J. Chem. Phys. 145, 021101 (2016)](https://doi.org/10.1063/1.4958669) |
| `chachiyo_mod_c` | `lda_c_chachiyo_mod` | [T. Chachiyo and H. Chachiyo, Comput. Theor. Chem. 1172, 112669 (2020)](https://doi.org/10.1016/j.comptc.2019.112669); [T. Chachiyo, J. Chem. Phys. 145, 021101 (2016)](https://doi.org/10.1063/1.4958669) |
| `gombas_c` | `lda_c_gombas` | [P. Gombás, Fortschr. Phys. 13, 137-156 (1965)](https://doi.org/10.1002/prop.19650130402) |
| `gunnarsson_lundqvist_c` | `lda_c_gl` | [O. Gunnarsson and B. I. Lundqvist, Phys. Rev. B 13, 4274 (1976)](https://doi.org/10.1103/PhysRevB.13.4274) |
| `hedin_lundqvist_c` | `lda_c_hl` | [L. Hedin and B. I. Lundqvist, J. Phys. C: Solid State Phys. 4, 2064 (1971)](https://doi.org/10.1088/0022-3719/4/14/022) |
| `karasiev_c` | `lda_c_karasiev` | [V. V. Karasiev, J. Chem. Phys. 145, 157101 (2016)](https://doi.org/10.1063/1.4964758) |
| `karasiev_mod_c` | `lda_c_karasiev_mod` | [T. Chachiyo and H. Chachiyo, Comput. Theor. Chem. 1172, 112669 (2020)](https://doi.org/10.1016/j.comptc.2019.112669); [V. V. Karasiev, J. Chem. Phys. 145, 157101 (2016)](https://doi.org/10.1063/1.4964758) |
| `lee_parr_a` | `lda_xc_lp_a` | [C. Lee and R. G. Parr, Phys. Rev. A 42, 193-200 (1990)](https://doi.org/10.1103/PhysRevA.42.193) |
| `lee_parr_b` | `lda_xc_lp_b` | [C. Lee and R. G. Parr, Phys. Rev. A 42, 193-200 (1990)](https://doi.org/10.1103/PhysRevA.42.193) |
| `lp96_c` | `lda_c_lp96` | [S. Liu and R. G. Parr, Phys. Rev. A 53, 2211-2219 (1996)](https://doi.org/10.1103/PhysRevA.53.2211); [S. Liu and R.G Parr, J. Mol. Struct.: THEOCHEM 501-502, 29-34 (2000)](https://doi.org/10.1016/S0166-1280(99)00410-8) |
| `mcweeny_c` | `lda_c_mcweeny` | [R. McWeeny. Present status of the correlation problem. In B. Pullman and R. Parr, editors, The New World of Quantum Chemistry, 3-31. Boston, 1976. Reidel. doi:10.1007/978-94-010-1523-3_1.](https://doi.org/10.1007/978-94-010-1523-3_1); [G. Brual Jr. and S. M. Rothstein, J. Chem. Phys. 69, 1177-1183 (1978)](https://doi.org/10.1063/1.436705) |
| `ob_pw_c` | `lda_c_ob_pw` | [G. Ortiz and P. Ballone, Phys. Rev. B 50, 1391 (1994)](https://doi.org/10.1103/PhysRevB.50.1391); [G. Ortiz and P. Ballone, Phys. Rev. B 56, 9970 (1997)](https://doi.org/10.1103/PhysRevB.56.9970); [J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)](https://doi.org/10.1103/PhysRevB.45.13244); Added extra digits to some constants as in the PBE routine (http://dft.rutgers.edu/pubs/PBE.asc). |
| `ob_pz_c` | `lda_c_ob_pz` | [G. Ortiz and P. Ballone, Phys. Rev. B 50, 1391 (1994)](https://doi.org/10.1103/PhysRevB.50.1391); [G. Ortiz and P. Ballone, Phys. Rev. B 56, 9970 (1997)](https://doi.org/10.1103/PhysRevB.56.9970) |
| `ow_c` | `lda_c_ow` | [P. A. Stewart and P. M. W. Gill, J. Chem. Soc, Faraday Trans. 91, 4337-4341 (1995)](https://doi.org/10.1039/FT9959104337) |
| `ow_lyp_c` | `lda_c_ow_lyp` | [P. A. Stewart and P. M. W. Gill, J. Chem. Soc, Faraday Trans. 91, 4337-4341 (1995)](https://doi.org/10.1039/FT9959104337) |
| `pw92_mod_c` | `lda_c_pw_mod` | [J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)](https://doi.org/10.1103/PhysRevB.45.13244); Added extra digits to some constants as in the PBE routine (http://dft.rutgers.edu/pubs/PBE.asc). |
| `pz_c` | `lda_c_pz` | [J. P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981)](https://doi.org/10.1103/PhysRevB.23.5048) |
| `pz_mod_c` | `lda_c_pz_mod` | [J. P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981)](https://doi.org/10.1103/PhysRevB.23.5048) |
| `rc04_c` | `lda_c_rc04` | [S. Ragot and P. Cortona, J. Chem. Phys. 121, 7671 (2004)](https://doi.org/10.1063/1.1792153) |
| `rel_x` | `lda_x_rel` | [A. K. Rajagopal, J. Phys. C: Solid State Phys. 11, L943 (1978)](https://doi.org/10.1088/0022-3719/11/24/002); [A. H. MacDonald and S. H. Vosko, J. Phys. C: Solid State Phys. 12, 2977 (1979)](https://doi.org/10.1088/0022-3719/12/15/007); [E. Engel, S. Keller, A. F. Bonetti, H. Müller, and R. M. Dreizler, Phys. Rev. A 52, 2750-2764 (1995)](https://doi.org/10.1103/PhysRevA.52.2750) |
| `rpa_c` | `lda_c_rpa` | [M. Gell-Mann and K. A. Brueckner, Phys. Rev. 106, 364 (1957)](https://doi.org/10.1103/PhysRev.106.364); [W. J. Carr and A. A. Maradudin, Phys. Rev. 133, A371-A374 (1964)](https://doi.org/10.1103/PhysRev.133.A371) |
| `rpw92_c` | `lda_c_rpw92` | [M. Ruggeri, P. L. Ríos, and A. Alavi, Phys. Rev. B 98, 161105 (2018)](https://doi.org/10.1103/PhysRevB.98.161105) |
| `sloc_x` | `lda_x_sloc` | [K. Finzel and A. I. Baranov, Int. J. Quantum Chem. 117, 40-47 (2017)](https://doi.org/10.1002/qua.25312) |
| `t_sloc_x` | `lda_x_t_sloc` | [P. Borlido, J. Schmidt, A. W. Huran, F. Tran, M. A. L. Marques, and S. Botti, npj Comput. Mater. 6, 96 (2020)](https://doi.org/10.1038/s41524-020-00360-0) |
| `teter93` | `lda_xc_teter93` | [S. Goedecker, M. Teter, and J. Hutter, Phys. Rev. B 54, 1703 (1996)](https://doi.org/10.1103/PhysRevB.54.1703) |
| `upw92_c` | `lda_c_upw92` | [M. Ruggeri, P. L. Ríos, and A. Alavi, Phys. Rev. B 98, 161105 (2018)](https://doi.org/10.1103/PhysRevB.98.161105) |
| `von_barth_hedin_c` | `lda_c_vbh` | [U. von Barth and L. Hedin, J. Phys. C: Solid State Phys. 5, 1629 (1972)](https://doi.org/10.1088/0022-3719/5/13/012) |
| `vwn_1_c` | `lda_c_vwn_1` | [S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)](https://doi.org/10.1139/p80-159) |
| `vwn_2_c` | `lda_c_vwn_2` | [S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)](https://doi.org/10.1139/p80-159) |
| `vwn_4_c` | `lda_c_vwn_4` | [S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)](https://doi.org/10.1139/p80-159) |
| `wigner_c` | `lda_c_wigner` | [E. Wigner, Trans. Faraday Soc. 34, 678 (1938)](https://doi.org/10.1039/TF9383400678); [P. A. Stewart and P. M. W. Gill, J. Chem. Soc, Faraday Trans. 91, 4337-4341 (1995)](https://doi.org/10.1039/FT9959104337) |
| `zlp` | `lda_xc_zlp` | [Q. Zhao, M. Levy, and R. G. Parr, Phys. Rev. A 47, 918-922 (1993)](https://doi.org/10.1103/PhysRevA.47.918) |

## Generalised gradient

| Name | Libxc | Exact exchange | Publication or composition |
| --- | --- | --- | --- |
| `airy_x` | `gga_x_airy` |  | [L. A. Constantin, A. Ruzsinszky, and J. P. Perdew, Phys. Rev. B 80, 035125 (2009)](https://doi.org/10.1103/PhysRevB.80.035125) |
| `ak13_x` | `gga_x_ak13` |  | [R. Armiento and S. Kümmel, Phys. Rev. Lett. 111, 036402 (2013)](https://doi.org/10.1103/PhysRevLett.111.036402) |
| `am05` | `gga_x_am05` + `gga_c_am05` |  | `am05_x` + `am05_c` |
| `am05_c` | `gga_c_am05` |  | [R. Armiento and A. E. Mattsson, Phys. Rev. B 72, 085108 (2005)](https://doi.org/10.1103/PhysRevB.72.085108); [A. E. Mattsson, R. Armiento, J. Paier, G. Kresse, J. M. Wills, and T. R. Mattsson, J. Chem. Phys. 128, 084714 (2008)](https://doi.org/10.1063/1.2835596) |
| `am05_x` | `gga_x_am05` |  | [R. Armiento and A. E. Mattsson, Phys. Rev. B 72, 085108 (2005)](https://doi.org/10.1103/PhysRevB.72.085108); [A. E. Mattsson, R. Armiento, J. Paier, G. Kresse, J. M. Wills, and T. R. Mattsson, J. Chem. Phys. 128, 084714 (2008)](https://doi.org/10.1063/1.2835596) |
| `apbe` | `gga_x_apbe` + `gga_c_apbe` |  | `apbe_x` + `apbe_c` |
| `apbe_c` | `gga_c_apbe` |  | [L. A. Constantin, E. Fabiano, S. Laricchia, and F. Della Sala, Phys. Rev. Lett. 106, 186406 (2011)](https://doi.org/10.1103/PhysRevLett.106.186406) |
| `apbe_x` | `gga_x_apbe` |  | [L. A. Constantin, E. Fabiano, S. Laricchia, and F. Della Sala, Phys. Rev. Lett. 106, 186406 (2011)](https://doi.org/10.1103/PhysRevLett.106.186406) |
| `b86_mgc_x` | `gga_x_b86_mgc` |  | [A. D. Becke, J. Chem. Phys. 84, 4524 (1986)](https://doi.org/10.1063/1.450025); [A. D. Becke, J. Chem. Phys. 85, 7184 (1986)](https://doi.org/10.1063/1.451353) |
| `b86_r_x` | `gga_x_b86_r` |  | [I. Hamada, Phys. Rev. B 89, 121103 (2014)](https://doi.org/10.1103/PhysRevB.89.121103); [A. D. Becke, J. Chem. Phys. 84, 4524 (1986)](https://doi.org/10.1063/1.450025); [A. D. Becke, J. Chem. Phys. 85, 7184 (1986)](https://doi.org/10.1063/1.451353) |
| `b86_x` | `gga_x_b86` |  | [A. D. Becke, J. Chem. Phys. 84, 4524 (1986)](https://doi.org/10.1063/1.450025) |
| `b86bpbe` | `gga_x_b86_r` + `gga_c_pbe` |  | `b86_r_x` + `pbe_c` |
| `b88_6311g_x` | `gga_x_b88_6311g` |  | [J. M. Ugalde, C. Sarasola, and M. Aguado, J. Phys. B: At, Mol. Opt. Phys. 27, 423-427 (1994)](https://doi.org/10.1088/0953-4075/27/3/009) |
| `b88m_x` | `gga_x_b88m` |  | [E. Proynov, H. Chermette, and D. R. Salahub, J. Chem. Phys. 113, 10013-10027 (2000)](https://doi.org/10.1063/1.1321309) |
| `b97_3c` | `gga_xc_b97_3c` |  | [J. G. Brandenburg, C. Bannwarth, A. Hansen, and S. Grimme, J. Chem. Phys. 148, 064104 (2018)](https://doi.org/10.1063/1.5012601) |
| `b97_d` | `gga_xc_b97_d` |  | [S. Grimme, J. Comput. Chem. 27, 1787 (2006)](https://doi.org/10.1002/jcc.20495) |
| `b97_gga1` | `gga_xc_b97_gga1` |  | [A. J. Cohen and N. C. Handy, Chem. Phys. Lett. 316, 160 (2000)](https://doi.org/10.1016/S0009-2614(99)01273-7) |
| `bayesian_x` | `gga_x_bayesian` |  | [J. J. Mortensen, K. Kaasbjerg, S. L. Frederiksen, J. K. Nørskov, J. P. Sethna, and K. W. Jacobsen, Phys. Rev. Lett. 95, 216401 (2005)](https://doi.org/10.1103/PhysRevLett.95.216401) |
| `bcgp_x` | `gga_x_bcgp` |  | [K. Burke, A. Cancio, T. Gould, and S. Pittalis, ArXiv e-prints (2014)](https://doi.org/10.48550/arXiv.1409.4834) |
| `beefvdw_x` | `gga_x_beefvdw` |  | [J. Wellendorff, K. T. Lundgaard, A. Møgelhøj, V. Petzold, D. D. Landis, J. K. Nørskov, T. Bligaard, and K. W. Jacobsen, Phys. Rev. B 85, 235149 (2012)](https://doi.org/10.1103/PhysRevB.85.235149) |
| `bkl1_c` | `gga_c_bkl1` |  | [S. Bhattacharjee, N. A. Koshi, and S.-C. Lee, Phys. Chem. Chem. Phys. 26, 26443-26452 (2024)](https://doi.org/10.1039/D4CP03260H) |
| `bkl2_c` | `gga_c_bkl2` |  | [S. Bhattacharjee, N. A. Koshi, and S.-C. Lee, Phys. Chem. Chem. Phys. 26, 26443-26452 (2024)](https://doi.org/10.1039/D4CP03260H) |
| `blyp` | `gga_x_b88` + `gga_c_lyp` |  | `becke88` + `lyp` |
| `bmk_c` | `gga_c_bmk` |  | [A. D. Boese and J. M. L. Martin, J. Chem. Phys. 121, 3405 (2004)](https://doi.org/10.1063/1.1774975) |
| `bp86` | `gga_x_b88` + `gga_c_p86` |  | `becke88` + `p86` |
| `bpw91` | `gga_x_b88` + `gga_c_pw91` |  | `becke88` + `pw91_c` |
| `c09x_x` | `gga_x_c09x` |  | [V. R. Cooper, Phys. Rev. B 81, 161104 (2010)](https://doi.org/10.1103/PhysRevB.81.161104) |
| `cam_s12g_x` | `hyb_gga_x_cam_s12g` |  | [M. Swart, Chem. Phys. Lett. 580, 166-171 (2013)](https://doi.org/10.1016/j.cplett.2013.06.045) |
| `cam_s12h_x` | `hyb_gga_x_cam_s12h` |  | [M. Swart, Chem. Phys. Lett. 580, 166-171 (2013)](https://doi.org/10.1016/j.cplett.2013.06.045) |
| `cap_x` | `gga_x_cap` |  | [J. Carmona-Espíndola, J. L. Gázquez, A. Vela, and S. B. Trickey, J. Chem. Phys. 142, 054105 (2015)](https://doi.org/10.1063/1.4906606) |
| `ccdf_c` | `gga_c_ccdf` |  | [J. T. Margraf, C. Kunkel, and K. Reuter, J. Chem. Phys. 150, 244116 (2019)](https://doi.org/10.1063/1.5094788) |
| `chachiyo` | `gga_x_chachiyo` + `gga_c_chachiyo` |  | `chachiyo_x` + `chachiyo_gga_c` |
| `chachiyo_gga_c` | `gga_c_chachiyo` |  | [T. Chachiyo and H. Chachiyo, Comput. Theor. Chem. 1172, 112669 (2020)](https://doi.org/10.1016/j.comptc.2019.112669) |
| `chachiyo_x` | `gga_x_chachiyo` |  | [T. Chachiyo and H. Chachiyo, Molecules 25, 3485 (2020)](https://doi.org/10.3390/molecules25153485) |
| `df3_opt1_x` | `gga_x_df3_opt1` |  | [D. Chakraborty, K. Berland, and T. Thonhauser, J. Chem. Theory Comput. 16, 5893-5911 (2020)](https://doi.org/10.1021/acs.jctc.0c00471) |
| `df3_opt2_x` | `gga_x_df3_opt2` |  | [D. Chakraborty, K. Berland, and T. Thonhauser, J. Chem. Theory Comput. 16, 5893-5911 (2020)](https://doi.org/10.1021/acs.jctc.0c00471) |
| `dk87_r1_x` | `gga_x_dk87_r1` |  | [A. E. DePristo and J. D. Kress, J. Chem. Phys. 86, 1425 (1987)](https://doi.org/10.1063/1.452230) |
| `dk87_r2_x` | `gga_x_dk87_r2` |  | [A. E. DePristo and J. D. Kress, J. Chem. Phys. 86, 1425 (1987)](https://doi.org/10.1063/1.452230) |
| `dlb97` | `gga_xc_dlb97` |  | [A. U. Rehman and K. Szalewicz, J. Chem. Theory Comput. 21, 1098-1118 (2025)](https://doi.org/10.1021/acs.jctc.4c00941) |
| `eb88_x` | `gga_x_eb88` |  | [P. Elliott and K. Burke, Can. J. Chem. 87, 1485-1491 (2009)](https://doi.org/10.1139/V09-095) |
| `ecmv92_x` | `gga_x_ecmv92` |  | [E. Engel, J. A. Chevary, L. D. Macdonald, and S. H. Vosko, Z. Phys. D: At, Mol. Clusters 23, 7-14 (1992)](https://doi.org/10.1007/BF01436696) |
| `edf1` | `gga_xc_edf1` |  | [R. D. Adamson, P. M. W. Gill, and J. A. Pople, Chem. Phys. Lett. 284, 6 (1998)](https://doi.org/10.1016/S0009-2614(97)01282-7) |
| `ev93_x` | `gga_x_ev93` |  | [E. Engel and S. H. Vosko, Phys. Rev. B 47, 13164-13174 (1993)](https://doi.org/10.1103/PhysRevB.47.13164) |
| `ft97_a_x` | `gga_x_ft97_a` |  | [M. Filatov and W. Thiel, Mol. Phys. 91, 847 (1997)](https://doi.org/10.1080/002689797170950) |
| `ft97_b_x` | `gga_x_ft97_b` |  | [M. Filatov and W. Thiel, Mol. Phys. 91, 847 (1997)](https://doi.org/10.1080/002689797170950) |
| `g96_x` | `gga_x_g96` |  | [P. M. W. Gill, Mol. Phys. 89, 433 (1996)](https://doi.org/10.1080/002689796173813) |
| `gam` | `gga_x_gam` + `gga_c_gam` |  | `gam_x` + `gam_c` |
| `gam_c` | `gga_c_gam` |  | [H. S. Yu, W. Zhang, P. Verma, X. He, and D. G. Truhlar, Phys. Chem. Chem. Phys. 17, 12146-12160 (2015)](https://doi.org/10.1039/C5CP01425E) |
| `gam_x` | `gga_x_gam` |  | [H. S. Yu, W. Zhang, P. Verma, X. He, and D. G. Truhlar, Phys. Chem. Chem. Phys. 17, 12146-12160 (2015)](https://doi.org/10.1039/C5CP01425E) |
| `hcth_120` | `gga_xc_hcth_120` |  | [A. D. Boese, N. L. Doltsinis, N. C. Handy, and M. Sprik, J. Chem. Phys. 112, 1670 (2000)](https://doi.org/10.1063/1.480732) |
| `hcth_147` | `gga_xc_hcth_147` |  | [A. D. Boese, N. L. Doltsinis, N. C. Handy, and M. Sprik, J. Chem. Phys. 112, 1670 (2000)](https://doi.org/10.1063/1.480732) |
| `hcth_407` | `gga_xc_hcth_407` |  | [A. D. Boese and N. C. Handy, J. Chem. Phys. 114, 5497 (2001)](https://doi.org/10.1063/1.1347371) |
| `hcth_407p` | `gga_xc_hcth_407p` |  | [A. D. Boese, A. Chandra, J. M. L. Martin, and D. Marx, J. Chem. Phys. 119, 5965 (2003)](https://doi.org/10.1063/1.1599338) |
| `hcth_93` | `gga_xc_hcth_93` |  | [F. A. Hamprecht, A. J. Cohen, D. J. Tozer, and N. C. Handy, J. Chem. Phys. 109, 6264 (1998)](https://doi.org/10.1063/1.477267) |
| `hcth_a_x` | `gga_x_hcth_a` |  | [F. A. Hamprecht, A. J. Cohen, D. J. Tozer, and N. C. Handy, J. Chem. Phys. 109, 6264 (1998)](https://doi.org/10.1063/1.477267) |
| `hcth_p14` | `gga_xc_hcth_p14` |  | [G. Menconi, P. J. Wilson, and D. J. Tozer, J. Chem. Phys. 114, 3958 (2001)](https://doi.org/10.1063/1.1342776) |
| `hcth_p76` | `gga_xc_hcth_p76` |  | [G. Menconi, P. J. Wilson, and D. J. Tozer, J. Chem. Phys. 114, 3958 (2001)](https://doi.org/10.1063/1.1342776) |
| `hle16` | `gga_xc_hle16` |  | [P. Verma and D. G. Truhlar, J. Phys. Chem. Lett. 8, 380-387 (2017)](https://doi.org/10.1021/acs.jpclett.6b02757) |
| `htbs_x` | `gga_x_htbs` |  | [P. Haas, F. Tran, P. Blaha, and K. Schwarz, Phys. Rev. B 83, 205117 (2011)](https://doi.org/10.1103/PhysRevB.83.205117) |
| `hyb_tau_hcth_c` | `gga_c_hyb_tau_hcth` |  | [A. D. Boese and N. C. Handy, J. Chem. Phys. 116, 9559 (2002)](https://doi.org/10.1063/1.1476309) |
| `kt1` | `gga_xc_kt1` |  | [T. W. Keal and D. J. Tozer, J. Chem. Phys. 119, 3015 (2003)](https://doi.org/10.1063/1.1590634) |
| `kt1_x` | `gga_x_kt1` |  | [T. W. Keal and D. J. Tozer, J. Chem. Phys. 119, 3015 (2003)](https://doi.org/10.1063/1.1590634) |
| `kt2` | `gga_xc_kt2` |  | [T. W. Keal and D. J. Tozer, J. Chem. Phys. 119, 3015 (2003)](https://doi.org/10.1063/1.1590634) |
| `kt3` | `gga_xc_kt3` |  | [T. W. Keal and D. J. Tozer, J. Chem. Phys. 121, 5654-5660 (2004)](https://doi.org/10.1063/1.1784777) |
| `lag_x` | `gga_x_lag` |  | [L. Vitos, B. Johansson, J. Kollár, and H. L. Skriver, Phys. Rev. B 62, 10046 (2000)](https://doi.org/10.1103/PhysRevB.62.10046) |
| `lg93_x` | `gga_x_lg93` |  | [D. J. Lacks and R. G. Gordon, Phys. Rev. A 47, 4681 (1993)](https://doi.org/10.1103/PhysRevA.47.4681) |
| `llp_x` | `gga_x_llp` |  | [H. Lee, C. Lee, and R. G. Parr, Phys. Rev. A 44, 768 (1991)](https://doi.org/10.1103/PhysRevA.44.768) |
| `lspbe_x` | `gga_x_lspbe` |  | [J. C. Pacheco-Kato, J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela, Chem. Phys. Lett. 651, 268-273 (2016)](https://doi.org/10.1016/j.cplett.2016.03.028) |
| `lsrpbe_x` | `gga_x_lsrpbe` |  | [J. C. Pacheco-Kato, J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela, Chem. Phys. Lett. 651, 268-273 (2016)](https://doi.org/10.1016/j.cplett.2016.03.028) |
| `lv_rpw86_x` | `gga_x_lv_rpw86` |  | [K. Berland and P. Hyldgaard, Phys. Rev. B 89, 035412 (2014)](https://doi.org/10.1103/PhysRevB.89.035412) |
| `mb88_x` | `gga_x_mb88` |  | [V. Tognetti and C. Adamo, J. Phys. Chem. A 113, 14415 (2009)](https://doi.org/10.1021/jp903672e) |
| `mohlyp` | `gga_xc_mohlyp` |  | [N. E. Schultz, Y. Zhao, and D. G. Truhlar, J. Phys. Chem. A 109, 11127 (2005)](https://doi.org/10.1021/jp0539223) |
| `mohlyp2` | `gga_xc_mohlyp2` |  | [J. Zheng, Y. Zhao, and D. G. Truhlar, J. Chem. Theory Comput. 5, 808 (2009)](https://doi.org/10.1021/ct800568m) |
| `mpbe_x` | `gga_x_mpbe` |  | [C. Adamo and V. Barone, J. Chem. Phys. 116, 5933 (2002)](https://doi.org/10.1063/1.1458927) |
| `mpwlyp1w` | `gga_xc_mpwlyp1w` |  | [E. E. Dahlke and D. G. Truhlar, J. Phys. Chem. B 109, 15677 (2005)](https://doi.org/10.1021/jp052436c) |
| `n12` | `gga_x_n12` + `gga_c_n12` |  | `n12_x` + `n12_c` |
| `n12_c` | `gga_c_n12` |  | [R. Peverati and D. G. Truhlar, J. Chem. Theory Comput. 8, 2310 (2012)](https://doi.org/10.1021/ct3002656) |
| `n12_sx_c` | `gga_c_n12_sx` |  | [R. Peverati and D. G. Truhlar, Phys. Chem. Chem. Phys. 14, 16187 (2012)](https://doi.org/10.1039/C2CP42576A) |
| `n12_sx_x` | `hyb_gga_x_n12_sx` |  | [R. Peverati and D. G. Truhlar, Phys. Chem. Chem. Phys. 14, 16187 (2012)](https://doi.org/10.1039/C2CP42576A) |
| `n12_x` | `gga_x_n12` |  | [R. Peverati and D. G. Truhlar, J. Chem. Theory Comput. 8, 2310 (2012)](https://doi.org/10.1021/ct3002656) |
| `ncap` | `gga_xc_ncap` |  | [J. Carmona-Espíndola, J. L. Gázquez, A. Vela, and S. B. Trickey, J. Chem. Theory Comput. 15, 303-310 (2019)](https://doi.org/10.1021/acs.jctc.8b00998) |
| `ncap_x` | `gga_x_ncap` |  | [J. Carmona-Espíndola, J. L. Gázquez, A. Vela, and S. B. Trickey, J. Chem. Theory Comput. 15, 303-310 (2019)](https://doi.org/10.1021/acs.jctc.8b00998) |
| `ncapr_x` | `gga_x_ncapr` |  | [J. Carmona-Espíndola, A. Flores, J. L. Gázquez, A. Vela, and S. B. Trickey, J. Chem. Phys. 157, 114109 (2022)](https://doi.org/10.1063/5.0096678) |
| `oblyp_d` | `gga_xc_oblyp_d` |  | [L. Goerigk and S. Grimme, J. Chem. Theory Comput. 6, 107 (2010)](https://doi.org/10.1021/ct900489g) |
| `olyp` | `gga_x_optx` + `gga_c_lyp` |  | `optx_x` + `lyp` |
| `op_b88_c` | `gga_c_op_b88` |  | [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 110, 10664 (1999)](https://doi.org/10.1063/1.479012) |
| `op_g96_c` | `gga_c_op_g96` |  | [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 110, 10664 (1999)](https://doi.org/10.1063/1.479012); [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 111, 5656-5667 (1999)](https://doi.org/10.1063/1.479954) |
| `op_pbe_c` | `gga_c_op_pbe` |  | [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 110, 10664 (1999)](https://doi.org/10.1063/1.479012); [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 111, 5656-5667 (1999)](https://doi.org/10.1063/1.479954) |
| `op_pw91_c` | `gga_c_op_pw91` |  | [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 110, 10664 (1999)](https://doi.org/10.1063/1.479012); [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 111, 5656-5667 (1999)](https://doi.org/10.1063/1.479954) |
| `op_xalpha_c` | `gga_c_op_xalpha` |  | [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 110, 10664 (1999)](https://doi.org/10.1063/1.479012); [T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 111, 5656-5667 (1999)](https://doi.org/10.1063/1.479954) |
| `opbe` | `gga_x_optx` + `gga_c_pbe` |  | `optx_x` + `pbe_c` |
| `opbe_d` | `gga_xc_opbe_d` |  | [L. Goerigk and S. Grimme, J. Chem. Theory Comput. 6, 107 (2010)](https://doi.org/10.1021/ct900489g) |
| `optb86b_vdw_x` | `gga_x_optb86b_vdw` |  | [J. Klimeš, D. R. Bowler, and A. Michaelides, Phys. Rev. B 83, 195131 (2011)](https://doi.org/10.1103/PhysRevB.83.195131) |
| `optb88_vdw_x` | `gga_x_optb88_vdw` |  | [J. Klimeš, D. R. Bowler, and A. Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010)](https://doi.org/10.1088/0953-8984/22/2/022201) |
| `optc_c` | `gga_c_optc` |  | [A. J. Cohen and N. C. Handy, Mol. Phys. 99, 607 (2001)](https://doi.org/10.1080/00268970010023435) |
| `optpbe_vdw_x` | `gga_x_optpbe_vdw` |  | [J. Klimeš, D. R. Bowler, and A. Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010)](https://doi.org/10.1088/0953-8984/22/2/022201) |
| `optx_x` | `gga_x_optx` |  | [N. C. Handy and A. J. Cohen, Mol. Phys. 99, 403 (2001)](https://doi.org/10.1080/00268970010018431) |
| `opwlyp_d` | `gga_xc_opwlyp_d` |  | [L. Goerigk and S. Grimme, J. Chem. Theory Comput. 6, 107 (2010)](https://doi.org/10.1021/ct900489g) |
| `p86vwn_c` | `gga_c_p86vwn` |  | [J. P. Perdew, Phys. Rev. B 33, 8822 (1986)](https://doi.org/10.1103/PhysRevB.33.8822) |
| `pbe1w` | `gga_xc_pbe1w` |  | [E. E. Dahlke and D. G. Truhlar, J. Phys. Chem. B 109, 15677 (2005)](https://doi.org/10.1021/jp052436c) |
| `pbe_gaussian_c` | `gga_c_pbe_gaussian` |  | [J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)](https://doi.org/10.1103/PhysRevLett.77.3865); [J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 78, 1396 (1997)](https://doi.org/10.1103/PhysRevLett.78.1396); Defined through Gaussian implementation. |
| `pbe_jrgx_c` | `gga_c_pbe_jrgx` |  | [L. S. Pedroza, A. J. R. da Silva, and K. Capelle, Phys. Rev. B 79, 201106 (2009)](https://doi.org/10.1103/PhysRevB.79.201106) |
| `pbe_jsjr_x` | `gga_x_pbe_jsjr` |  | [L. S. Pedroza, A. J. R. da Silva, and K. Capelle, Phys. Rev. B 79, 201106 (2009)](https://doi.org/10.1103/PhysRevB.79.201106) |
| `pbe_tca_x` | `gga_x_pbe_tca` |  | [V. Tognetti, P. Cortona, and C. Adamo, Chem. Phys. Lett. 460, 536 (2008)](https://doi.org/10.1016/j.cplett.2008.06.032) |
| `pbe_vwn_c` | `gga_c_pbe_vwn` |  | [E. Kraisler, G. Makov, and I. Kelson, Phys. Rev. A 82, 042516 (2010)](https://doi.org/10.1103/PhysRevA.82.042516); [J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)](https://doi.org/10.1103/PhysRevLett.77.3865); [J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 78, 1396 (1997)](https://doi.org/10.1103/PhysRevLett.78.1396) |
| `pbea_x` | `gga_x_pbea` |  | [G. K. H. Madsen, Phys. Rev. B 75, 195108 (2007)](https://doi.org/10.1103/PhysRevB.75.195108) |
| `pbefe_c` | `gga_c_pbefe` |  | [R. Sarmiento-Pérez, S. Botti, and M. A. L. Marques, J. Chem. Theory Comput. 11, 3844-3850 (2015)](https://doi.org/10.1021/acs.jctc.5b00529) |
| `pbefe_x` | `gga_x_pbefe` |  | [R. Sarmiento-Pérez, S. Botti, and M. A. L. Marques, J. Chem. Theory Comput. 11, 3844-3850 (2015)](https://doi.org/10.1021/acs.jctc.5b00529) |
| `pbeint` | `gga_x_pbeint` + `gga_c_pbeint` |  | `pbeint_x` + `pbeint_c` |
| `pbeint_c` | `gga_c_pbeint` |  | [E. Fabiano, L. A. Constantin, and F. Della Sala, Phys. Rev. B 82, 113104 (2010)](https://doi.org/10.1103/PhysRevB.82.113104) |
| `pbeint_x` | `gga_x_pbeint` |  | [E. Fabiano, L. A. Constantin, and F. Della Sala, Phys. Rev. B 82, 113104 (2010)](https://doi.org/10.1103/PhysRevB.82.113104) |
| `pbek1_vdw_x` | `gga_x_pbek1_vdw` |  | [J. Klimeš, D. R. Bowler, and A. Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010)](https://doi.org/10.1088/0953-8984/22/2/022201) |
| `pbeloc_c` | `gga_c_pbeloc` |  | [L. A. Constantin, E. Fabiano, and F. Della Sala, Phys. Rev. B 86, 035130 (2012)](https://doi.org/10.1103/PhysRevB.86.035130) |
| `pbelyp1w` | `gga_xc_pbelyp1w` |  | [E. E. Dahlke and D. G. Truhlar, J. Phys. Chem. B 109, 15677 (2005)](https://doi.org/10.1021/jp052436c) |
| `pbemol_c` | `gga_c_pbe_mol` |  | [J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela, J. Chem. Phys. 136, 104108 (2012)](https://doi.org/10.1063/1.3691197) |
| `pbemol_x` | `gga_x_pbe_mol` |  | [J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela, J. Chem. Phys. 136, 104108 (2012)](https://doi.org/10.1063/1.3691197) |
| `pbesol_c` | `gga_c_pbe_sol` |  | [J. P. Perdew, A. Ruzsinszky, G. I. Csonka, O. A. Vydrov, G. E. Scuseria, L. A. Constantin, X. Zhou, and K. Burke, Phys. Rev. Lett. 100, 136406 (2008)](https://doi.org/10.1103/PhysRevLett.100.136406) |
| `pbetrans_x` | `gga_x_pbetrans` |  | [É. Brémond, I. Ciofini, and C. Adamo, Mol. Phys. 114, 1059-1065 (2016)](https://doi.org/10.1080/00268976.2015.1132788) |
| `pw86_x` | `gga_x_pw86` |  | [J. P. Perdew and W. Yue, Phys. Rev. B 33, 8800 (1986)](https://doi.org/10.1103/PhysRevB.33.8800) |
| `pw86pbe` | `gga_x_pw86` + `gga_c_pbe` |  | `pw86_x` + `pbe_c` |
| `regtpss_c` | `gga_c_regtpss` |  | [J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun, Phys. Rev. Lett. 103, 026403 (2009)](https://doi.org/10.1103/PhysRevLett.103.026403) |
| `revssb_d_x` | `gga_x_revssb_d` |  | [M. Swart, M. Solá, and F. M. Bickelhaupt, J. Comput. Chem. 32, 1117-1127 (2011)](https://doi.org/10.1002/jcc.21693) |
| `rge2` | `gga_x_rge2` + `gga_c_rge2` |  | `rge2_x` + `rge2_c` |
| `rge2_c` | `gga_c_rge2` |  | [A. Ruzsinszky, G. I. Csonka, and G. E. Scuseria, J. Chem. Theory Comput. 5, 763 (2009)](https://doi.org/10.1021/ct8005369) |
| `rge2_x` | `gga_x_rge2` |  | [A. Ruzsinszky, G. I. Csonka, and G. E. Scuseria, J. Chem. Theory Comput. 5, 763 (2009)](https://doi.org/10.1021/ct8005369) |
| `rpw86_x` | `gga_x_rpw86` |  | [É. D. Murray, K. Lee, and D. C. Langreth, J. Chem. Theory Comput. 5, 2754 (2009)](https://doi.org/10.1021/ct900365q) |
| `s12g` | `gga_x_s12g` + `gga_c_pbe` |  | `s12g_x` + `pbe_c` |
| `s12g_x` | `gga_x_s12g` |  | [M. Swart, Chem. Phys. Lett. 580, 166-171 (2013)](https://doi.org/10.1016/j.cplett.2013.06.045) |
| `s12h_x` | `hyb_gga_x_s12h` |  | [M. Swart, Chem. Phys. Lett. 580, 166-171 (2013)](https://doi.org/10.1016/j.cplett.2013.06.045) |
| `sg4_x` | `gga_x_sg4` |  | [L. A. Constantin, A. Terentjevs, F. Della Sala, P. Cortona, and E. Fabiano, Phys. Rev. B 93, 045126 (2016)](https://doi.org/10.1103/PhysRevB.93.045126) |
| `sogga11` | `gga_x_sogga11` + `gga_c_sogga11` |  | `sogga11_x` + `sogga11_c` |
| `sogga11_c` | `gga_c_sogga11` |  | [R. Peverati, Y. Zhao, and D. G. Truhlar, J. Phys. Chem. Lett. 2, 1991 (2011)](https://doi.org/10.1021/jz200616w) |
| `sogga11_x` | `gga_x_sogga11` |  | [R. Peverati, Y. Zhao, and D. G. Truhlar, J. Phys. Chem. Lett. 2, 1991 (2011)](https://doi.org/10.1021/jz200616w) |
| `sogga11x_c` | `gga_c_sogga11_x` |  | [R. Peverati and D. G. Truhlar, J. Chem. Phys. 135, 191102 (2011)](https://doi.org/10.1063/1.3663871) |
| `sogga11x_x` | `hyb_gga_x_sogga11_x` |  | [R. Peverati and D. G. Truhlar, J. Chem. Phys. 135, 191102 (2011)](https://doi.org/10.1063/1.3663871) |
| `sogga_x` | `gga_x_sogga` |  | [Y. Zhao and D. G. Truhlar, J. Chem. Phys. 128, 184109 (2008)](https://doi.org/10.1063/1.2912068) |
| `spbe_c` | `gga_c_spbe` |  | [M. Swart, M. Solá, and F. M. Bickelhaupt, J. Chem. Phys. 131, 094103 (2009)](https://doi.org/10.1063/1.3213193) |
| `ssb_d_x` | `gga_x_ssb_d` |  | [M. Swart, M. Solá, and F. M. Bickelhaupt, J. Chem. Phys. 131, 094103 (2009)](https://doi.org/10.1063/1.3213193) |
| `ssb_sw_x` | `gga_x_ssb_sw` |  | [M. Swart, M. Solá, and F. M. Bickelhaupt, J. Comput. Methods Sci. Eng. 9, 69 (2009)](https://doi.org/10.3233/JCM-2009-0230) |
| `ssb_x` | `gga_x_ssb` |  | [M. Swart, M. Solá, and F. M. Bickelhaupt, J. Chem. Phys. 131, 094103 (2009)](https://doi.org/10.1063/1.3213193) |
| `t_pbe1_x` | `gga_x_t_pbe1` |  | [P. Borlido, J. Schmidt, A. W. Huran, F. Tran, M. A. L. Marques, and S. Botti, npj Comput. Mater. 6, 96 (2020)](https://doi.org/10.1038/s41524-020-00360-0) |
| `t_pbe2_x` | `gga_x_t_pbe2` |  | [P. Borlido, J. Schmidt, A. W. Huran, F. Tran, M. A. L. Marques, and S. Botti, npj Comput. Mater. 6, 96 (2020)](https://doi.org/10.1038/s41524-020-00360-0) |
| `tau_hcth_c` | `gga_c_tau_hcth` |  | [A. D. Boese and N. C. Handy, J. Chem. Phys. 116, 9559 (2002)](https://doi.org/10.1063/1.1476309) |
| `tca_c` | `gga_c_tca` |  | [V. Tognetti, P. Cortona, and C. Adamo, J. Chem. Phys. 128, 034101 (2008)](https://doi.org/10.1063/1.2816137) |
| `tm_lyp_c` | `gga_c_tm_lyp` |  | [A. J. Thakkar and S. P. McCarthy, J. Chem. Phys. 131, 134109 (2009)](https://doi.org/10.1063/1.3243845) |
| `tm_pbe_c` | `gga_c_tm_pbe` |  | [A. J. Thakkar and S. P. McCarthy, J. Chem. Phys. 131, 134109 (2009)](https://doi.org/10.1063/1.3243845) |
| `vmt84_ge_x` | `gga_x_vmt84_ge` |  | [A. Vela, J. C. Pacheco-Kato, J. L. Gázquez, J. M. del Campo, and S. B. Trickey, J. Chem. Phys. 136, 144115 (2012)](https://doi.org/10.1063/1.3701132) |
| `vmt84_pbe_x` | `gga_x_vmt84_pbe` |  | [A. Vela, J. C. Pacheco-Kato, J. L. Gázquez, J. M. del Campo, and S. B. Trickey, J. Chem. Phys. 136, 144115 (2012)](https://doi.org/10.1063/1.3701132) |
| `vmt_ge_x` | `gga_x_vmt_ge` |  | [A. Vela, V. Medel, and S. B. Trickey, J. Chem. Phys. 130, 244103 (2009)](https://doi.org/10.1063/1.3152713) |
| `vmt_pbe_x` | `gga_x_vmt_pbe` |  | [A. Vela, V. Medel, and S. B. Trickey, J. Chem. Phys. 130, 244103 (2009)](https://doi.org/10.1063/1.3152713) |
| `vv10` | `gga_xc_vv10` | VV10 b = 5.9, C = 0.0093 | [O. A. Vydrov and T. Van Voorhis, J. Chem. Phys. 133, 244103 (2010)](https://doi.org/10.1063/1.3521275) |
| `wc` | `gga_x_wc` + `gga_c_pbe` |  | `wc_x` + `pbe_c` |
| `wc_x` | `gga_x_wc` |  | [Z. Wu and R. E. Cohen, Phys. Rev. B 73, 235116 (2006)](https://doi.org/10.1103/PhysRevB.73.235116) |
| `wi0_c` | `gga_c_wi0` |  | [L. C. Wilson and S. Ivanov, Int. J. Quantum Chem. 69, 523 (1998)](https://doi.org/10.1002/(SICI)1097-461X(1998)69:4<523::AID-QUA9>3.0.CO;2-X) |
| `wi_c` | `gga_c_wi` |  | [L. C. Wilson and S. Ivanov, Int. J. Quantum Chem. 69, 523 (1998)](https://doi.org/10.1002/(SICI)1097-461X(1998)69:4<523::AID-QUA9>3.0.CO;2-X) |
| `wl_c` | `gga_c_wl` |  | [L. C. Wilson and M. Levy, Phys. Rev. B 41, 12930 (1990)](https://doi.org/10.1103/PhysRevB.41.12930) |
| `xlyp` | `gga_xc_xlyp` |  | [X. Xu and W. A. Goddard, Proc. Natl. Acad. Sci. U. S. A. 101, 2673 (2004)](https://doi.org/10.1073/pnas.0308730100) |
| `xpbe_c` | `gga_c_xpbe` |  | [X. Xu and W. A. Goddard, J. Chem. Phys. 121, 4068 (2004)](https://doi.org/10.1063/1.1771632) |
| `xpbe_x` | `gga_x_xpbe` |  | [X. Xu and W. A. Goddard, J. Chem. Phys. 121, 4068 (2004)](https://doi.org/10.1063/1.1771632) |
| `zpbeint_c` | `gga_c_zpbeint` |  | [L. A. Constantin, E. Fabiano, and F. Della Sala, Phys. Rev. B 84, 233103 (2011)](https://doi.org/10.1103/PhysRevB.84.233103) |
| `zpbesol_c` | `gga_c_zpbesol` |  | [L. A. Constantin, E. Fabiano, and F. Della Sala, Phys. Rev. B 84, 233103 (2011)](https://doi.org/10.1103/PhysRevB.84.233103) |
| `zvpbeint_c` | `gga_c_zvpbeint` |  | [L. A. Constantin, E. Fabiano, and F. Della Sala, J. Chem. Phys. 137, 194105 (2012)](https://doi.org/10.1063/1.4766324) |
| `zvpbesol_c` | `gga_c_zvpbesol` |  | [L. A. Constantin, E. Fabiano, and F. Della Sala, J. Chem. Phys. 137, 194105 (2012)](https://doi.org/10.1063/1.4766324) |

## Meta-generalised gradient

| Name | Libxc | Exact exchange | Publication or composition |
| --- | --- | --- | --- |
| `b97m_v` | `mgga_xc_b97m_v` | VV10 b = 6, C = 0.01 | [N. Mardirossian and M. Head-Gordon, J. Chem. Phys. 142, 074111 (2015)](https://doi.org/10.1063/1.4907719) |
| `bc95_c` | `mgga_c_bc95` |  | [A. D. Becke, J. Chem. Phys. 104, 1040 (1996)](https://doi.org/10.1063/1.470829) |
| `bloc` | `mgga_x_bloc` + `mgga_c_tpssloc` |  | `bloc_x` + `tpssloc_c` |
| `bloc_x` | `mgga_x_bloc` |  | [L. A. Constantin, E. Fabiano, and F. Della Sala, J. Chem. Theory Comput. 9, 2256 (2013)](https://doi.org/10.1021/ct400148r) |
| `bmk_x` | `hyb_mgga_x_bmk` |  | [A. D. Boese and J. M. L. Martin, J. Chem. Phys. 121, 3405 (2004)](https://doi.org/10.1063/1.1774975) |
| `cc_c` | `mgga_c_cc` |  | [T. Schmidt, E. Kraisler, A. Makmal, L. Kronik, and S. Kümmel, J. Chem. Phys. 140, 18A510 (2014)](https://doi.org/10.1063/1.4865942) |
| `cf22d_c` | `mgga_c_cf22d` |  | [Y. Liu, C. Zhang, Z. Liu, D. G. Truhlar, Y. Wang, and X. He, Nat. Comput. Sci. 3, 48-58 (2022)](https://doi.org/10.1038/s43588-022-00371-5) |
| `cf22d_x` | `hyb_mgga_x_cf22d` |  | [Y. Liu, C. Zhang, Z. Liu, D. G. Truhlar, Y. Wang, and X. He, Nat. Comput. Sci. 3, 48-58 (2022)](https://doi.org/10.1038/s43588-022-00371-5) |
| `dldf_c` | `mgga_c_dldf` |  | [K. Pernal, R. Podeszwa, K. Patkowski, and K. Szalewicz, Phys. Rev. Lett. 103, 263201 (2009)](https://doi.org/10.1103/PhysRevLett.103.263201) |
| `dldf_x` | `hyb_mgga_x_dldf` |  | [K. Pernal, R. Podeszwa, K. Patkowski, and K. Szalewicz, Phys. Rev. Lett. 103, 263201 (2009)](https://doi.org/10.1103/PhysRevLett.103.263201) |
| `gvt4_x` | `mgga_x_gvt4` |  | [T. Van Voorhis and G. E. Scuseria, J. Chem. Phys. 109, 400-410 (1998)](https://doi.org/10.1063/1.476577); [T. Van Voorhis and G. E. Scuseria, J. Chem. Phys. 129, 219901 (2008)](https://doi.org/10.1063/1.3005348) |
| `hle17` | `mgga_xc_hle17` |  | [P. Verma and D. G. Truhlar, J. Phys. Chem. C 121, 7144-7154 (2017)](https://doi.org/10.1021/acs.jpcc.7b01066) |
| `hlta_x` | `mgga_x_hlta` |  | [S. Lehtola and M. A. L. Marques, J. Chem. Theory Comput. 17, 943-948 (2021)](https://doi.org/10.1021/acs.jctc.0c01147) |
| `hyb_tau_hcth_x` | `hyb_mgga_x_tau_hcth` |  | [A. D. Boese and N. C. Handy, J. Chem. Phys. 116, 9559 (2002)](https://doi.org/10.1063/1.1476309) |
| `lta_x` | `mgga_x_lta` |  | [M. Ernzerhof and G. E. Scuseria, J. Chem. Phys. 111, 911 (1999)](https://doi.org/10.1063/1.479374) |
| `m05_2x_c` | `mgga_c_m05_2x` |  | [Y. Zhao, N. E. Schultz, and D. G. Truhlar, J. Chem. Theory Comput. 2, 364 (2006)](https://doi.org/10.1021/ct0502763) |
| `m05_2x_x` | `hyb_mgga_x_m05_2x` |  | [Y. Zhao, N. E. Schultz, and D. G. Truhlar, J. Chem. Theory Comput. 2, 364 (2006)](https://doi.org/10.1021/ct0502763) |
| `m05_c` | `mgga_c_m05` |  | [Y. Zhao, N. E. Schultz, and D. G. Truhlar, J. Chem. Phys. 123, 161103 (2005)](https://doi.org/10.1063/1.2126975) |
| `m05_x` | `hyb_mgga_x_m05` |  | [Y. Zhao, N. E. Schultz, and D. G. Truhlar, J. Chem. Phys. 123, 161103 (2005)](https://doi.org/10.1063/1.2126975) |
| `m06_2x_c` | `mgga_c_m06_2x` |  | [Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008)](https://doi.org/10.1007/s00214-007-0310-x) |
| `m06_2x_x` | `hyb_mgga_x_m06_2x` |  | [Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008)](https://doi.org/10.1007/s00214-007-0310-x) |
| `m06_c` | `mgga_c_m06` |  | [Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008)](https://doi.org/10.1007/s00214-007-0310-x) |
| `m06_hf_c` | `mgga_c_m06_hf` |  | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 110, 13126 (2006)](https://doi.org/10.1021/jp066479k) |
| `m06_hf_x` | `hyb_mgga_x_m06_hf` |  | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 110, 13126 (2006)](https://doi.org/10.1021/jp066479k) |
| `m06_l` | `mgga_x_m06_l` + `mgga_c_m06_l` |  | `m06_l_x` + `m06_l_c` |
| `m06_l_c` | `mgga_c_m06_l` |  | [Y. Zhao and D. G. Truhlar, J. Chem. Phys. 125, 194101 (2006)](https://doi.org/10.1063/1.2370993); [Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008)](https://doi.org/10.1007/s00214-007-0310-x) |
| `m06_l_x` | `mgga_x_m06_l` |  | [Y. Zhao and D. G. Truhlar, J. Chem. Phys. 125, 194101 (2006)](https://doi.org/10.1063/1.2370993) |
| `m06_sx_c` | `mgga_c_m06_sx` |  | [Y. Wang, P. Verma, L. Zhang, Y. Li, Z. Liu, D. G. Truhlar, and X. He, Proc. Natl. Acad. Sci. U. S. A. 117, 2294-2301 (2020)](https://doi.org/10.1073/pnas.1913699117) |
| `m06_sx_x` | `hyb_mgga_x_m06_sx` |  | [Y. Wang, P. Verma, L. Zhang, Y. Li, Z. Liu, D. G. Truhlar, and X. He, Proc. Natl. Acad. Sci. U. S. A. 117, 2294-2301 (2020)](https://doi.org/10.1073/pnas.1913699117) |
| `m06_x` | `hyb_mgga_x_m06` |  | [Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008)](https://doi.org/10.1007/s00214-007-0310-x) |
| `m08_hx_c` | `mgga_c_m08_hx` |  | [Y. Zhao and D. G. Truhlar, J. Chem. Theory Comput. 4, 1849 (2008)](https://doi.org/10.1021/ct800246v) |
| `m08_hx_x` | `hyb_mgga_x_m08_hx` |  | [Y. Zhao and D. G. Truhlar, J. Chem. Theory Comput. 4, 1849 (2008)](https://doi.org/10.1021/ct800246v) |
| `m08_so_c` | `mgga_c_m08_so` |  | [Y. Zhao and D. G. Truhlar, J. Chem. Theory Comput. 4, 1849 (2008)](https://doi.org/10.1021/ct800246v) |
| `m08_so_x` | `hyb_mgga_x_m08_so` |  | [Y. Zhao and D. G. Truhlar, J. Chem. Theory Comput. 4, 1849 (2008)](https://doi.org/10.1021/ct800246v) |
| `m11_c` | `mgga_c_m11` |  | [R. Peverati and D. G. Truhlar, J. Phys. Chem. Lett. 2, 2810 (2011)](https://doi.org/10.1021/jz201170d) |
| `m11_l` | `mgga_x_m11_l` + `mgga_c_m11_l` |  | `m11_l_x` + `m11_l_c` |
| `m11_l_c` | `mgga_c_m11_l` |  | [R. Peverati and D. G. Truhlar, J. Phys. Chem. Lett. 3, 117 (2012)](https://doi.org/10.1021/jz201525m) |
| `m11_l_x` | `mgga_x_m11_l` |  | [R. Peverati and D. G. Truhlar, J. Phys. Chem. Lett. 3, 117 (2012)](https://doi.org/10.1021/jz201525m) |
| `m11_x` | `hyb_mgga_x_m11` |  | [R. Peverati and D. G. Truhlar, J. Phys. Chem. Lett. 2, 2810 (2011)](https://doi.org/10.1021/jz201170d) |
| `mbeef` | `mgga_x_mbeef` + `gga_c_pbe_sol` |  | `mbeef_x` + `pbesol_c` |
| `mbeef_x` | `mgga_x_mbeef` |  | [J. Wellendorff, K. T. Lundgaard, K. W. Jacobsen, and T. Bligaard, J. Chem. Phys. 140, 144107 (2014)](https://doi.org/10.1063/1.4870397) |
| `mbeefvdw_x` | `mgga_x_mbeefvdw` |  | [K. T. Lundgaard, J. Wellendorff, J. Voss, K. W. Jacobsen, and T. Bligaard, Phys. Rev. B 93, 235162 (2016)](https://doi.org/10.1103/PhysRevB.93.235162) |
| `mcml_x` | `mgga_x_mcml` |  | [K. Brown, Y. Maimaiti, K. Trepte, T. Bligaard, and J. Voss, J. Comput. Chem. 42, 2004-2013 (2021)](https://doi.org/10.1002/jcc.26732) |
| `mggac_c` | `gga_c_mggac` |  | [B. Patra, S. Jana, L. A. Constantin, and P. Samal, Phys. Rev. B 100, 155140 (2019)](https://doi.org/10.1103/PhysRevB.100.155140) |
| `mn12_l` | `mgga_x_mn12_l` + `mgga_c_mn12_l` |  | `mn12_l_x` + `mn12_l_c` |
| `mn12_l_c` | `mgga_c_mn12_l` |  | [R. Peverati and D. G. Truhlar, Phys. Chem. Chem. Phys. 14, 13171 (2012)](https://doi.org/10.1039/C2CP42025B) |
| `mn12_l_x` | `mgga_x_mn12_l` |  | [R. Peverati and D. G. Truhlar, Phys. Chem. Chem. Phys. 14, 13171 (2012)](https://doi.org/10.1039/C2CP42025B) |
| `mn12_sx_c` | `mgga_c_mn12_sx` |  | [R. Peverati and D. G. Truhlar, Phys. Chem. Chem. Phys. 14, 16187 (2012)](https://doi.org/10.1039/C2CP42576A) |
| `mn12_sx_x` | `hyb_mgga_x_mn12_sx` |  | [R. Peverati and D. G. Truhlar, Phys. Chem. Chem. Phys. 14, 16187 (2012)](https://doi.org/10.1039/C2CP42576A) |
| `mn15_c` | `mgga_c_mn15` |  | [H. S. Yu, X. He, S. L. Li, and D. G. Truhlar, Chem. Sci. 7, 5032-5051 (2016)](https://doi.org/10.1039/C6SC00705H) |
| `mn15_l` | `mgga_x_mn15_l` + `mgga_c_mn15_l` |  | `mn15_l_x` + `mn15_l_c` |
| `mn15_l_c` | `mgga_c_mn15_l` |  | [H. S. Yu, X. He, and D. G. Truhlar, J. Chem. Theory Comput. 12, 1280-1293 (2016)](https://doi.org/10.1021/acs.jctc.5b01082) |
| `mn15_l_x` | `mgga_x_mn15_l` |  | [H. S. Yu, X. He, and D. G. Truhlar, J. Chem. Theory Comput. 12, 1280-1293 (2016)](https://doi.org/10.1021/acs.jctc.5b01082) |
| `mn15_x` | `hyb_mgga_x_mn15` |  | [H. S. Yu, X. He, S. L. Li, and D. G. Truhlar, Chem. Sci. 7, 5032-5051 (2016)](https://doi.org/10.1039/C6SC00705H) |
| `modtpss_x` | `mgga_x_modtpss` |  | [J. P. Perdew, A. Ruzsinszky, J. Tao, G. I. Csonka, and G. E. Scuseria, Phys. Rev. A 76, 042506 (2007)](https://doi.org/10.1103/PhysRevA.76.042506) |
| `ms0` | `mgga_x_ms0` + `gga_c_regtpss` |  | `ms0_x` + `regtpss_c` |
| `ms0_x` | `mgga_x_ms0` |  | [J. Sun, B. Xiao, and A. Ruzsinszky, J. Chem. Phys. 137, 051101 (2012)](https://doi.org/10.1063/1.4742312) |
| `ms1` | `mgga_x_ms1` + `gga_c_regtpss` |  | `ms1_x` + `regtpss_c` |
| `ms1_x` | `mgga_x_ms1` |  | [J. Sun, R. Haunschild, B. Xiao, I. W. Bulik, G. E. Scuseria, and J. P. Perdew, J. Chem. Phys. 138, 044113 (2013)](https://doi.org/10.1063/1.4789414) |
| `ms2` | `mgga_x_ms2` + `gga_c_regtpss` |  | `ms2_x` + `regtpss_c` |
| `ms2_rev_x` | `mgga_x_ms2_rev` |  | [J. Sun, R. Haunschild, B. Xiao, I. W. Bulik, G. E. Scuseria, and J. P. Perdew, J. Chem. Phys. 138, 044113 (2013)](https://doi.org/10.1063/1.4789414); [J. W. Furness and J. Sun, Phys. Rev. B 99, 041119 (2019)](https://doi.org/10.1103/PhysRevB.99.041119) |
| `ms2_x` | `mgga_x_ms2` |  | [J. Sun, R. Haunschild, B. Xiao, I. W. Bulik, G. E. Scuseria, and J. P. Perdew, J. Chem. Phys. 138, 044113 (2013)](https://doi.org/10.1063/1.4789414) |
| `ms2b_x` | `mgga_x_ms2b` |  | [J. W. Furness and J. Sun, Phys. Rev. B 99, 041119 (2019)](https://doi.org/10.1103/PhysRevB.99.041119) |
| `ms2h_x` | `hyb_mgga_x_ms2h` |  | [J. Sun, R. Haunschild, B. Xiao, I. W. Bulik, G. E. Scuseria, and J. P. Perdew, J. Chem. Phys. 138, 044113 (2013)](https://doi.org/10.1063/1.4789414) |
| `msb86bl_x` | `mgga_x_msb86bl` |  | [E. W. F. Smeets, J. Voss, and G.-J. Kroes, J. Phys. Chem. A 123, 5395-5406 (2019)](https://doi.org/10.1021/acs.jpca.9b02914) |
| `mspbel_x` | `mgga_x_mspbel` |  | [E. W. F. Smeets, J. Voss, and G.-J. Kroes, J. Phys. Chem. A 123, 5395-5406 (2019)](https://doi.org/10.1021/acs.jpca.9b02914) |
| `msrpbel_x` | `mgga_x_msrpbel` |  | [E. W. F. Smeets, J. Voss, and G.-J. Kroes, J. Phys. Chem. A 123, 5395-5406 (2019)](https://doi.org/10.1021/acs.jpca.9b02914) |
| `mtask_x` | `mgga_x_mtask` |  | [B. Neupane, H. Tang, N. K. Nepal, S. Adhikari, and A. Ruzsinszky, Phys. Rev. Mater. 5, 063803 (2021)](https://doi.org/10.1103/PhysRevMaterials.5.063803) |
| `mvs` | `mgga_x_mvs` + `gga_c_regtpss` |  | `mvs_x` + `regtpss_c` |
| `mvs_x` | `mgga_x_mvs` |  | [J. Sun, J. P. Perdew, and A. Ruzsinszky, Proc. Natl. Acad. Sci. U. S. A. 112, 685-689 (2015)](https://doi.org/10.1073/pnas.1423145112) |
| `mvsh_x` | `hyb_mgga_x_mvsh` |  | [J. Sun, J. P. Perdew, and A. Ruzsinszky, Proc. Natl. Acad. Sci. U. S. A. 112, 685-689 (2015)](https://doi.org/10.1073/pnas.1423145112) |
| `otpss_d` | `mgga_xc_otpss_d` |  | [L. Goerigk and S. Grimme, J. Chem. Theory Comput. 6, 107 (2010)](https://doi.org/10.1021/ct900489g) |
| `pi_m06_2x_c` | `mgga_c_pi_m06_2x` |  | [T. V. Losev, I. D. Ivanov, I. S. Gerasimov, N. V. Krivoshchapov, and M. G. Medvedev, J. Phys. Chem. A 128, 10921-10928 (2024)](https://doi.org/10.1021/acs.jpca.4c05085) |
| `pi_m06_2x_dl_c` | `mgga_c_pi_m06_2x_dl` |  | [T. V. Losev, I. D. Ivanov, I. S. Gerasimov, N. V. Krivoshchapov, and M. G. Medvedev, J. Phys. Chem. A 128, 10921-10928 (2024)](https://doi.org/10.1021/acs.jpca.4c05085) |
| `pi_m06_2x_dl_x` | `hyb_mgga_x_pi_m06_2x_dl` |  | [T. V. Losev, I. D. Ivanov, I. S. Gerasimov, N. V. Krivoshchapov, and M. G. Medvedev, J. Phys. Chem. A 128, 10921-10928 (2024)](https://doi.org/10.1021/acs.jpca.4c05085) |
| `pi_m06_2x_x` | `hyb_mgga_x_pi_m06_2x` |  | [T. V. Losev, I. D. Ivanov, I. S. Gerasimov, N. V. Krivoshchapov, and M. G. Medvedev, J. Phys. Chem. A 128, 10921-10928 (2024)](https://doi.org/10.1021/acs.jpca.4c05085) |
| `pkzb` | `mgga_x_pkzb` + `mgga_c_pkzb` |  | `pkzb_x` + `pkzb_c` |
| `pkzb_c` | `mgga_c_pkzb` |  | [J. P. Perdew, S. Kurth, A. Zupan, and P. Blaha, Phys. Rev. Lett. 82, 2544 (1999)](https://doi.org/10.1103/PhysRevLett.82.2544) |
| `pkzb_x` | `mgga_x_pkzb` |  | [J. P. Perdew, S. Kurth, A. Zupan, and P. Blaha, Phys. Rev. Lett. 82, 2544 (1999)](https://doi.org/10.1103/PhysRevLett.82.2544) |
| `r2scan01` | `mgga_x_r2scan01` + `mgga_c_r2scan01` |  | `r2scan01_x` + `r2scan01_c` |
| `r2scan01_c` | `mgga_c_r2scan01` |  | [N. A. W. Holzwarth, M. Torrent, J.-B. Charraud, and M. Côté, Phys. Rev. B 105, 125144 (2022)](https://doi.org/10.1103/PhysRevB.105.125144); [J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208-8215 (2020)](https://doi.org/10.1021/acs.jpclett.0c02405); [J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 9248-9248 (2020)](https://doi.org/10.1021/acs.jpclett.0c03077) |
| `r2scan01_x` | `mgga_x_r2scan01` |  | [N. A. W. Holzwarth, M. Torrent, J.-B. Charraud, and M. Côté, Phys. Rev. B 105, 125144 (2022)](https://doi.org/10.1103/PhysRevB.105.125144); [J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208-8215 (2020)](https://doi.org/10.1021/acs.jpclett.0c02405); [J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 9248-9248 (2020)](https://doi.org/10.1021/acs.jpclett.0c03077) |
| `regtm_x` | `mgga_x_regtm` |  | [A. Patra, S. Jana, and P. Samal, J. Chem. Phys. 153, 184112 (2020)](https://doi.org/10.1063/5.0025173) |
| `revm06_c` | `mgga_c_revm06` |  | [Y. Wang, P. Verma, X. Jin, D. G. Truhlar, and X. He, Proc. Natl. Acad. Sci. U. S. A. 115, 10257-10262 (2018)](https://doi.org/10.1073/pnas.1810421115) |
| `revm06_l` | `mgga_x_revm06_l` + `mgga_c_revm06_l` |  | `revm06_l_x` + `revm06_l_c` |
| `revm06_l_c` | `mgga_c_revm06_l` |  | [Y. Wang, X. Jin, H. S. Yu, D. G. Truhlar, and X. He, Proc. Natl. Acad. Sci. U. S. A. 114, 8487-8492 (2017)](https://doi.org/10.1073/pnas.1705670114) |
| `revm06_l_x` | `mgga_x_revm06_l` |  | [Y. Wang, X. Jin, H. S. Yu, D. G. Truhlar, and X. He, Proc. Natl. Acad. Sci. U. S. A. 114, 8487-8492 (2017)](https://doi.org/10.1073/pnas.1705670114) |
| `revm06_x` | `hyb_mgga_x_revm06` |  | [Y. Wang, P. Verma, X. Jin, D. G. Truhlar, and X. He, Proc. Natl. Acad. Sci. U. S. A. 115, 10257-10262 (2018)](https://doi.org/10.1073/pnas.1810421115) |
| `revm11_c` | `mgga_c_revm11` |  | [P. Verma, Y. Wang, S. Ghosh, X. He, and D. G. Truhlar, J. Phys. Chem. A 123, 2966-2990 (2019)](https://doi.org/10.1021/acs.jpca.8b11499) |
| `revm11_x` | `hyb_mgga_x_revm11` |  | [P. Verma, Y. Wang, S. Ghosh, X. He, and D. G. Truhlar, J. Phys. Chem. A 123, 2966-2990 (2019)](https://doi.org/10.1021/acs.jpca.8b11499) |
| `revscan0_x` | `hyb_mgga_x_revscan0` |  | [P. D. Mezei, G. I. Csonka, and M. Kállay, J. Chem. Theory Comput. 14, 2469-2479 (2018)](https://doi.org/10.1021/acs.jctc.8b00072) |
| `revscan_x` | `mgga_x_revscan` |  | [P. D. Mezei, G. I. Csonka, and M. Kállay, J. Chem. Theory Comput. 14, 2469-2479 (2018)](https://doi.org/10.1021/acs.jctc.8b00072) |
| `revtm` | `mgga_x_revtm` + `mgga_c_revtm` |  | `revtm_x` + `revtm_c` |
| `revtm_c` | `mgga_c_revtm` |  | [S. Jana, K. Sharma, and P. Samal, J. Phys. Chem. A 123, 6356-6369 (2019)](https://doi.org/10.1021/acs.jpca.9b02921) |
| `revtm_x` | `mgga_x_revtm` |  | [S. Jana, K. Sharma, and P. Samal, J. Phys. Chem. A 123, 6356-6369 (2019)](https://doi.org/10.1021/acs.jpca.9b02921) |
| `revtpss` | `mgga_x_revtpss` + `mgga_c_revtpss` |  | `revtpss_x` + `revtpss_c` |
| `revtpss_c` | `mgga_c_revtpss` |  | [J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun, Phys. Rev. Lett. 103, 026403 (2009)](https://doi.org/10.1103/PhysRevLett.103.026403); [J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun, Phys. Rev. Lett. 106, 179902 (2011)](https://doi.org/10.1103/PhysRevLett.106.179902) |
| `revtpss_x` | `mgga_x_revtpss` |  | [J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun, Phys. Rev. Lett. 103, 026403 (2009)](https://doi.org/10.1103/PhysRevLett.103.026403); [J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun, Phys. Rev. Lett. 106, 179902 (2011)](https://doi.org/10.1103/PhysRevLett.106.179902) |
| `rmsb86bl_x` | `mgga_x_rmsb86bl` |  | [Y. Cai, R. Michiels, F. De Luca, E. Neyts, X. Tu, A. Bogaerts, and N. Gerrits, J. Phys. Chem. C 128, 8611-8620 (2024)](https://doi.org/10.1021/acs.jpcc.4c01110) |
| `rmspbel_x` | `mgga_x_rmspbel` |  | [Y. Cai, R. Michiels, F. De Luca, E. Neyts, X. Tu, A. Bogaerts, and N. Gerrits, J. Phys. Chem. C 128, 8611-8620 (2024)](https://doi.org/10.1021/acs.jpcc.4c01110) |
| `rmsrpbel_x` | `mgga_x_rmsrpbel` |  | [Y. Cai, R. Michiels, F. De Luca, E. Neyts, X. Tu, A. Bogaerts, and N. Gerrits, J. Phys. Chem. C 128, 8611-8620 (2024)](https://doi.org/10.1021/acs.jpcc.4c01110) |
| `rppscan` | `mgga_x_rppscan` + `mgga_c_rppscan` |  | `rppscan_x` + `rppscan_c` |
| `rppscan_c` | `mgga_c_rppscan` |  | [J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Chem. Phys. 156, 034109 (2022)](https://doi.org/10.1063/5.0073623) |
| `rppscan_x` | `mgga_x_rppscan` |  | [J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Chem. Phys. 156, 034109 (2022)](https://doi.org/10.1063/5.0073623) |
| `rscan` | `mgga_x_rscan` + `mgga_c_rscan` |  | `rscan_x` + `rscan_c` |
| `rscan_c` | `mgga_c_rscan` |  | [A. P. Bartók and J. R. Yates, J. Chem. Phys. 150, 161101 (2019)](https://doi.org/10.1063/1.5094646) |
| `rscan_x` | `mgga_x_rscan` |  | [A. P. Bartók and J. R. Yates, J. Chem. Phys. 150, 161101 (2019)](https://doi.org/10.1063/1.5094646) |
| `rtpss_x` | `mgga_x_rtpss` |  | [A. J. Garza, A. T. Bell, and M. Head-Gordon, J. Chem. Theory Comput. 14, 3083-3090 (2018)](https://doi.org/10.1021/acs.jctc.8b00288) |
| `scan0_x` | `hyb_mgga_x_scan0` |  | [K. Hui and J.-D. Chai, J. Chem. Phys. 144, 044114 (2016)](https://doi.org/10.1063/1.4940734) |
| `t_hle17` | `mgga_xc_t_hle17` |  | [P. Borlido, J. Schmidt, A. W. Huran, F. Tran, M. A. L. Marques, and S. Botti, npj Comput. Mater. 6, 96 (2020)](https://doi.org/10.1038/s41524-020-00360-0) |
| `task` | `mgga_x_task` + `lda_c_pw` |  | `task_x` + `pw92` |
| `task_x` | `mgga_x_task` |  | [T. Aschebrock and S. Kümmel, Phys. Rev. Res. 1, 033082 (2019)](https://doi.org/10.1103/PhysRevResearch.1.033082) |
| `tau_hcth_x` | `mgga_x_tau_hcth` |  | [A. D. Boese and N. C. Handy, J. Chem. Phys. 116, 9559 (2002)](https://doi.org/10.1063/1.1476309) |
| `tlda_x` | `mgga_x_tlda` |  | [F. G. Eich and M. Hellgren, J. Chem. Phys. 141, 224107 (2014)](https://doi.org/10.1063/1.4903273) |
| `tm` | `mgga_x_tm` + `mgga_c_tm` |  | `tm_x` + `tm_c` |
| `tm_c` | `mgga_c_tm` |  | [J. Tao and Y. Mo, Phys. Rev. Lett. 117, 073001 (2016)](https://doi.org/10.1103/PhysRevLett.117.073001) |
| `tm_x` | `mgga_x_tm` |  | [J. Tao and Y. Mo, Phys. Rev. Lett. 117, 073001 (2016)](https://doi.org/10.1103/PhysRevLett.117.073001) |
| `tpssloc_c` | `mgga_c_tpssloc` |  | [L. A. Constantin, E. Fabiano, and F. Della Sala, Phys. Rev. B 86, 035130 (2012)](https://doi.org/10.1103/PhysRevB.86.035130) |
| `tpsslyp1w` | `mgga_xc_tpsslyp1w` |  | [E. E. Dahlke and D. G. Truhlar, J. Phys. Chem. B 109, 15677 (2005)](https://doi.org/10.1021/jp052436c) |
| `vcml_x` | `mgga_x_vcml` |  | [K. Trepte and J. Voss, J. Comput. Chem. 43, 1104-1112 (2022)](https://doi.org/10.1002/jcc.26872) |
| `vsxc` | `mgga_x_gvt4` + `mgga_c_vsxc` |  | `gvt4_x` + `vsxc_c` |
| `vsxc_c` | `mgga_c_vsxc` |  | [T. Van Voorhis and G. E. Scuseria, J. Chem. Phys. 109, 400-410 (1998)](https://doi.org/10.1063/1.476577); [T. Van Voorhis and G. E. Scuseria, J. Chem. Phys. 129, 219901 (2008)](https://doi.org/10.1063/1.3005348) |

## Hybrids

| Name | Libxc | Exact exchange | Publication or composition |
| --- | --- | --- | --- |
| `apbe0` | `hyb_gga_xc_apbe0` | 0.25 | [E. Fabiano, L. A. Constantin, P. Cortona, and F. Della Sala, J. Chem. Theory Comput. 11, 122-131 (2015)](https://doi.org/10.1021/ct500902p) |
| `apf` | `hyb_gga_xc_apf` | 0.22945 | [A. Austin, G. A. Petersson, M. J. Frisch, F. J. Dobek, G. Scalmani, and K. Throssell, J. Chem. Theory Comput. 8, 4989-5007 (2012)](https://doi.org/10.1021/ct300778e) |
| `b1lyp` | `hyb_gga_xc_b1lyp` | 0.25 | [C. Adamo and V. Barone, Chem. Phys. Lett. 274, 242 (1997)](https://doi.org/10.1016/S0009-2614(97)00651-9) |
| `b1pw91` | `hyb_gga_xc_b1pw91` | 0.25 | [C. Adamo and V. Barone, Chem. Phys. Lett. 274, 242 (1997)](https://doi.org/10.1016/S0009-2614(97)00651-9) |
| `b1wc` | `hyb_gga_xc_b1wc` | 0.16 | [D. I. Bilc, R. Orlando, R. Shaltaf, G.-M. Rignanese, J. Íñiguez, and Ph. Ghosez, Phys. Rev. B 77, 165107 (2008)](https://doi.org/10.1103/PhysRevB.77.165107) |
| `b3lyp_mcm1` | `hyb_gga_xc_b3lyp_mcm1` | 0.1986 | [M. T. Caldeira and R. Custodio, J. Mol. Model. 25, 62 (2019)](https://doi.org/10.1007/s00894-019-3952-4) |
| `b3lyp_mcm2` | `hyb_gga_xc_b3lyp_mcm2` | 0.2228 | [M. T. Caldeira and R. Custodio, J. Mol. Model. 25, 62 (2019)](https://doi.org/10.1007/s00894-019-3952-4) |
| `b3lyp_vwn3` | `hyb_gga_xc_b3lyp` | 0.2 | [P. J. Stephens, F. J. Devlin, C. F. Chabalowski, and M. J. Frisch, J. Phys. Chem. 98, 11623 (1994)](https://doi.org/10.1021/j100096a001) |
| `b3lyps` | `hyb_gga_xc_b3lyps` | 0.15 | [M. Reiher, O. Salomon, and B. A. Hess, Theor. Chem. Acc. 107, 48-55 (2001)](https://doi.org/10.1007/s00214-001-0300-3) |
| `b3p86_nwchem` | `hyb_gga_xc_b3p86_nwchem` | 0.2 | [A. D. Becke, J. Chem. Phys. 98, 5648 (1993)](https://doi.org/10.1063/1.464913); [E. Aprà et al., J. Chem. Phys. 152, 184102 (2020)](https://doi.org/10.1063/5.0004997) (NWChem implementation). |
| `b3p86_vwn3` | `hyb_gga_xc_b3p86` | 0.2 | [A. D. Becke, J. Chem. Phys. 98, 5648 (1993)](https://doi.org/10.1063/1.464913); [S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)](https://doi.org/10.1139/p80-159) (Gaussian VWN3 convention). |
| `b5050lyp` | `hyb_gga_xc_b5050lyp` | 0.5 | [Y. Shao, M. Head-Gordon, and A. I. Krylov, J. Chem. Phys. 118, 4807-4818 (2003)](https://doi.org/10.1063/1.1545679) |
| `b86b95` | `hyb_mgga_xc_b86b95` | 0.28 | [A. D. Becke, J. Chem. Phys. 104, 1040 (1996)](https://doi.org/10.1063/1.470829) |
| `b88b95` | `hyb_mgga_xc_b88b95` | 0.28 | [A. D. Becke, J. Chem. Phys. 104, 1040 (1996)](https://doi.org/10.1063/1.470829) |
| `b93` | `hyb_lda_xc_b93` | 0.5 | [A. D. Becke, J. Chem. Phys. 98, 1372 (1993)](https://doi.org/10.1063/1.464304) |
| `b97` | `hyb_gga_xc_b97` | 0.1943 | [A. D. Becke, J. Chem. Phys. 107, 8554 (1997)](https://doi.org/10.1063/1.475007) |
| `b97_1` | `hyb_gga_xc_b97_1` | 0.21 | [F. A. Hamprecht, A. J. Cohen, D. J. Tozer, and N. C. Handy, J. Chem. Phys. 109, 6264 (1998)](https://doi.org/10.1063/1.477267) |
| `b97_1p` | `hyb_gga_xc_b97_1p` | 0.15 | [A. J. Cohen and N. C. Handy, Chem. Phys. Lett. 316, 160 (2000)](https://doi.org/10.1016/S0009-2614(99)01273-7) |
| `b97_2` | `hyb_gga_xc_b97_2` | 0.21 | [P. J. Wilson, T. J. Bradley, and D. J. Tozer, J. Chem. Phys. 115, 9233 (2001)](https://doi.org/10.1063/1.1412605) |
| `b97_3` | `hyb_gga_xc_b97_3` | 0.269288 | [T. W. Keal and D. J. Tozer, J. Chem. Phys. 123, 121103 (2005)](https://doi.org/10.1063/1.2061227) |
| `b97_k` | `hyb_gga_xc_b97_k` | 0.42 | [A. D. Boese and J. M. L. Martin, J. Chem. Phys. 121, 3405 (2004)](https://doi.org/10.1063/1.1774975) |
| `bb1k` | `hyb_mgga_xc_bb1k` | 0.42 | [Y. Zhao, B. J. Lynch, and D. G. Truhlar, J. Phys. Chem. A 108, 2715 (2004)](https://doi.org/10.1021/jp049908s) |
| `bhandh` | `hyb_gga_xc_bhandh` | 0.5 | [A. D. Becke, J. Chem. Phys. 98, 1372 (1993)](https://doi.org/10.1063/1.464304); Defined through Gaussian implementation. |
| `blyp35` | `hyb_gga_xc_blyp35` | 0.35 | [M. Renz, K. Theilacker, C. Lambert, and M. Kaupp, J. Am. Chem. Soc. 131, 16292-16302 (2009)](https://doi.org/10.1021/ja9070859); [M. Kaupp, M. Renz, M. Parthey, M. Stolte, F. Würthner, and C. Lambert, Phys. Chem. Chem. Phys. 13, 16973-16986 (2011)](https://doi.org/10.1039/C1CP21772K) |
| `bmk` | `hyb_mgga_x_bmk` + `gga_c_bmk` | 0.42 | `bmk_x` + `bmk_c` |
| `cam_lda0` | `hyb_lda_xc_cam_lda0` | 0.25, long range 0.25 more, ω = 0.333333 | [M. A. Mosquera, C. H. Borca, M. A. Ratner, and G. C. Schatz, J. Phys. Chem. A 120, 1605-1612 (2016)](https://doi.org/10.1021/acs.jpca.5b10864) |
| `cam_pbeh` | `hyb_gga_xc_cam_pbeh` | 1, long range -0.8 more, ω = 0.7 | [W. Chen, G. Miceli, G.-M. Rignanese, and A. Pasquarello, Phys. Rev. Mater. 2, 073803 (2018)](https://doi.org/10.1103/PhysRevMaterials.2.073803) |
| `cam_qtp_00` | `hyb_gga_xc_cam_qtp_00` | 0.54, long range 0.37 more, ω = 0.29 | [P. Verma and R. J. Bartlett, J. Chem. Phys. 140, 18A534 (2014)](https://doi.org/10.1063/1.4871409) |
| `cam_qtp_01` | `hyb_gga_xc_cam_qtp_01` | 0.23, long range 0.77 more, ω = 0.31 | [Y. Jin and R. J. Bartlett, J. Chem. Phys. 145, 034107 (2016)](https://doi.org/10.1063/1.4955497) |
| `cam_qtp_02` | `hyb_gga_xc_cam_qtp_02` | 0.28, long range 0.72 more, ω = 0.335 | [R. L. A. Haiduke and R. J. Bartlett, J. Chem. Phys. 148, 184106 (2018)](https://doi.org/10.1063/1.5025723) |
| `cam_s12g` | `hyb_gga_x_cam_s12g` + `gga_c_pbe` | long range 0.34485, ω = 1.52421 | `cam_s12g_x` + `pbe_c` |
| `cam_s12h` | `hyb_gga_x_cam_s12h` + `gga_c_pbe` | 0.25, long range 0.108978 more, ω = 0.485169 | `cam_s12h_x` + `pbe_c` |
| `camh_b3lyp` | `hyb_gga_xc_camh_b3lyp` | 0.19, long range 0.31 more, ω = 0.33 | [Y. Shao, Y. Mei, D. Sundholm, and V. R. I. Kaila, J. Chem. Theory Comput. 16, 587-600 (2020)](https://doi.org/10.1021/acs.jctc.9b00823) |
| `cap0` | `hyb_gga_xc_cap0` | 0.25 | [J. Carmona-Espíndola, J. L. Gázquez, A. Vela, and S. B. Trickey, Theor. Chem. Acc. 135, 120 (2016)](https://doi.org/10.1007/s00214-016-1864-2) |
| `cf22d` | `hyb_mgga_x_cf22d` + `mgga_c_cf22d` | 0.462806 | `cf22d_x` + `cf22d_c` |
| `cqtp25` | `hyb_gga_xc_cqtp25` | 0.5052, long range 0.4948 more, ω = 0.4153 | [R. A. Mendes, N. J. King, A. Brown, R. J. Bartlett, and M. Klobukowski, J. Chem. Phys. 163, 184107 (2025)](https://doi.org/10.1063/5.0294785) |
| `dldf` | `hyb_mgga_x_dldf` + `mgga_c_dldf` | 0.614413 | `dldf_x` + `dldf_c` |
| `edf2` | `hyb_gga_xc_edf2` | 0.1695 | [C. Y. Lin, M. W. George, and P. M. W. Gill, Aust. J. Chem. 57, 365-370 (2004)](https://doi.org/10.1071/CH03263) |
| `hflyp` | `hyb_gga_xc_hflyp` | 1 | [C. Lee, W. Yang, and R. G. Parr, Phys. Rev. B 37, 785 (1988)](https://doi.org/10.1103/PhysRevB.37.785); [B. Miehlich, A. Savin, H. Stoll, and H. Preuss, Chem. Phys. Lett. 157, 200 (1989)](https://doi.org/10.1016/0009-2614(89)87234-3) |
| `hjs_b88` | `hyb_gga_xc_hjs_b88` | 0.25, long range -0.25 more, ω = 0.11 | [T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)](https://doi.org/10.1063/1.2921797) |
| `hjs_b97x` | `hyb_gga_xc_hjs_b97x` | 0.25, long range -0.25 more, ω = 0.11 | [T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)](https://doi.org/10.1063/1.2921797) |
| `hjs_pbe` | `hyb_gga_xc_hjs_pbe` | 0.25, long range -0.25 more, ω = 0.11 | [T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)](https://doi.org/10.1063/1.2921797) |
| `hjs_pbe_sol` | `hyb_gga_xc_hjs_pbe_sol` | 0.25, long range -0.25 more, ω = 0.11 | [T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)](https://doi.org/10.1063/1.2921797) |
| `hpbeint` | `hyb_gga_xc_hpbeint` | 0.166667 | [E. Fabiano, L. A. Constantin, and F. Della Sala, Int. J. Quantum Chem. 113, 673-682 (2013)](https://doi.org/10.1002/qua.24042) |
| `hse_sol` | `hyb_gga_xc_hse_sol` | 0.25, long range -0.25 more, ω = 0.11 | [L. Schimka, J. Harl, and G. Kresse, J. Chem. Phys. 134, 024116 (2011)](https://doi.org/10.1063/1.3524336) |
| `hyb_tau_hcth` | `hyb_mgga_x_tau_hcth` + `gga_c_hyb_tau_hcth` | 0.15 | `hyb_tau_hcth_x` + `hyb_tau_hcth_c` |
| `kmlyp` | `hyb_gga_xc_kmlyp` | 0.557 | [J. K. Kang and C. B. Musgrave, J. Chem. Phys. 115, 11040-11051 (2001)](https://doi.org/10.1063/1.1415079) |
| `lb07` | `hyb_gga_xc_lb07` | long range 1, ω = 0.5 | [E. Livshits and R. Baer, Phys. Chem. Chem. Phys. 9, 2932-2941 (2007)](https://doi.org/10.1039/B617919C) |
| `lc_blyp_ea` | `hyb_gga_xc_lc_blyp_ea` | long range 1, ω = 0.3 | [L. N. Anderson, M. B. Oviedo, and B. M. Wong, J. Chem. Theory Comput. 13, 1656-1666 (2017)](https://doi.org/10.1021/acs.jctc.6b01249); [Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, and K. Hirao, J. Chem. Phys. 120, 8425-8433 (2004)](https://doi.org/10.1063/1.1688752) |
| `lc_bop` | `hyb_gga_xc_lc_bop` | long range 1, ω = 0.47 | [J.-W. Song, T. Hirosawa, T. Tsuneda, and K. Hirao, J. Chem. Phys. 126, 154105 (2007)](https://doi.org/10.1063/1.2721532) |
| `lc_pbeop` | `hyb_gga_xc_lc_pbeop` | long range 1, ω = 0.33 | [Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, and K. Hirao, J. Chem. Phys. 120, 8425-8433 (2004)](https://doi.org/10.1063/1.1688752) |
| `lc_qtp` | `hyb_gga_xc_lc_qtp` | long range 1, ω = 0.475 | [R. L. A. Haiduke and R. J. Bartlett, J. Chem. Phys. 148, 184106 (2018)](https://doi.org/10.1063/1.5025723) |
| `lc_vv10` | `hyb_gga_xc_lc_vv10` | long range 1, ω = 0.45, VV10 b = 6.3, C = 0.0089 | [O. A. Vydrov and T. Van Voorhis, J. Chem. Phys. 133, 244103 (2010)](https://doi.org/10.1063/1.3521275) |
| `lc_wpbe08_whs` | `hyb_gga_xc_lc_wpbe08_whs` | long range 1, ω = 0.45 | [E. Weintraub, T. M. Henderson, and G. E. Scuseria, J. Chem. Theory Comput. 5, 754-762 (2009)](https://doi.org/10.1021/ct800530u); [T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)](https://doi.org/10.1063/1.2921797) |
| `lc_wpbe_whs` | `hyb_gga_xc_lc_wpbe_whs` | long range 1, ω = 0.4 | [E. Weintraub, T. M. Henderson, and G. E. Scuseria, J. Chem. Theory Comput. 5, 754-762 (2009)](https://doi.org/10.1021/ct800530u); [T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)](https://doi.org/10.1063/1.2921797) |
| `lc_wpbeh_whs` | `hyb_gga_xc_lc_wpbeh_whs` | 0.25, long range 0.75 more, ω = 0.4 | [E. Weintraub, T. M. Henderson, and G. E. Scuseria, J. Chem. Theory Comput. 5, 754-762 (2009)](https://doi.org/10.1021/ct800530u); [T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)](https://doi.org/10.1063/1.2921797) |
| `lc_wpbesol_whs` | `hyb_gga_xc_lc_wpbesol_whs` | long range 1, ω = 0.6 | [E. Weintraub, T. M. Henderson, and G. E. Scuseria, J. Chem. Theory Comput. 5, 754-762 (2009)](https://doi.org/10.1021/ct800530u); [T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)](https://doi.org/10.1063/1.2921797) |
| `lda0` | `hyb_lda_xc_lda0` | 0.25 | [P. Rinke, A. Schleife, E. Kioupakis, A. Janotti, C. Rödl, F. Bechstedt, M. Scheffler, and C. G. Van de Walle, Phys. Rev. Lett. 108, 126404 (2012)](https://doi.org/10.1103/PhysRevLett.108.126404) |
| `lrc_wpbe` | `hyb_gga_xc_lrc_wpbe` | long range 1, ω = 0.3 | [M. A. Rohrdanz, K. M. Martins, and J. M. Herbert, J. Chem. Phys. 130, 054112 (2009)](https://doi.org/10.1063/1.3073302) |
| `lrc_wpbeh` | `hyb_gga_xc_lrc_wpbeh` | 0.2, long range 0.8 more, ω = 0.2 | [M. A. Rohrdanz, K. M. Martins, and J. M. Herbert, J. Chem. Phys. 130, 054112 (2009)](https://doi.org/10.1063/1.3073302) |
| `m05` | `hyb_mgga_x_m05` + `mgga_c_m05` | 0.28 | `m05_x` + `m05_c` |
| `m05_2x` | `hyb_mgga_x_m05_2x` + `mgga_c_m05_2x` | 0.56 | `m05_2x_x` + `m05_2x_c` |
| `m06` | `hyb_mgga_x_m06` + `mgga_c_m06` | 0.27 | `m06_x` + `m06_c` |
| `m06_2x` | `hyb_mgga_x_m06_2x` + `mgga_c_m06_2x` | 0.54 | `m06_2x_x` + `m06_2x_c` |
| `m06_hf` | `hyb_mgga_x_m06_hf` + `mgga_c_m06_hf` | 1 | `m06_hf_x` + `m06_hf_c` |
| `m06_sx` | `hyb_mgga_x_m06_sx` + `mgga_c_m06_sx` | 0.335, long range -0.335 more, ω = 0.1 | `m06_sx_x` + `m06_sx_c` |
| `m08_hx` | `hyb_mgga_x_m08_hx` + `mgga_c_m08_hx` | 0.5223 | `m08_hx_x` + `m08_hx_c` |
| `m08_so` | `hyb_mgga_x_m08_so` + `mgga_c_m08_so` | 0.5679 | `m08_so_x` + `m08_so_c` |
| `m11` | `hyb_mgga_x_m11` + `mgga_c_m11` | 0.428, long range 0.572 more, ω = 0.25 | `m11_x` + `m11_c` |
| `mb3lyp_rc04` | `hyb_gga_xc_mb3lyp_rc04` | 0.2 | [V. Tognetti, P. Cortona, and C. Adamo, Chem. Phys. Lett. 439, 381 (2007)](https://doi.org/10.1016/j.cplett.2007.03.081) |
| `mcam_b3lyp` | `hyb_gga_xc_mcam_b3lyp` | 0.19, long range 0.19 more, ω = 0.33 | [P. N. Day, K. A. Nguyen, and R. Pachter, J. Chem. Phys. 125, 094103 (2006)](https://doi.org/10.1063/1.2338031) |
| `mn12_sx` | `hyb_mgga_x_mn12_sx` + `mgga_c_mn12_sx` | 0.25, long range -0.25 more, ω = 0.11 | `mn12_sx_x` + `mn12_sx_c` |
| `mn15` | `hyb_mgga_x_mn15` + `mgga_c_mn15` | 0.44 | `mn15_x` + `mn15_c` |
| `mpw1b95` | `hyb_mgga_xc_mpw1b95` | 0.31 | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 108, 6908 (2004)](https://doi.org/10.1021/jp048147q) |
| `mpw1k` | `hyb_gga_xc_mpw1k` | 0.428 | [B. J. Lynch, P. L. Fast, M. Harris, and D. G. Truhlar, J. Phys. Chem. A 104, 4811 (2000)](https://doi.org/10.1021/jp000497z) |
| `mpw1lyp` | `hyb_gga_xc_mpw1lyp` | 0.25 | [C. Adamo and V. Barone, J. Chem. Phys. 108, 664 (1998)](https://doi.org/10.1063/1.475428) |
| `mpw1pbe` | `hyb_gga_xc_mpw1pbe` | 0.25 | [C. Adamo and V. Barone, J. Chem. Phys. 108, 664 (1998)](https://doi.org/10.1063/1.475428) |
| `mpw3lyp` | `hyb_gga_xc_mpw3lyp` | 0.218 | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 108, 6908 (2004)](https://doi.org/10.1021/jp048147q) |
| `mpw3pw91` | `hyb_gga_xc_mpw3pw` | 0.2 | [C. Adamo and V. Barone, J. Chem. Phys. 108, 664 (1998)](https://doi.org/10.1063/1.475428) |
| `mpwb1k` | `hyb_mgga_xc_mpwb1k` | 0.44 | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 108, 6908 (2004)](https://doi.org/10.1021/jp048147q) |
| `mpwlyp1m` | `hyb_gga_xc_mpwlyp1m` | 0.05 | [N. E. Schultz, Y. Zhao, and D. G. Truhlar, J. Phys. Chem. A 109, 11127 (2005)](https://doi.org/10.1021/jp0539223) |
| `ms2h` | `hyb_mgga_x_ms2h` + `gga_c_regtpss` | 0.09 | `ms2h_x` + `regtpss_c` |
| `mvsh` | `hyb_mgga_x_mvsh` + `gga_c_regtpss` | 0.25 | `mvsh_x` + `regtpss_c` |
| `n12_sx` | `hyb_gga_x_n12_sx` + `gga_c_n12_sx` | 0.25, long range -0.25 more, ω = 0.11 | `n12_sx_x` + `n12_sx_c` |
| `o3lyp` | `hyb_gga_xc_o3lyp` | 0.1161 | [W.-M. Hoe, A. J. Cohen, and N. C. Handy, Chem. Phys. Lett. 341, 319-328 (2001)](https://doi.org/10.1016/S0009-2614(01)00581-4); [A. J. Cohen and N. C. Handy, Mol. Phys. 99, 607 (2001)](https://doi.org/10.1080/00268970010023435) |
| `pbe0_13` | `hyb_gga_xc_pbe0_13` | 0.333333 | [P. Cortona, J. Chem. Phys. 136, 086101 (2012)](https://doi.org/10.1063/1.3690462) |
| `pbe38` | `hyb_gga_xc_pbe38` | 0.375 | [S. Grimme, J. Antony, S. Ehrlich, and H. Krieg, J. Chem. Phys. 132, 154104 (2010)](https://doi.org/10.1063/1.3382344) |
| `pbe50` | `hyb_gga_xc_pbe50` | 0.5 | [Y. A. Bernard, Y. Shao, and A. I. Krylov, J. Chem. Phys. 136, 204103 (2012)](https://doi.org/10.1063/1.4714499) |
| `pbe_2x` | `hyb_gga_xc_pbe_2x` | 0.56 | [D. N. Tahchieva, D. Bakowies, R. Ramakrishnan, and O. A. von Lilienfeld, J. Chem. Theory Comput. 14, 4806-4817 (2018)](https://doi.org/10.1021/acs.jctc.8b00174) |
| `pbeb0` | `hyb_gga_xc_pbeb0` | 0.25 | [J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela, J. Chem. Phys. 136, 104108 (2012)](https://doi.org/10.1063/1.3691197) |
| `pbemol0` | `hyb_gga_xc_pbe_mol0` | 0.25 | [J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela, J. Chem. Phys. 136, 104108 (2012)](https://doi.org/10.1063/1.3691197) |
| `pbemolb0` | `hyb_gga_xc_pbe_molb0` | 0.25 | [J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela, J. Chem. Phys. 136, 104108 (2012)](https://doi.org/10.1063/1.3691197) |
| `pbesol0` | `hyb_gga_xc_pbe_sol0` | 0.25 | [J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela, J. Chem. Phys. 136, 104108 (2012)](https://doi.org/10.1063/1.3691197) |
| `pi_m06_2x` | `hyb_mgga_x_pi_m06_2x` + `mgga_c_pi_m06_2x` | 0.54 | `pi_m06_2x_x` + `pi_m06_2x_c` |
| `pw6b95` | `hyb_mgga_xc_pw6b95` | 0.28 | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 109, 5656 (2005)](https://doi.org/10.1021/jp050536c) |
| `pw86b95` | `hyb_mgga_xc_pw86b95` | 0.29 | [A. D. Becke, J. Chem. Phys. 104, 1040 (1996)](https://doi.org/10.1063/1.470829) |
| `pwb6k` | `hyb_mgga_xc_pwb6k` | 0.46 | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 109, 5656 (2005)](https://doi.org/10.1021/jp050536c) |
| `qtp17` | `hyb_gga_xc_qtp17` | 0.62 | [Y. Jin and R. J. Bartlett, J. Chem. Phys. 149, 064111 (2018)](https://doi.org/10.1063/1.5038434) |
| `r2scan0` | `hyb_mgga_xc_r2scan0` | 0.25 | [M. Bursch, H. Neugebauer, S. Ehlert, and S. Grimme, J. Chem. Phys. 156, 134105 (2022)](https://doi.org/10.1063/5.0086040) |
| `r2scan50` | `hyb_mgga_xc_r2scan50` | 0.5 | [M. Bursch, H. Neugebauer, S. Ehlert, and S. Grimme, J. Chem. Phys. 156, 134105 (2022)](https://doi.org/10.1063/5.0086040) |
| `r2scanh` | `hyb_mgga_xc_r2scanh` | 0.1 | [M. Bursch, H. Neugebauer, S. Ehlert, and S. Grimme, J. Chem. Phys. 156, 134105 (2022)](https://doi.org/10.1063/5.0086040) |
| `rcam_b3lyp` | `hyb_gga_xc_rcam_b3lyp` | 0.18352, long range 0.94979 more, ω = 0.33 | [A. J. Cohen, P. Mori-Sánchez, and W. Yang, J. Chem. Phys. 126, 191109 (2007)](https://doi.org/10.1063/1.2741248) |
| `relpbe0` | `hyb_gga_xc_relpbe0` | 0.231187 | [A. Mitrofanov, N. Andreadi, V. Korolev, and S. Kalmykov, J. Chem. Phys. 155, 161103 (2021)](https://doi.org/10.1063/5.0067631) |
| `revb3lyp` | `hyb_gga_xc_revb3lyp` | 0.2 | [L. Lu, H. Hu, H. Hou, and B. Wang, Comput. Theor. Chem. 1015, 64 (2013)](https://doi.org/10.1016/j.comptc.2013.04.009); [L. Lu, Int. J. Quantum Chem. 115, 502-509 (2015)](https://doi.org/10.1002/qua.24876) |
| `revm06` | `hyb_mgga_x_revm06` + `mgga_c_revm06` | 0.4041 | `revm06_x` + `revm06_c` |
| `revm11` | `hyb_mgga_x_revm11` + `mgga_c_revm11` | 0.225, long range 0.775 more, ω = 0.4 | `revm11_x` + `revm11_c` |
| `revtpssh` | `hyb_mgga_xc_revtpssh` | 0.1 | [G. I. Csonka, J. P. Perdew, and A. Ruzsinszky, J. Chem. Theory Comput. 6, 3688 (2010)](https://doi.org/10.1021/ct100488v) |
| `s12h` | `hyb_gga_x_s12h` + `gga_c_pbe` | 0.25 | `s12h_x` + `pbe_c` |
| `sb98_1a` | `hyb_gga_xc_sb98_1a` | 0.229015 | [H. L. Schmider and A. D. Becke, J. Chem. Phys. 108, 9624 (1998)](https://doi.org/10.1063/1.476438) |
| `sb98_1b` | `hyb_gga_xc_sb98_1b` | 0.199352 | [H. L. Schmider and A. D. Becke, J. Chem. Phys. 108, 9624 (1998)](https://doi.org/10.1063/1.476438) |
| `sb98_1c` | `hyb_gga_xc_sb98_1c` | 0.192416 | [H. L. Schmider and A. D. Becke, J. Chem. Phys. 108, 9624 (1998)](https://doi.org/10.1063/1.476438) |
| `sb98_2a` | `hyb_gga_xc_sb98_2a` | 0.232055 | [H. L. Schmider and A. D. Becke, J. Chem. Phys. 108, 9624 (1998)](https://doi.org/10.1063/1.476438) |
| `sb98_2b` | `hyb_gga_xc_sb98_2b` | 0.237978 | [H. L. Schmider and A. D. Becke, J. Chem. Phys. 108, 9624 (1998)](https://doi.org/10.1063/1.476438) |
| `sb98_2c` | `hyb_gga_xc_sb98_2c` | 0.219847 | [H. L. Schmider and A. D. Becke, J. Chem. Phys. 108, 9624 (1998)](https://doi.org/10.1063/1.476438) |
| `scan0` | `hyb_mgga_x_scan0` + `mgga_c_scan` | 0.25 | `scan0_x` + `scan_c` |
| `sogga11x` | `hyb_gga_x_sogga11_x` + `gga_c_sogga11_x` | 0.4015 | `sogga11x_x` + `sogga11x_c` |
| `tau_hcth` | `mgga_x_tau_hcth` + `gga_c_tau_hcth` | 0.15 | `tau_hcth_x` + `tau_hcth_c` |
| `tpss0` | `hyb_mgga_xc_tpss0` | 0.25 | [S. Grimme, J. Phys. Chem. A 109, 3067-3077 (2005)](https://doi.org/10.1021/jp050036j) |
| `tpssh` | `hyb_mgga_xc_tpssh` | 0.1 | [V. N. Staroverov, G. E. Scuseria, J. Tao, and J. P. Perdew, J. Chem. Phys. 119, 12129 (2003)](https://doi.org/10.1063/1.1626543) |
| `tuned_cam_b3lyp` | `hyb_gga_xc_tuned_cam_b3lyp` | 0.0799, long range 0.9201 more, ω = 0.15 | [K. Okuno, Y. Shigeta, R. Kishi, H. Miyasaka, and M. Nakano, J. Photochem. Photobiol, A 235, 29 (2012)](https://doi.org/10.1016/j.jphotochem.2012.03.003) |
| `wb97` | `hyb_gga_xc_wb97` | long range 1, ω = 0.4 | [J.-D. Chai and M. Head-Gordon, J. Chem. Phys. 128, 084106 (2008)](https://doi.org/10.1063/1.2834918) |
| `wb97m_v` | `hyb_mgga_xc_wb97m_v` | 0.15, long range 0.85 more, ω = 0.3, VV10 b = 6, C = 0.01 | [N. Mardirossian and M. Head-Gordon, J. Chem. Phys. 144, 214110 (2016)](https://doi.org/10.1063/1.4952647) |
| `wb97x` | `hyb_gga_xc_wb97x` | 0.157706, long range 0.842294 more, ω = 0.3 | [J.-D. Chai and M. Head-Gordon, J. Chem. Phys. 128, 084106 (2008)](https://doi.org/10.1063/1.2834918) |
| `wb97x_d` | `hyb_gga_xc_wb97x_d` | 0.222036, long range 0.777964 more, ω = 0.2 | [J.-D. Chai and M. Head-Gordon, Phys. Chem. Chem. Phys. 10, 6615-6620 (2008)](https://doi.org/10.1039/B810189B) |
| `wb97x_d3` | `hyb_gga_xc_wb97x_d3` | 0.195728, long range 0.804272 more, ω = 0.25 | [Y.-S. Lin, G.-D. Li, S.-P. Mao, and J.-D. Chai, J. Chem. Theory Comput. 9, 263-272 (2013)](https://doi.org/10.1021/ct300715s) |
| `wb97x_v` | `hyb_gga_xc_wb97x_v` | 0.167, long range 0.833 more, ω = 0.3, VV10 b = 6, C = 0.01 | [N. Mardirossian and M. Head-Gordon, Phys. Chem. Chem. Phys. 16, 9904-9924 (2014)](https://doi.org/10.1039/C3CP54374A) |
| `wc04` | `hyb_gga_xc_wc04` | 0.74 | [K. W. Wiitala, T. R. Hoye, and C. J. Cramer, J. Chem. Theory Comput. 2, 1085-1092 (2006)](https://doi.org/10.1021/ct6001016) |
| `whpbe0` | `hyb_gga_xc_whpbe0` | 0.25, long range 0.25 more, ω = 0.2 | [Y. Shao, Y. Mei, D. Sundholm, and V. R. I. Kaila, J. Chem. Theory Comput. 16, 587-600 (2020)](https://doi.org/10.1021/acs.jctc.9b00823) |
| `wp04` | `hyb_gga_xc_wp04` | 0.1189 | [K. W. Wiitala, T. R. Hoye, and C. J. Cramer, J. Chem. Theory Comput. 2, 1085-1092 (2006)](https://doi.org/10.1021/ct6001016) |
| `wr2scan` | `hyb_mgga_x_wr2scan` + `mgga_c_r2scan` | long range 1, ω = 0.3 | [L. Wittmann, H. Neugebauer, S. Grimme, and M. Bursch, J. Chem. Phys. 159, 224103 (2023)](https://doi.org/10.1063/5.0174988) |
| `x1b95` | `hyb_mgga_xc_x1b95` | 0.3 | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 108, 6908 (2004)](https://doi.org/10.1021/jp048147q) |
| `x3lyp` | `hyb_gga_xc_x3lyp` | 0.218 | [X. Xu and W. A. Goddard, Proc. Natl. Acad. Sci. U. S. A. 101, 2673 (2004)](https://doi.org/10.1073/pnas.0308730100) |
| `xb1k` | `hyb_mgga_xc_xb1k` | 0.43 | [Y. Zhao and D. G. Truhlar, J. Phys. Chem. A 108, 6908 (2004)](https://doi.org/10.1021/jp048147q) |

## Functionals of Libxc that are not included

| Group | Functionals | Reason |
| --- | --- | --- |
| Other quantities | Kinetic energy functionals, functionals for one and two dimensions (also `Q1D`, `Q2D`), electron-proton correlation, finite temperature (`KSDT`, `CORRKSDT`, `GDSMFB`) | Not functionals for the electrons of a molecule or solid in the ground state |
| Laplacian of the density | `BR89`, `BJ06`, `TB09`, `RPP09`, `B00`, `B94`, `B98`, `BR3P86`, `MBR`, `MBRXC_BG`, `MBRXH_BG`, `MGGAC` exchange, `SCANL`, `REVSCANL`, `R2SCANL`, `FT98`, `TH`, `JK`, `GP86`, `MK00B`, `CC06`, `LP90`, `ZLP` (meta), `CS`, `GDME`, `RLDA`, `EDMGGA` | excgrid reads the density, its gradient and the kinetic energy density |
| Potentials without an energy | `LB`, `LBM`, `LAMBDA_CH_N`, `LAMBDA_LO_N`, `LAMBDA_OC2_N`, `RAE`, `FD_LB94`, `FD_REVLB94` | No energy, or the number of electrons is needed |
| Yukawa interaction | `LDA_X_YUKAWA`, `SFAT`, `SFAT_PBE`, `CAMY_B3LYP`, `CAMY_BLYP`, `CAMY_PBEH`, `LCY_BLYP`, `LCY_PBE` | The calling program would need exact exchange with exp(−ωr)/r |
| wPBEh exchange hole | `WPBEH`, `HSE03`, `HSE06`, `HSE12`, `HSE12S`, `LC_WPBE` | The parametrisation has a jump at a reduced gradient of 1. The same recipes with the smooth hole of Henderson, Janesko and Scuseria are included: `hjs_pbe` has that of HSE06, and `lc_wpbe_whs` that of LC-ωPBE |
| Attenuated exchange alone | `LDA_X_ERF`, `ITYH`, `ITYH_OPTX`, `ITYH_PBE`, `HJS_*` exchange | Part of the range-separated functionals; as templates `ShortRangeExchange` and `HoleExchange` |
| Same formula, other digits | `P86_FT`, `P86VWN_FT`, `PBE_MOD`, `PBE_GAUSSIAN` exchange, `PW91_MOD`, `TPSS_GAUSSIAN`, `LP96_B`, `HJS_B88_V2`, `BR89_EXPLICIT`, `XALPHA` | Constants rounded differently or a scaled `slater` |
| Another nonlocal correlation | `BEEFVDW`, `VCML_RVV10`, `SCAN_RVV10`, `SCAN_VV10` | Needs vdW-DF2 or rVV10. The semilocal parts are `beefvdw_x`, `vcml_x` and `scan_c` |
| Division by zero | `VWN_3`, `B3LYP3` | For an open shell the formula divides by a difference that is zero at a density of 9·10⁻⁹ |
| Infinite derivative | `GAS22` | The derivative by the gradient is infinite at zero gradient |
| Neural network | `TIH` | |
| Formula not published completely, or the result of Libxc not reproduced from the publication | `ACGGA`, `ACGGAP`, `B88` (meta) correlation, `BKL1`, `BKL2` exchange, `BN05`, `BPCCAC`, `CAM_O3LYP`, `CASE21`, `CCALDA`, `COACH`, `CS1`, `EEL`, `FT97` correlation, `GAPC`, `GAPLOC`, `GG99`, `KGG99`, `GK72`, `GX`, `PBE_GX`, `HAPBE`, `HCTH_A` correlation, `HLTAPW`, `JS18`, `PJS18`, `LC_TMLYP`, `KCIS` and its hybrids, `KTBM_*`, `LAK`, `LM`, `LYPR`, `LC_BLYPR`, `ML1`, `ML2`, `MSCAN`, `OL2`, `PBEPOW`, `PBE_ERF_GWS`, `PMGB06`, `PW_ERF`, `PW_RPA`, `PK09`, `R4SCAN`, `REGTPSS` exchange, `REVSCAN` correlation, `REVTCA`, `RMGGAC`, `RPAF`, `RREGTM`, `SA_TPSS`, `SCAN_E0`, `SG4` correlation, `SREGTM_*`, `TH1` to `TH4`, `TH_FL`, `TH_FC`, `TH_FCO`, `TH_FCFO`, `VT84` (meta), `W20`, `W94`, `ZVPBELOC` | With the publication and values to compare, one of them can be added as the [maintainer guide](maintainer-guide.md#add-a-functional) describes |
