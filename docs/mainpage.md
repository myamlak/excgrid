# excgrid

Integration grids, exchange-correlation functionals and dispersion corrections for density functional theory.
The [repository](https://github.com/myamlak/excgrid) has the introduction and the guides; these pages describe every class and
function.

- Grids: excgrid::BlockGrid, excgrid::GridParams, excgrid::CreateGridDerivativeProvider
- Functionals: excgrid::ResolveFunctional, excgrid::EvaluateClosedShellArrays, excgrid::EvaluateOpenShellArrays
- Functionals as templates: excgrid::vector::EvaluateClosedShell
- Dispersion: excgrid::D3Evaluate, excgrid::D4Evaluate
- Guaranteed bounds: excgrid::XcPointEvaluationBounds, excgrid::XcRemainderLowerBound
- CUDA: excgrid::cuda::EvaluateClosedShellArrays, excgrid::cuda::ApplyPartition

## References

The formulas and data:

- Slater exchange: J. C. Slater, *A simplification of the Hartree-Fock
  method*, Phys. Rev. 81 (1951) 385.
- VWN correlation (VWN3 = RPA parameters, VWN5 = interpolation V):
  S. H. Vosko, L. Wilk, M. Nusair, *Accurate spin-dependent electron
  liquid correlation energies for local spin density calculations*,
  Can. J. Phys. 58 (1980) 1200.
- PW92 correlation: J. P. Perdew, Y. Wang, *Accurate and simple analytic
  representation of the electron-gas correlation energy*, Phys. Rev. B
  45 (1992) 13244.
- Becke88 exchange: A. D. Becke, *Density-functional exchange-energy
  approximation with correct asymptotic behavior*, Phys. Rev. A 38
  (1988) 3098.
- PW91 exchange/correlation: J. P. Perdew, Y. Wang, *Accurate and simple
  density functional for the electronic exchange energy: Generalized
  gradient approximation*, Phys. Rev. B 33 (1986) 8800; J. P. Perdew, in
  *Electronic Structure of Solids '91*.
- TPSS: J. Tao, J. P. Perdew, V. N. Staroverov, G. E. Scuseria, *Climbing
  the density functional ladder: Nonempirical meta-generalized gradient
  approximation designed for molecules and solids*, Phys. Rev. Lett. 91
  (2003) 146401.
- SCAN: J. Sun, A. Ruzsinszky, J. P. Perdew, *Strongly constrained and
  appropriately normed semilocal density functional*, Phys. Rev. Lett. 115
  (2015) 036402.
- r2SCAN: J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, J. Sun,
  *Accurate and numerically efficient r2SCAN meta-generalized gradient
  approximation*, J. Phys. Chem. Lett. 11 (2020) 8208; correction 11
  (2020) 9248.
- PBE exchange/correlation: J. P. Perdew, K. Burke, M. Ernzerhof,
  *Generalized gradient approximation made simple*, Phys. Rev. Lett. 77
  (1996) 3865.
- revPBE: Y. Zhang, W. Yang, *Comment on "Generalized gradient
  approximation made simple"*, Phys. Rev. Lett. 80 (1998) 890.
- RPBE: B. Hammer, L. B. Hansen, J. K. Norskov, *Improved adsorption
  energetics within density functional theory using revised PBE
  functionals*, Phys. Rev. B 59 (1999) 7413.
- PBEsol: J. P. Perdew et al., *Restoring the density-gradient expansion
  for exchange in solids and surfaces*, Phys. Rev. Lett. 100 (2008)
  136406.
- mPW91: C. Adamo, V. Barone, *Exchange functionals with improved
  long-range behavior and adiabatic connection methods without
  adjustable parameters*, J. Chem. Phys. 108 (1998) 664.
- LYP: C. Lee, W. Yang, R. G. Parr, *Development of the Colle-Salvetti
  correlation-energy formula into a functional of the electron density*,
  Phys. Rev. B 37 (1988) 785.
- P86: J. P. Perdew, *Density-functional approximation for the
  correlation energy of the inhomogeneous electron gas*, Phys. Rev. B 33
  (1986) 8822 (R), with the Perdew-Zunger 1981 LDA piece (Phys. Rev. B
  23, 5048).
- B3LYP: A. D. Becke, J. Chem. Phys. 98 (1993) 5648; P. J. Stephens et
  al., J. Phys. Chem. 98 (1994) 11623.
- CAM-B3LYP: T. Yanai, D. P. Tew, N. C. Handy, *A new hybrid
  exchange-correlation functional using the Coulomb-attenuating method
  (CAM-B3LYP)*, Chem. Phys. Lett. 393 (2004) 51.
- Short-range Becke88 exchange: H. Iikura, T. Tsuneda, S. Yanai,
  K. Hirao, *A long-range correction scheme for generalized-gradient-approximation
  exchange functionals*, J. Chem. Phys. 115 (2001) 3540; Y. Tawada,
  T. Tsuneda, S. Yanai, T. Yanai, K. Hirao, *A long-range-corrected
  time-dependent density functional theory*, J. Chem. Phys. 120 (2004)
  8425.
- PBE0: C. Adamo, V. Barone, J. Chem. Phys. 110 (1999) 6158.
- Radial quadrature: C. W. Murray, N. C. Handy, G. J. Laming, Mol. Phys.
  78 (1993) 997.
- Lebedev-Laikov quadrature: V. I. Lebedev, V. I. Laikov, Dokl. Math. 59
  (1999) 477.
- Becke partition: A. D. Becke, J. Chem. Phys. 88 (1988) 2547, with the
  SSF step (Stratmann, Scuseria, Frisch, Chem. Phys. Lett. 257 (1996)
  213) and Bragg-Slater radii (J. Chem. Phys. 41 (1964) 3199).
- D3 dispersion: S. Grimme, J. Antony, S. Ehrlich, H. Krieg, *A consistent
  and accurate ab initio parametrization of density functional dispersion
  correction (DFT-D) for the 94 elements H-Pu*, J. Chem. Phys. 132 (2010)
  154104.
- Radii of the partition: O. Treutler, R. Ahlrichs, *Efficient molecular numerical integration schemes*, J. Chem. Phys. 102
  (1995) 346.
- D3(BJ) damping: S. Grimme, S. Ehrlich, L. Goerigk, J. Comput. Chem. 32 (2011) 1456.
- D4 dispersion: E. Caldeweyher et al., *A generally applicable atomic-charge dependent London dispersion correction*,
  J. Chem. Phys. 150 (2019) 154122.
