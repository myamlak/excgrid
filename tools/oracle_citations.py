"""Citations for the external comparison oracles used by tools/verify_*.py.

Libxc and PySCF are oracles only, never linked into excgrid. Their projects ask
that their papers and the Libxc software release be cited when their values are
used; the lines below are printed by the verification programs so that every log
carries the citations.
"""

#: Release years from the Libxc GitLab releases.
_LIBXC_RELEASE_YEARS = {
    "7.0.0": "2024",
    "7.1.0": "2026",
    "7.1.1": "2026",
    "7.1.2": "2026",
    "7.2.0": "2026",
    "7.2.1": "2026",
    "7.2.2": "2026",
}


def libxc_release_year(version):
    """Returns the release year of a Libxc version, or None if not known."""
    return _LIBXC_RELEASE_YEARS.get(version)


def print_oracle_citations():
    """Prints the Libxc and PySCF citations and the versions used."""
    try:
        from pyscf import __version__ as pyscf_version
        from pyscf.dft import libxc

        libxc_version = libxc.__version__
    except Exception:  # pragma: no cover - only when an oracle is missing
        pyscf_version = "unknown"
        libxc_version = "unknown"

    year = libxc_release_year(libxc_version)
    release = f"{libxc_version} ({year})" if year else libxc_version
    print(f"Libxc {release}: "
          "S. Lehtola, C. Steigemann, M. J. T. Oliveira, and M. A. L. Marques, "
          "SoftwareX 7, 1-5 (2018), doi:10.1016/j.softx.2017.11.002; "
          "L. Lehtola and M. A. L. Marques, J. Chem. Phys. 159, 114116 (2023), "
          "doi:10.1063/5.0167763; "
          "S. Lehtola, M. A. L. Marques, M. J. T. Oliveira, X. Andrade, D. Strubbe, et al., "
          "Libxc: a library of exchange, correlation, and kinetic-energy functionals for "
          f"density-functional theory, version {release}, https://gitlab.com/libxc/libxc.")
    print(f"PySCF {pyscf_version} (https://pyscf.org/about.html#how-to-cite): "
          "Q. Sun et al., J. Chem. Phys. 165, 102502 (2026), doi:10.1063/5.0337441; "
          "Q. Sun et al., J. Chem. Phys. 153, 024109 (2020), doi:10.1063/5.0006074; "
          "Q. Sun et al., WIREs Comput. Mol. Sci. 8, e1340 (2018), "
          "doi:10.1002/wcms.1340.")
