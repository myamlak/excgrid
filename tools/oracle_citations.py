"""Citations for the external comparison oracles used by tools/verify_*.py.

Libxc and PySCF are oracles only, never linked into excgrid.  Their projects ask
that their papers be cited when their values are used; the lines below are printed
by the verification programs so that every log carries the citations.
"""


def print_oracle_citations():
    """Prints the Libxc and PySCF citations and the versions used."""
    try:
        from pyscf import __version__ as pyscf_version
        from pyscf.dft import libxc

        libxc_version = libxc.__version__
    except Exception:  # pragma: no cover - only when an oracle is missing
        pyscf_version = "unknown"
        libxc_version = "unknown"

    years = {"7.1.2": "2026", "7.0.0": "2025"}
    year = years.get(libxc_version)
    release = f" ({year} release, https://gitlab.com/libxc/libxc): "
    if not year:
        release = " (https://gitlab.com/libxc/libxc): "
    print(f"Libxc {libxc_version}{release}"
          "S. Lehtola, C. Steigemann, M. J. T. Oliveira, and M. A. L. Marques, "
          "SoftwareX 7, 1-5 (2018), doi:10.1016/j.softx.2017.11.002; "
          "L. Lehtola and M. A. L. Marques, J. Chem. Phys. 159, 114116 (2023), "
          "doi:10.1063/5.0167763.")
    print(f"PySCF {pyscf_version} (https://pyscf.org/about.html#how-to-cite): "
          "Q. Sun et al., J. Chem. Phys. 165, 102502 (2026), doi:10.1063/5.0337441; "
          "Q. Sun et al., J. Chem. Phys. 153, 024109 (2020), doi:10.1063/5.0006074; "
          "Q. Sun et al., WIREs Comput. Mol. Sci. 8, e1340 (2018), "
          "doi:10.1002/wcms.1340.")
