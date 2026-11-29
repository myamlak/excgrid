// The X-T8 dispersion scale record: counted work and memory for a 1000-atom
// gradient and a 300-atom Hessian.  Counted, not timed; the triple count
// follows the evaluation's own three-pair 40 Bohr cutoff.

#include "excgrid/geometry.hpp"
#include "excgrid/internal/d4_scale.hpp"

#include <cstddef>
#include <cstdio>

namespace {

excgrid::Geometry Lattice(std::size_t nx, std::size_t ny, std::size_t nz, double spacing) {
    excgrid::Geometry geometry;
    const double cx = 0.5 * static_cast<double>(nx - 1) * spacing;
    const double cy = 0.5 * static_cast<double>(ny - 1) * spacing;
    const double cz = 0.5 * static_cast<double>(nz - 1) * spacing;

    for (std::size_t i = 0; i < nx; ++i)
    {
        for (std::size_t j = 0; j < ny; ++j)
        {
            for (std::size_t k = 0; k < nz; ++k)
            {
                geometry.atoms.push_back(
                    {18, {static_cast<double>(i) * spacing - cx,
                          static_cast<double>(j) * spacing - cy,
                          static_cast<double>(k) * spacing - cz}});
            }
        }
    }

    return geometry;
}

void Row(const char* label, const excgrid::Geometry& geometry, int derivativeOrder) {
    const excgrid::internal::D4CountedScale scale =
        excgrid::internal::CountD4Scale(geometry, derivativeOrder);

    std::printf("%-18s %6zu %12zu %14zu %6zu %8zu %9zu %14zu %12zu %12zu %12zu %12zu\n", label,
                scale.atoms, scale.pairs, scale.countedTriples, scale.chargeSystemRows,
                scale.factorisations, scale.triangularSolves, scale.factorMultiplies,
                scale.coreBytes, scale.tripleScratchBytes, scale.resultBytes, scale.peakBytes);
}

} // namespace

int main() {
    std::printf("excgrid dispersion scale record (counted work, not timing)\n");
    std::printf("%-18s %6s %12s %14s %6s %8s %9s %14s %12s %12s %12s %12s\n", "geometry", "atoms",
                "pairs", "triples", "rows", "factors", "solves", "multiplies", "coreB",
                "scratchB", "resultB", "peakB");

    // A liquid-argon-like simple cubic lattice: spacing 3.62 Bohr.
    Row("argon1000-gradient", Lattice(10, 10, 10, 3.62), 1);
    Row("argon300-hessian", Lattice(6, 10, 5, 3.62), 2);
}
