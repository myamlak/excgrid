// The X-T8 dispersion scale record: counted work and memory for a 1000-atom
// gradient and a 300-atom Hessian.  Counted, not timed; the triple count
// follows the evaluation's own three-pair 40 Bohr cutoff, and the Hessian row
// also reports the triple stream's observed passes and peak live records (the
// stream materialises one record at a time).

#include "excgrid/d4.hpp"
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

    // The stream run is an evaluation, not a count; it is reported for the
    // Hessian row (the X-T8 record's subject) and not for the 1000-atom one.
    if (derivativeOrder >= 2)
    {
        const auto parameters = excgrid::D4Preset("pbe");

        if (parameters.has_value())
        {
            const excgrid::internal::D4TripleStream stream =
                excgrid::internal::CountD4TripleStream(geometry, *parameters, 0.0);
            std::printf(
                "%-18s %6zu %12zu %14zu %6zu %8zu %9zu %14zu %12zu %12zu %12zu %12zu %8zu %8zu\n",
                label, scale.atoms, scale.pairs, scale.countedTriples, scale.chargeSystemRows,
                scale.factorisations, scale.triangularSolves, scale.factorMultiplies,
                scale.coreBytes, scale.tripleScratchBytes, scale.resultBytes, scale.peakBytes,
                stream.passes, stream.peakLiveRecords);
            return;
        }
    }

    std::printf("%-18s %6zu %12zu %14zu %6zu %8zu %9zu %14zu %12zu %12zu %12zu %12zu %8s %8s\n",
                label, scale.atoms, scale.pairs, scale.countedTriples, scale.chargeSystemRows,
                scale.factorisations, scale.triangularSolves, scale.factorMultiplies,
                scale.coreBytes, scale.tripleScratchBytes, scale.resultBytes, scale.peakBytes, "-",
                "-");
}

} // namespace

int main() {
    std::printf("excgrid dispersion scale record (counted work, not timing)\n");
    std::printf("%-18s %6s %12s %14s %6s %8s %9s %14s %12s %12s %12s %12s %8s %8s\n", "geometry",
                "atoms", "pairs", "triples", "rows", "factors", "solves", "multiplies", "coreB",
                "scratchB", "resultB", "peakB", "passes", "peakLive");

    // A liquid-argon-like simple cubic lattice: spacing 3.62 Bohr.
    Row("argon1000-gradient", Lattice(10, 10, 10, 3.62), 1);
    Row("argon300-hessian", Lattice(6, 10, 5, 3.62), 2);
}
