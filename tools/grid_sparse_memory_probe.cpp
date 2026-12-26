// Peak-memory probe for dense versus sparse block-local weight derivatives.
//
// Usage:
//   excgrid-grid-sparse-memory <dense|sparse> [atomCount radialPoints angularPoints]
//
// Builds a jittered hydrogen chain and walks its blocks once.  Dense mode
// allocates one global pointCount x 3N weight-derivative array (the layout the
// dense BlockDerivatives consumer needs); sparse mode reuses the per-block
// BlockSparseWeightDerivatives output.  Run each mode under an external peak
// memory reporter to compare process peak RSS.

#include "excgrid/grid.hpp"
#include "excgrid/grid_derivatives.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <span>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc < 2)
    {
        std::fprintf(stderr,
                     "usage: excgrid-grid-sparse-memory <dense|sparse> "
                     "[atomCount radialPoints angularPoints]\n");
        return 2;
    }
    const std::string mode = argv[1];
    if (mode != "dense" && mode != "sparse")
    {
        std::fprintf(stderr, "mode must be dense or sparse\n");
        return 2;
    }
    const std::size_t atomCount =
        argc > 2 ? static_cast<std::size_t>(std::atoi(argv[2])) : 128U;
    const std::size_t radialPoints =
        argc > 3 ? static_cast<std::size_t>(std::atoi(argv[3])) : 4U;
    const std::size_t angularPoints =
        argc > 4 ? static_cast<std::size_t>(std::atoi(argv[4])) : 6U;

    excgrid::Geometry geometry;
    for (std::size_t index = 0; index < atomCount; ++index)
    {
        const double jitter = 0.013 * static_cast<double>(index % 7U) - 0.05;
        geometry.atoms.push_back(
            {1, {2.4 * static_cast<double>(index), jitter, -0.5 * jitter}});
    }

    excgrid::GridParams params;
    params.radialPoints = radialPoints;
    params.angularPoints = angularPoints;
    params.alpha = 0.05;
    params.trimWeight = 0.0;
    params.blockTarget = 128;

    const auto grid = excgrid::BlockGrid::Create(geometry, params);
    if (!grid)
    {
        std::fprintf(stderr, "grid build failed\n");
        return 1;
    }
    const auto provider = excgrid::CreateGridDerivativeProvider(
        geometry, params, excgrid::DerivativeOrder::kFirst);
    if (!provider)
    {
        std::fprintf(stderr, "provider build failed\n");
        return 1;
    }

    const std::size_t width = 3U * geometry.atoms.size();
    std::size_t totalPoints = 0;
    for (const excgrid::Block& block : grid->Blocks())
    {
        totalPoints += block.pointCount;
    }

    double checksum = 0.0;
    std::size_t sparseEntries = 0;
    std::size_t denseValues = 0;
    std::vector<double> dense;
    excgrid::BlockSparseWeightDerivatives sparse;
    excgrid::DerivativeRequest request;
    request.parts = excgrid::DerivativePart::kWeights;
    request.order = excgrid::DerivativeOrder::kFirst;
    request.nuclearCoordinateCount = width;

    if (mode == "dense")
    {
        dense.assign(totalPoints * width, 0.0);
        denseValues = dense.size();
        std::size_t pointOffset = 0;
        for (const excgrid::Block& block : grid->Blocks())
        {
            excgrid::BlockDerivatives view;
            view.weightFirst = std::span<double>(dense.data() + pointOffset * width,
                                                 block.pointCount * width);
            view.atomIndex = block.atomIndex;
            if ((*provider)->Evaluate(block, request, view) !=
                excgrid::DerivativeStatus::kOk)
            {
                std::fprintf(stderr, "dense evaluation failed\n");
                return 1;
            }
            for (std::size_t p = 0; p < block.pointCount; ++p)
            {
                for (std::size_t q = 0; q < width; ++q)
                {
                    checksum += dense[(pointOffset + p) * width + q];
                }
            }
            pointOffset += block.pointCount;
        }
    } else
    {
        for (const excgrid::Block& block : grid->Blocks())
        {
            if ((*provider)->EvaluateSparseWeights(block, width, sparse) !=
                excgrid::DerivativeStatus::kOk)
            {
                std::fprintf(stderr, "sparse evaluation failed\n");
                return 1;
            }
            if (sparse.pointOffsets.size() != block.pointCount + 1U ||
                sparse.pointOffsets.back() != sparse.atomIndices.size() ||
                sparse.values.size() != 3U * sparse.atomIndices.size())
            {
                std::fprintf(stderr, "malformed sparse output\n");
                return 1;
            }
            sparseEntries += sparse.atomIndices.size();
            for (const double value : sparse.values)
            {
                checksum += value;
            }
        }
        denseValues = totalPoints * width;
    }

    std::printf("mode=%s atoms=%zu points=%zu width=%zu dense_values=%zu "
                "sparse_entries=%zu checksum=%.17g\n",
                mode.c_str(), atomCount, totalPoints, width, denseValues,
                sparseEntries, checksum);
    return 0;
}
