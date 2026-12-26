// The grid component alone: construct a radial quadrature and a molecular grid.

#include <excgrid/grid.hpp>
#include <excgrid/grid_derivatives.hpp>

#include <cstdio>

int main() {
    const auto radial = excgrid::RadialGrid::Create(10, 0.5);

    if (!radial)
    {
        std::printf("radial grid refused\n");
        return 1;
    }

    excgrid::Geometry geometry;
    geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 0.0, 1.8}});

    const auto grid = excgrid::BlockGrid::Create(geometry);

    if (!grid)
    {
        std::printf("grid refused\n");
        return 1;
    }

    const auto provider =
        excgrid::CreateGridDerivativeProvider(geometry, excgrid::GridParams{},
                                              excgrid::DerivativeOrder::kFirst);
    if (!provider || grid->Blocks().empty())
    {
        std::printf("derivative provider refused\n");
        return 1;
    }
    excgrid::BlockSparseWeightDerivatives sparse;
    const auto status = (*provider)->EvaluateSparseWeights(
        grid->Blocks().front(), 3U * geometry.atoms.size(), sparse);
    if (status != excgrid::DerivativeStatus::kOk ||
        sparse.pointOffsets.size() != grid->Blocks().front().pointCount + 1U ||
        sparse.values.size() != 3U * sparse.atomIndices.size())
    {
        std::printf("sparse weight derivatives refused\n");
        return 1;
    }

    std::printf("grid ok: %zu radial points, %zu grid points, %zu blocks, %zu sparse entries\n",
                radial->Size(), grid->TotalPointCount(), grid->BlockCount(),
                sparse.atomIndices.size());
    return grid->TotalPointCount() > 0 ? 0 : 1;
}
