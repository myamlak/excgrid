// The grid component alone: construct a radial quadrature and a molecular grid.

#include <excgrid/grid.hpp>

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

    std::printf("grid ok: %zu radial points, %zu grid points, %zu blocks\n", radial->Size(),
                grid->TotalPointCount(), grid->BlockCount());
    return grid->TotalPointCount() > 0 ? 0 : 1;
}
