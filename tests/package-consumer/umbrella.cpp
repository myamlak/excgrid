// The umbrella target: APIs from all three components through excgrid::excgrid.

#include <excgrid/d4.hpp>
#include <excgrid/dispersion.hpp>
#include <excgrid/grid.hpp>
#include <excgrid/kernel.hpp>

#include <cstdio>

int main() {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 0.0, 1.8}});

    const auto grid = excgrid::BlockGrid::Create(geometry);

    if (!grid)
    {
        std::printf("grid refused\n");
        return 1;
    }

    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe");

    if (functional == nullptr)
    {
        std::printf("functional not found\n");
        return 1;
    }

    const auto d3 = excgrid::D3Preset("pbe", excgrid::D3Damping::kZero);

    if (!d3)
    {
        std::printf("d3 preset refused\n");
        return 1;
    }

    std::printf("umbrella ok: %zu grid points, pbe resolved, d3 preset %s\n",
                grid->TotalPointCount(), "loaded");
    return 0;
}
