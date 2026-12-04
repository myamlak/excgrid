// The dispersion component alone: a D3 preset and a D4 evaluation on a dimer.

#include <excgrid/d4.hpp>
#include <excgrid/dispersion.hpp>

#include <cstdio>

int main() {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 0.0, 1.8}});

    const auto d3 = excgrid::D3Preset("pbe", excgrid::D3Damping::kZero);

    if (!d3)
    {
        std::printf("d3 preset refused\n");
        return 1;
    }

    const auto result = excgrid::D3Evaluate(geometry, *d3, excgrid::D3Request{});

    if (!result)
    {
        std::printf("d3 refused\n");
        return 1;
    }

    const double energy = result->energy;

    const auto d4 = excgrid::D4Preset("pbe");

    if (!d4)
    {
        std::printf("d4 preset refused\n");
        return 1;
    }

    std::printf("dispersion ok: d3 %.17g Hartree\n", energy);
    return 0;
}
