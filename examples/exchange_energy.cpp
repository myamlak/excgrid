// The exchange energy of the hydrogen atom in the local density approximation:
// build a grid, evaluate a functional at its points, sum.
#include <cmath>
#include <cstdio>
#include <excgrid/grid.hpp>
#include <excgrid/kernel.hpp>
#include <numbers>

int main() {
    using excgrid::Component;

    excgrid::Geometry geometry;
    geometry.atoms = {{1, {0.0, 0.0, 0.0}}}; // atomic number, position in bohr

    const auto grid = excgrid::BlockGrid::Create(geometry);
    const auto functional = excgrid::ResolveFunctional("slater", {});

    if (!grid || !functional)
    {
        return 1;
    }

    double energy = 0.0;

    for (const excgrid::Block& block : grid->Blocks())
    {
        for (std::size_t i = 0; i < block.pointCount; ++i)
        {
            const auto [x, y, z] = block.points[i];
            const double density = std::exp(-2.0 * std::hypot(x, y, z)) / std::numbers::pi;

            excgrid::PointInputs inputs;
            inputs.Set(Component::RhoA, 0.5 * density); // spin up
            inputs.Set(Component::RhoB, 0.5 * density); // spin down

            excgrid::PointResult result;

            if ((*functional)->EvaluatePointChecked(inputs, result) != excgrid::KernelStatus::kOk)
            {
                return 1;
            }

            energy += block.weights[i] * result.exc;
        }
    }

    std::printf("E_x = %.6f hartree\n", energy); // -0.212742
}
