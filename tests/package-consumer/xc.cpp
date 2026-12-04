// The xc component alone: resolve a functional and evaluate one point.

#include <excgrid/kernel.hpp>

#include <cstdio>

int main() {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("slater");

    if (functional == nullptr)
    {
        std::printf("functional not found\n");
        return 1;
    }

    excgrid::PointInputs inputs;
    inputs.Set(excgrid::Component::RhoA, 0.31);
    inputs.Set(excgrid::Component::RhoB, 0.31);

    excgrid::PointResult result;
    const excgrid::KernelStatus status = functional->EvaluatePoint(inputs, result);

    if (status != excgrid::KernelStatus::kOk)
    {
        std::printf("evaluation refused\n");
        return 1;
    }

    std::printf("xc ok: exc %.17g (%zu functionals)\n", result.exc,
                excgrid::FunctionalNames().size());
    return result.exc < 0.0 ? 0 : 1;
}
