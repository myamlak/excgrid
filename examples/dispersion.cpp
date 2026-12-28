// The D4 dispersion energy and gradient of a water molecule for PBE.
#include <cstdio>
#include <excgrid/d4.hpp>

int main() {
    excgrid::Geometry water;
    water.atoms = {
        {8, {0.0, 0.0, 0.0}},
        {1, {0.0, 1.4309, 1.1078}},
        {1, {0.0, -1.4309, 1.1078}},
    };

    const auto parameters = excgrid::D4Preset("pbe");

    if (!parameters)
    {
        return 1;
    }

    excgrid::D4Request request;
    request.derivativeOrder = 1; // 0: energy, 1: and gradient, 2: and Hessian

    const auto result = excgrid::D4Evaluate(water, *parameters, request);

    if (!result)
    {
        return 1;
    }

    std::printf("E = %.10f hartree\n", result->energy);

    for (const auto& [x, y, z] : result->gradient)
    {
        std::printf("%14.10f %14.10f %14.10f\n", x, y, z);
    }
}
