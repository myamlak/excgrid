// A measurement driver: evaluate the excgrid D4 energy, gradient and Hessian at
// one geometry and print the result as JSON.
//
// Usage: d4_probe <method-key> <total-charge> <derivative-order> <three-body 0|1>
//                 < geometry.xyz
//
// The geometry is one "Z x y z" line per atom, in Bohr.  The point is to feed
// the analytic Hessian to the frequency measurement; it is not part of the
// excgrid library.

#include "excgrid/d4.hpp"
#include "excgrid/geometry.hpp"

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 5) {
        std::fprintf(stderr, "usage: %s <method> <charge> <order> <three-body>\n", argv[0]);
        return 2;
    }
    const std::string method = argv[1];
    const double charge = std::atof(argv[2]);
    const int order = std::atoi(argv[3]);
    const bool threeBody = std::atoi(argv[4]) != 0;

    excgrid::Geometry geometry;
    int z = 0;
    double x = 0.0, y = 0.0, zc = 0.0;
    while (std::cin >> z >> x >> y >> zc) {
        geometry.atoms.push_back({z, {x, y, zc}});
    }
    if (geometry.atoms.empty()) {
        std::fprintf(stderr, "empty geometry\n");
        return 2;
    }

    const auto parameters = excgrid::D4Preset(method);
    if (!parameters) {
        std::fprintf(stderr, "unknown method %s\n", method.c_str());
        return 2;
    }
    excgrid::D4Request request;
    request.derivativeOrder = order;
    request.threeBody = threeBody;
    request.totalCharge = charge;
    const auto result = excgrid::D4Evaluate(geometry, *parameters, request);
    if (!result) {
        std::fprintf(stderr, "evaluation failed\n");
        return 1;
    }

    std::printf("{\"energy\": %.17g, \"twoBody\": %.17g, \"threeBody\": %.17g", result->energy,
                result->twoBodyEnergy, result->threeBodyEnergy);
    std::printf(", \"gradient\": [");
    for (std::size_t i = 0; i < result->gradient.size(); ++i) {
        if (i != 0) std::printf(", ");
        std::printf("[%.17g, %.17g, %.17g]", result->gradient[i][0], result->gradient[i][1],
                    result->gradient[i][2]);
    }
    std::printf("], \"hessian\": [");
    for (std::size_t i = 0; i < result->hessian.size(); ++i) {
        if (i != 0) std::printf(", ");
        std::printf("%.17g", result->hessian[i]);
    }
    std::printf("], \"charges\": [");
    for (std::size_t i = 0; i < result->charges.size(); ++i) {
        if (i != 0) std::printf(", ");
        std::printf("%.17g", result->charges[i]);
    }
    std::printf("], \"cn\": [");
    for (std::size_t i = 0; i < result->coordinationNumbers.size(); ++i) {
        if (i != 0) std::printf(", ");
        std::printf("%.17g", result->coordinationNumbers[i]);
    }
    std::printf("]}\n");
    return 0;
}
