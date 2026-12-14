// A measurement driver: time the excgrid analytic D4 Hessian against central
// finite differences of its analytic gradient, in-process, at one geometry.
//
// Usage: hessian_timing <method> <charge> <reps> <three-body 0|1> [fd_reps]
//                       < geometry.xyz
//
// The geometry is one "Z x y z" line per atom, in Bohr.  The analytic Hessian
// is evaluated once as a warm-up (not timed), then <reps> times; the median is
// reported.  The finite-difference Hessian is built from 6N gradient calls at
// two central steps, timed over <fd_reps> passes (default <reps>) and reported
// as the median; the FD route repeats only where the size makes it affordable.
// This driver is not part of the excgrid library; it exists to produce
// measurements/hessian_timing.json.

#include "excgrid/d4.hpp"
#include "excgrid/geometry.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

double median(std::vector<double> values) {
    std::sort(values.begin(), values.end());
    const std::size_t n = values.size();
    return n % 2 == 1 ? values[n / 2] : 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 5 && argc != 6) {
        std::fprintf(stderr, "usage: %s <method> <charge> <reps> <three-body> [fd_reps]\n",
                     argv[0]);
        return 2;
    }
    const std::string method = argv[1];
    const double charge = std::atof(argv[2]);
    const int reps = std::atoi(argv[3]);
    const bool threeBody = std::atoi(argv[4]) != 0;
    const int fdReps = argc == 6 ? std::atoi(argv[5]) : reps;
    if (reps < 1 || fdReps < 1) {
        std::fprintf(stderr, "reps and fd_reps must be positive\n");
        return 2;
    }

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
    const std::size_t n = geometry.atoms.size();

    const auto parameters = excgrid::D4Preset(method);
    if (!parameters) {
        std::fprintf(stderr, "unknown method %s\n", method.c_str());
        return 2;
    }
    excgrid::D4Request hessianRequest;
    hessianRequest.derivativeOrder = 2;
    hessianRequest.threeBody = threeBody;
    hessianRequest.totalCharge = charge;

    const auto warm = excgrid::D4Evaluate(geometry, *parameters, hessianRequest);
    if (!warm) {
        std::fprintf(stderr, "evaluation failed\n");
        return 1;
    }

    std::vector<double> analyticTimes;
    analyticTimes.reserve(static_cast<std::size_t>(reps));
    for (int r = 0; r < reps; ++r) {
        const auto t0 = Clock::now();
        const auto result = excgrid::D4Evaluate(geometry, *parameters, hessianRequest);
        const auto t1 = Clock::now();
        if (!result) {
            std::fprintf(stderr, "evaluation failed\n");
            return 1;
        }
        analyticTimes.push_back(std::chrono::duration<double>(t1 - t0).count());
    }
    const double tAnalytic = median(analyticTimes);

    excgrid::D4Request gradientRequest = hessianRequest;
    gradientRequest.derivativeOrder = 1;
    const std::size_t m = 3 * n;
    const double steps[2] = {1e-3, 5e-4};
    double fdTimes[2] = {0.0, 0.0};
    double fdNoise[2] = {0.0, 0.0};
    for (int s = 0; s < 2; ++s) {
        const double h = steps[s];
        std::vector<double> passTimes;
        passTimes.reserve(static_cast<std::size_t>(fdReps));
        std::vector<double> fdHessian(m * m, 0.0);
        for (int pass = 0; pass < fdReps; ++pass) {
            const auto t0 = Clock::now();
            for (std::size_t i = 0; i < m; ++i) {
                const std::size_t atom = i / 3;
                const std::size_t axis = i % 3;
                const double original = geometry.atoms[atom].position[axis];
                geometry.atoms[atom].position[axis] = original + h;
                const auto plus = excgrid::D4Evaluate(geometry, *parameters, gradientRequest);
                geometry.atoms[atom].position[axis] = original - h;
                const auto minus = excgrid::D4Evaluate(geometry, *parameters, gradientRequest);
                geometry.atoms[atom].position[axis] = original;
                if (!plus || !minus) {
                    std::fprintf(stderr, "gradient evaluation failed\n");
                    return 1;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    for (std::size_t d = 0; d < 3; ++d) {
                        fdHessian[i * m + (k * 3 + d)] =
                            (plus->gradient[k][d] - minus->gradient[k][d]) / (2.0 * h);
                    }
                }
            }
            const auto t1 = Clock::now();
            passTimes.push_back(std::chrono::duration<double>(t1 - t0).count());
        }
        fdTimes[s] = median(passTimes);
        for (std::size_t k = 0; k < m * m; ++k) {
            fdNoise[s] = std::max(fdNoise[s], std::abs(fdHessian[k] - warm->hessian[k]));
        }
    }

    std::printf("{\"energy\": %.17g", warm->energy);
    std::printf(", \"n_atoms\": %zu", n);
    std::printf(", \"reps\": %d, \"fd_reps\": %d", reps, fdReps);
    std::printf(", \"t_analytic_median_s\": %.9g", tAnalytic);
    std::printf(", \"t_analytic_runs_s\": [");
    for (std::size_t i = 0; i < analyticTimes.size(); ++i) {
        std::printf("%s%.9g", i != 0 ? ", " : "", analyticTimes[i]);
    }
    std::printf("]");
    for (int s = 0; s < 2; ++s) {
        std::printf(", \"fd_step_%g\": {\"t_s\": %.9g, \"max_abs_noise\": %.9g, "
                    "\"ratio_to_analytic\": %.9g}",
                    steps[s], fdTimes[s], fdNoise[s], fdTimes[s] / tAnalytic);
    }
    std::printf("}\n");
    return 0;
}
