// The block-batched SoA benchmark: the batch route against a per-point loop
// through the point API, at the plan's sizes, packing included.  Each walk
// packs the same point values into the route it measures (SoA arrays for the
// batch, PointInputs for the point route) and consumes every output, so the
// medians cover the full block walk.  The acceptance is "not slower": a ratio
// at or above one means the batch side matched or beat the point side.

#include "excgrid/kernel.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <string_view>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

struct Point {
    double rhoA;
    double rhoB;
    double sigmaAa;
    double sigmaAb;
    double sigmaBb;
};

std::vector<Point> Points(std::size_t count) {
    std::vector<Point> points(count);

    for (std::size_t i = 0; i < count; ++i)
    {
        const double t = static_cast<double>(i % 64) / 63.0;
        points[i] = {0.05 + 0.95 * t, 0.04 + 0.90 * t, 0.01 + 0.5 * t,
                     0.005 + 0.25 * t, 0.02 + 0.4 * t};
    }

    return points;
}

double Median(std::vector<double>& samples) {
    std::sort(samples.begin(), samples.end());
    return samples[samples.size() / 2];
}

// One walk of the batch route: pack the points into SoA arrays, evaluate, and
// consume every output.
double BatchWalk(const excgrid::XcFunctional& functional, const std::vector<Point>& points) {
    const std::size_t count = points.size();
    std::vector<double> rhoA(count);
    std::vector<double> rhoB(count);
    std::vector<double> sigmaAa(count);
    std::vector<double> sigmaAb(count);
    std::vector<double> sigmaBb(count);
    std::vector<double> tauA(count, 0.0);
    std::vector<double> tauB(count, 0.0);
    std::vector<double> exc(count);
    std::vector<double> vrhoA(count);
    std::vector<double> vrhoB(count);
    std::vector<double> vsigmaAa(count);
    std::vector<double> vsigmaAb(count);
    std::vector<double> vsigmaBb(count);
    std::vector<double> vtauA(count);
    std::vector<double> vtauB(count);
    std::vector<excgrid::KernelStatus> status(count);

    for (std::size_t i = 0; i < count; ++i)
    {
        rhoA[i] = points[i].rhoA;
        rhoB[i] = points[i].rhoB;
        sigmaAa[i] = points[i].sigmaAa;
        sigmaAb[i] = points[i].sigmaAb;
        sigmaBb[i] = points[i].sigmaBb;
    }

    excgrid::BatchPointInputs inputs{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB,
                                     functional.RequiredMask()};
    excgrid::BatchPointOutputs outputs{exc, vrhoA, vrhoB, vsigmaAa, vsigmaAb, vsigmaBb, vtauA,
                                       vtauB, status};

    const Clock::time_point start = Clock::now();
    (void)functional.EvaluateBatch(inputs, outputs);
    const Clock::time_point end = Clock::now();

    double sink = 0.0;

    for (std::size_t i = 0; i < count; ++i)
    {
        sink += exc[i] + vrhoA[i] + vrhoB[i] + vsigmaAa[i] + vsigmaAb[i] + vsigmaBb[i];
    }

    if (sink == 0.0)
    {
        std::printf(" ");
    }

    return std::chrono::duration<double, std::nano>(end - start).count() /
           static_cast<double>(count);
}

// One walk of the point route: pack each point into PointInputs, evaluate, and
// consume every output.
double PointWalk(const excgrid::XcFunctional& functional, const std::vector<Point>& points) {
    double sink = 0.0;

    const Clock::time_point start = Clock::now();

    for (const Point& point : points)
    {
        excgrid::PointInputs inputs;
        inputs.Set(excgrid::Component::RhoA, point.rhoA);
        inputs.Set(excgrid::Component::RhoB, point.rhoB);
        inputs.Set(excgrid::Component::SigmaAa, point.sigmaAa);
        inputs.Set(excgrid::Component::SigmaAb, point.sigmaAb);
        inputs.Set(excgrid::Component::SigmaBb, point.sigmaBb);

        excgrid::PointResult result;
        (void)functional.EvaluatePoint(inputs, result);
        sink += result.exc;
    }

    const Clock::time_point end = Clock::now();

    if (sink == 0.0)
    {
        std::printf(" ");
    }

    return std::chrono::duration<double, std::nano>(end - start).count() /
           static_cast<double>(points.size());
}

} // namespace

int main() {
    std::printf("excgrid block-batch benchmark (medians per point, packing included)\n");
    std::printf("%-8s %6s %14s %14s %8s\n", "route", "points", "batch ns/pt", "point ns/pt",
                "ratio");

    for (const std::string_view name : {"slater", "pbe_x", "pbe"})
    {
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);

        if (functional == nullptr)
        {
            return 1;
        }

        for (const std::size_t count : {std::size_t{1}, std::size_t{4}, std::size_t{16},
                                        std::size_t{64}, std::size_t{256}, std::size_t{1024}})
        {
            const std::vector<Point> points = Points(count);
            std::vector<double> batchSamples;
            std::vector<double> pointSamples;

            // Warm-up, then enough walks for a stable median.
            (void)BatchWalk(*functional, points);
            (void)PointWalk(*functional, points);

            constexpr std::size_t kWalkBudget = 200;
            const double batchOne = BatchWalk(*functional, points);
            const double pointOne = PointWalk(*functional, points);
            const std::size_t walks =
                std::clamp<std::size_t>(static_cast<std::size_t>(5.0e7 / std::max(
                                            batchOne + pointOne, 1.0)),
                                        7, kWalkBudget);

            for (std::size_t walk = 0; walk < walks; ++walk)
            {
                batchSamples.push_back(BatchWalk(*functional, points));
                pointSamples.push_back(PointWalk(*functional, points));
            }

            const double batch = Median(batchSamples);
            const double point = Median(pointSamples);
            std::printf("%-8s %6zu %14.2f %14.2f %8.2f\n", std::string(name).c_str(), count,
                        batch, point, point / batch);
        }
    }

    return 0;
}
