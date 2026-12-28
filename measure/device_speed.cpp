// Measures the functionals and the grid weights on a GPU. See docs/measuring.md.

#include "common_names.hpp"
#include "device_array.hpp"
#include "excgrid/cuda/arrays.hpp"
#include "excgrid/cuda/grid.hpp"
#include "random_points.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using excgrid::device::DeviceArray;

constexpr std::size_t kPoints = std::size_t{1} << 19;

void Require(bool isGood, const char* what) {
    if (!isGood)
    {
        std::fprintf(stderr, "failed: %s\n", what);
        std::exit(1);
    }
}

template <class Call> double ShortestTime(Call&& call) {
    double shortest = std::numeric_limits<double>::infinity();

    for (int i = 0; i < 6; ++i)
    {
        const auto start = Clock::now();
        call();
        Require(cudaDeviceSynchronize() == cudaSuccess, "CUDA");
        shortest = std::min(shortest, std::chrono::duration<double>(Clock::now() - start).count());
    }

    return shortest;
}

} // namespace

int main(int argc, char** argv) {
    Require(excgrid::device::HasDevice(), "no CUDA device");
    const auto points = excgrid::measure::MakeRandomPoints(kPoints, true);
    std::vector<DeviceArray<double>> inputs(points.columns.size());
    std::vector<const double*> addresses;

    for (std::size_t q = 0; q < inputs.size(); ++q)
    {
        Require(inputs[q].Upload(points.columns[q].data(), kPoints), "device memory");
        addresses.push_back(inputs[q].Data());
    }

    std::puts("Nanoseconds per point, open shell, arrays on the device\n");
    std::puts("| functional      | first   | second  |\n| ---             | ---     | ---     |");

    // Without arguments the common functionals.
    const auto common = excgrid::measure::CommonNames();
    std::vector<std::string_view> names(argv + 1, argv + argc);

    if (names.empty())
    {
        names.assign(common.begin(), common.end());
    }

    for (const std::string_view name : names)
    {
        const auto& functional =
            *excgrid::ResolveFunctional(name, excgrid::measure::kFullSupport).value();
        const std::size_t quantities = functional.RequiredMask().ActiveCount();
        std::printf("| %-15s |", std::string(name).c_str());

        for (int order = 1; order <= 2; ++order)
        {
            std::vector<DeviceArray<double>> results(excgrid::ArrayColumnCount(quantities, order));
            std::vector<double*> columns;

            for (auto& result : results)
            {
                Require(result.Allocate(kPoints), "device memory");
                columns.push_back(result.Data());
            }

            const double seconds = ShortestTime([&] {
                Require(excgrid::cuda::EvaluateOpenShellArrays(
                            functional, {addresses.data(), quantities}, columns, kPoints, order) ==
                            excgrid::xc::XcStatus::kSuccess,
                        "evaluation");
            });
            std::printf(" %7.2f |", 1e9 * seconds / static_cast<double>(kPoints));
        }

        std::puts("");
    }

    std::puts(
        "\nGrid builds, seconds\n\n| atoms | host    | weights on the GPU |\n| ---   | ---     "
        "| ---                |");

    for (const int atoms : {15, 60, 180})
    {
        excgrid::Geometry geometry;

        for (int i = 0; i < atoms; ++i)
        {
            geometry.atoms.push_back(
                {i % 3 == 0 ? 6 : 1, {0.8 * i, 1.4 * ((i % 3) - 1), i % 2 == 0 ? 0.9 : -0.9}});
        }

        excgrid::GridParams params;
        const auto build = [&] {
            Require(excgrid::BlockGrid::Create(geometry, params).has_value(), "grid");
        };
        const double host = ShortestTime(build);
        params.partitionFunction = excgrid::cuda::ApplyPartition;
        const double device = ShortestTime(build);
        std::printf("| %5d | %7.3f | %18.3f |\n", atoms, host, device);
    }

    return 0;
}
