// Measures the time of the functionals and of the grid build. See docs/measuring.md.

#include "common_names.hpp"
#include "excgrid/arrays.hpp"
#include "excgrid/grid.hpp"
#include "random_points.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using excgrid::InstructionSet;

constexpr std::size_t kPoints = 1024; // One block of a grid; it stays in the cache.

void PrintUsage() {
    std::puts(
        "usage: excgrid-speed [--set baseline|avx2|avx512] [--grid] [--all] [functional ...]\n"
        "Prints nanoseconds per point on one core, for the energy density with its first,\n"
        "first and second, and first to third derivatives. Without names the common\n"
        "functionals are measured, with --all every functional; --grid measures grid builds "
        "instead.");
}

/// The shortest time of a call, in seconds, from repeated calls for about 50 ms.
template <class Call> double ShortestTime(Call&& call) {
    double shortest = std::numeric_limits<double>::infinity();
    const auto end = Clock::now() + std::chrono::milliseconds(50);

    do
    {
        const auto start = Clock::now();
        call();
        shortest = std::min(shortest, std::chrono::duration<double>(Clock::now() - start).count());
    } while (Clock::now() < end);

    return shortest;
}

void MeasureFunctional(std::string_view name, const excgrid::XcFunctional& functional) {
    const std::size_t spinQuantities = functional.RequiredMask().ActiveCount();
    std::printf("| %-15s |", std::string(name).c_str());

    for (const bool isPolarized : {false, true})
    {
        const std::size_t quantities =
            isPolarized ? spinQuantities
                        : (spinQuantities == 2 ? 1 : (spinQuantities == 5 ? 2 : 3));
        const auto points = excgrid::measure::MakeRandomPoints(kPoints, isPolarized);
        const std::span<const double* const> inputs{points.addresses.data(), quantities};

        for (int order = 1; order <= 3; ++order)
        {
            const std::size_t columnCount = excgrid::ArrayColumnCount(quantities, order);
            std::vector<double> values(columnCount * kPoints);
            std::vector<double*> columns;

            for (std::size_t c = 0; c < columnCount; ++c)
            {
                columns.push_back(values.data() + c * kPoints);
            }

            const double seconds = ShortestTime([&] {
                const auto status = isPolarized ? excgrid::EvaluateOpenShellArrays(
                                                      functional, inputs, columns, kPoints, order)
                                                : excgrid::EvaluateClosedShellArrays(
                                                      functional, inputs, columns, kPoints, order);

                if (status != excgrid::KernelStatus::kOk)
                {
                    std::abort();
                }
            });
            std::printf(" %7.1f |", 1e9 * seconds / static_cast<double>(kPoints));
        }
    }

    std::puts("");
}

/// Builds the grid of an alkane-like chain of CH2 units.
void MeasureGrids() {
    std::puts("| atoms | points    | seconds | ns per point |\n| ---   | ---       | ---     | --- "
              "         |");

    for (const int units : {1, 5, 20, 60})
    {
        excgrid::Geometry geometry;

        for (int i = 0; i < units; ++i)
        {
            const double x = 2.38 * i;
            const double y = i % 2 == 0 ? 0.8 : -0.8;
            const double side = i % 2 == 0 ? 1.0 : -1.0;
            geometry.atoms.push_back({6, {x, y, 0.0}});
            geometry.atoms.push_back({1, {x, y + 1.2 * side, 1.65}});
            geometry.atoms.push_back({1, {x, y + 1.2 * side, -1.65}});
        }

        std::size_t points = 0;
        const double seconds = ShortestTime([&] {
            const auto grid = excgrid::BlockGrid::Create(geometry);

            if (!grid)
            {
                std::abort();
            }

            points = grid->TotalPointCount();
        });
        std::printf("| %5zu | %9zu | %7.3f | %12.0f |\n",
                    geometry.atoms.size(),
                    points,
                    seconds,
                    1e9 * seconds / static_cast<double>(points));
    }
}

} // namespace

int main(int argc, char** argv) {
    std::vector<std::string_view> names;
    bool isGrid = false;
    bool isAll = false;

    for (int i = 1; i < argc; ++i)
    {
        const std::string_view argument = argv[i];

        if (argument == "--grid")
        {
            isGrid = true;
        } else if (argument == "--all")
        {
            isAll = true;
        } else if (argument == "--set" && i + 1 < argc)
        {
            const std::string_view wanted = argv[++i];
            bool isChosen = false;

            for (const auto set :
                 {InstructionSet::kBaseline, InstructionSet::kAvx2, InstructionSet::kAvx512})
            {
                isChosen = isChosen || (excgrid::DescribeInstructionSet(set) == wanted &&
                                        excgrid::UseInstructionSet(set));
            }

            if (!isChosen)
            {
                std::fprintf(stderr, "not supported here: %s\n", std::string(wanted).c_str());
                return 2;
            }
        } else if (argument.starts_with("-"))
        {
            PrintUsage();
            return argument == "--help" ? 0 : 2;
        } else
        {
            names.push_back(argument);
        }
    }

    if (isGrid)
    {
        MeasureGrids();
        return 0;
    }

    if (names.empty())
    {
        const auto chosen = isAll ? excgrid::FunctionalNames() : excgrid::measure::CommonNames();
        names.assign(chosen.begin(), chosen.end());
    }

    std::printf("Nanoseconds per point on one core, instruction set %s, %zu points per call\n\n",
                std::string(excgrid::DescribeInstructionSet(excgrid::UsedInstructionSet())).c_str(),
                kPoints);
    std::puts("|                 | closed shell                | open shell                  |");
    std::puts("| functional      | first   | second  | third   | first   | second  | third   |");
    std::puts("| ---             | ---     | ---     | ---     | ---     | ---     | ---     |");

    for (const std::string_view name : names)
    {
        const auto functional = excgrid::ResolveFunctional(name, excgrid::measure::kFullSupport);

        if (!functional)
        {
            std::fprintf(stderr, "unknown functional: %s\n", std::string(name).c_str());
            return 2;
        }

        MeasureFunctional(name, **functional);
    }

    return 0;
}
