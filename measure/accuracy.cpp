// Measures the rounding errors of the functionals. See docs/measuring.md.

#include "accuracy.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

namespace {

/// The published errors, rounded up: by functional, the larger one of closed and open shell.
struct Published {
    std::string_view name;
    std::array<double, 4> largest;
};

constexpr Published kPublished[] = {
#include "published_errors.inc"
};

void PrintUsage() {
    std::puts("usage: excgrid-accuracy [--points N] [--seed N] [--check] [functional ...]\n"
              "Without names all functionals are measured. --check compares with the published\n"
              "errors and fails when one is exceeded.");
}

/// Prints one line of the table.
/// \returns Whether the errors are within the published ones.
bool Report(std::string_view name,
            const excgrid::measure::Errors& closed,
            const excgrid::measure::Errors& open) {
    bool isWithin = true;
    std::printf("| %-15s |", std::string(name).c_str());

    for (const auto& errors : {closed, open})
    {
        for (const double error : errors.largest)
        {
            std::printf(" %7.1e |", error);
        }
    }

    std::puts("");

    for (const Published& published : kPublished)
    {
        for (std::size_t order = 0; published.name == name && order < 4; ++order)
        {
            isWithin = isWithin && std::max(closed.largest[order], open.largest[order]) <=
                                       published.largest[order];
        }
    }

    return isWithin;
}

} // namespace

int main(int argc, char** argv) {
    std::size_t points = 10000;
    unsigned seed = 1;
    bool isCheck = false;
    std::vector<std::string_view> names;

    for (int i = 1; i < argc; ++i)
    {
        const std::string_view argument = argv[i];

        if (argument == "--points" && i + 1 < argc)
        {
            points = std::strtoull(argv[++i], nullptr, 10);
        } else if (argument == "--seed" && i + 1 < argc)
        {
            seed = static_cast<unsigned>(std::strtoul(argv[++i], nullptr, 10));
        } else if (argument == "--check")
        {
            isCheck = true;
        } else if (argument.starts_with("-"))
        {
            PrintUsage();
            return argument == "--help" ? 0 : 2;
        } else
        {
            names.push_back(argument);
        }
    }

    std::printf("Largest errors at %zu random points, seed %u\n\n", points, seed);
    std::puts("|                 | closed shell                          | open shell      "
              "                      |");
    std::puts("| functional      | energy  | first   | second  | third   | energy  | first   | "
              "second  | third   |");
    std::puts("| ---             | ---     | ---     | ---     | ---     | ---     | ---     | "
              "---     | ---     |");

    std::size_t known = 0;
    bool isWithin = true;
    excgrid::vector::VisitAllFunctionals(
        [&](std::string_view name, const auto&, const auto& functional) {
            using Functional = std::remove_cvref_t<decltype(functional)>;

            // The error of a sum is at most the sum of the errors of its parts.
            if constexpr (!excgrid::vector::detail::kIsSum<Functional>)
            {
                if (names.empty() || std::find(names.begin(), names.end(), name) != names.end())
                {
                    using excgrid::measure::MeasureErrors;
                    ++known;
                    isWithin = Report(name,
                                      MeasureErrors<false>(functional, points, seed),
                                      MeasureErrors<true>(functional, points, seed)) &&
                               isWithin;
                }
            }
        });

    if (known < names.size())
    {
        std::fputs("A name is unknown, or it is a sum of the functionals above.\n", stderr);
        return 2;
    }

    if (isCheck)
    {
        std::puts(isWithin ? "\nWithin the published errors." : "\nA published error is exceeded.");
    }

    return isCheck && !isWithin ? 1 : 0;
}
