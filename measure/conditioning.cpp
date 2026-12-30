// Measures how a one-ulp change of each input of a functional moves its value and
// derivatives. See docs/measuring.md.

#include "excgrid/arrays.hpp"
#include "excgrid/kernel.hpp"
#include "functional_recipes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <random>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace {

constexpr std::size_t kOpenQuantityCount = 7;
constexpr std::size_t kClosedQuantityCount = 3;
constexpr std::uint64_t kDefaultSeed = 0x5843475249445834ull;
constexpr double kFloor1 = 1e-14;
constexpr double kFloor2 = 1e-12;
constexpr double kFloor3 = 1e-10;
constexpr double kPi = 3.14159265358979323846;

constexpr std::array<std::string_view, kOpenQuantityCount> kOpenNames{
    "rhoA", "rhoB", "sigmaAa", "sigmaAb", "sigmaBb", "tauA", "tauB"};
constexpr std::array<std::string_view, kClosedQuantityCount> kClosedNames{"rho", "sigma", "tau"};

/// The two samples: "narrow" has s in [0, 3], "wide" has s in [1e-3, 1e4].
struct Samples {
    std::array<std::vector<double>, kOpenQuantityCount> open; ///< Open-shell inputs.
    std::array<std::vector<double>, kClosedQuantityCount> closed; ///< Closed-shell inputs.
};

/// Makes the points of one sample. The open-shell values follow the sample definition
/// of the conditioning control; the closed-shell values are the total density, its
/// gradient square and its kinetic energy density of the same distribution.
Samples MakeSamples(std::size_t count, std::uint64_t seed, bool wide) {
    std::mt19937_64 generator(seed);
    const auto uniform = [&] { return static_cast<double>(generator() >> 11U) * 0x1p-53; };
    const double kF = 2.0 * std::cbrt(6.0 * kPi * kPi);
    const double kC = 0.6 * std::pow(6.0 * kPi * kPi, 2.0 / 3.0);
    Samples samples;

    for (auto& column : samples.open)
    {
        column.resize(count);
    }

    for (auto& column : samples.closed)
    {
        column.resize(count);
    }

    for (std::size_t i = 0; i < count; ++i)
    {
        const double rhoA = std::pow(10.0, -10.0 + 12.0 * uniform());
        const double rhoB = std::pow(10.0, -10.0 + 12.0 * uniform());
        const double sA = wide ? std::pow(10.0, -3.0 + 7.0 * uniform()) : 3.0 * uniform();
        const double sB = wide ? std::pow(10.0, -3.0 + 7.0 * uniform()) : 3.0 * uniform();
        const double gradientA = kF * sA * std::pow(rhoA, 4.0 / 3.0);
        const double gradientB = kF * sB * std::pow(rhoB, 4.0 / 3.0);
        const double cosine = 2.0 * uniform() - 1.0;
        const double excessA = std::pow(10.0, -3.0 + 4.0 * uniform());
        const double excessB = std::pow(10.0, -3.0 + 4.0 * uniform());
        const double tauA =
            gradientA * gradientA / (8.0 * rhoA) + excessA * kC * std::pow(rhoA, 5.0 / 3.0);
        const double tauB =
            gradientB * gradientB / (8.0 * rhoB) + excessB * kC * std::pow(rhoB, 5.0 / 3.0);

        samples.open[0][i] = rhoA;
        samples.open[1][i] = rhoB;
        samples.open[2][i] = gradientA * gradientA;
        samples.open[3][i] = cosine * gradientA * gradientB;
        samples.open[4][i] = gradientB * gradientB;
        samples.open[5][i] = tauA;
        samples.open[6][i] = tauB;
        samples.closed[0][i] = rhoA;
        samples.closed[1][i] = gradientA * gradientA;
        samples.closed[2][i] = tauA;
    }

    return samples;
}

/// One output column of the third-order evaluation.
struct Column {
    std::size_t column = 0; ///< The column in the array result.
    int tier = 1; ///< 1 for the energy and first derivatives, 2 and 3 for the higher.
    double floor = kFloor1; ///< The floor below which the relative spread is not reported.
    std::string name; ///< The component name.
};

/// Builds the reported columns in their logical order: energy, first derivatives,
/// second derivatives, third derivatives.
std::vector<Column> BuildColumns(std::span<const std::string_view> names, std::size_t quantities) {
    std::vector<Column> columns;
    columns.push_back({0, 1, kFloor1, "exc"});

    for (std::size_t i = 0; i < quantities; ++i)
    {
        columns.push_back({1 + i, 1, kFloor1, "v" + std::string(names[i])});
    }

    for (std::size_t i = 0; i < quantities; ++i)
    {
        for (std::size_t j = i; j < quantities; ++j)
        {
            columns.push_back({excgrid::ArrayColumn(quantities, i, j),
                               2,
                               kFloor2,
                               "d2_" + std::string(names[i]) + "_" + std::string(names[j])});
        }
    }

    for (std::size_t k = 0; k < quantities; ++k)
    {
        for (std::size_t j = 0; j <= k; ++j)
        {
            for (std::size_t i = 0; i <= j; ++i)
            {
                columns.push_back({excgrid::ArrayColumn(quantities, i, j, k),
                                   3,
                                   kFloor3,
                                   "d3_" + std::string(names[i]) + "_" + std::string(names[j]) +
                                       "_" + std::string(names[k])});
            }
        }
    }

    return columns;
}

/// The number of quantities of one functional and spin treatment.
std::size_t QuantitiesOf(const excgrid::XcFunctional& functional, bool open) {
    const excgrid::ComponentMask mask = functional.RequiredMask();
    const bool meta = mask.Test(excgrid::Component::TauA) || mask.Test(excgrid::Component::TauB);
    const bool gradient = meta || mask.Test(excgrid::Component::SigmaAa) ||
                          mask.Test(excgrid::Component::SigmaAb) ||
                          mask.Test(excgrid::Component::SigmaBb);

    if (open)
    {
        return meta ? kOpenQuantityCount : gradient ? 5 : 2;
    }

    return meta ? kClosedQuantityCount : gradient ? 2 : 1;
}

struct Statistics {
    std::size_t count = 0; ///< Points with |reference| at or above the floor.
    double median = 0.0; ///< Median relative spread.
    double p999 = 0.0; ///< 99.9th percentile.
    double worst = 0.0; ///< Largest relative spread.
    double worstAbsolute = 0.0; ///< Largest absolute spread.
};

/// Computes the summary of a column's relative spreads. The vector is reordered.
Statistics Summarize(std::vector<double>& values, double worstAbsolute) {
    Statistics statistics;
    statistics.count = values.size();
    statistics.worstAbsolute = worstAbsolute;

    if (values.empty())
    {
        return statistics;
    }

    const std::size_t middle = values.size() / 2;
    std::nth_element(
        values.begin(), values.begin() + static_cast<std::ptrdiff_t>(middle), values.end());
    statistics.median = values[middle];

    const std::size_t top =
        std::min(values.size() - 1, static_cast<std::size_t>(0.999 * values.size()));
    std::nth_element(
        values.begin(), values.begin() + static_cast<std::ptrdiff_t>(top), values.end());
    statistics.p999 = values[top];
    statistics.worst = *std::max_element(values.begin(), values.end());
    return statistics;
}

/// Evaluates one functional at one sample for one spin treatment and reports its rows.
template <class Emit>
void MeasureShell(const excgrid::XcFunctional& functional,
                  std::string_view name,
                  std::string_view shell,
                  std::string_view sample,
                  const Samples& samples,
                  bool open,
                  std::size_t points,
                  std::uint64_t seed,
                  Emit emit) {
    const std::size_t quantities = QuantitiesOf(functional, open);
    const std::span<const std::string_view> names =
        open ? std::span<const std::string_view>(kOpenNames)
             : std::span<const std::string_view>(kClosedNames);
    const std::vector<Column> columns = BuildColumns(names, quantities);
    constexpr int kOrder = 3;
    const std::size_t columnCount = excgrid::ArrayColumnCount(quantities, kOrder);

    std::array<std::vector<double>, kOpenQuantityCount> inputs;
    for (std::size_t q = 0; q < quantities; ++q)
    {
        inputs[q] = open ? samples.open[q] : samples.closed[q];
    }

    std::array<const double*, kOpenQuantityCount> inputPointers{};
    for (std::size_t q = 0; q < quantities; ++q)
    {
        inputPointers[q] = inputs[q].data();
    }

    std::vector<double> base(columnCount * points);
    std::vector<double> output(columnCount * points);
    std::vector<double*> outputPointers(columnCount);

    const auto evaluate = [&](double* values) {
        for (std::size_t c = 0; c < columnCount; ++c)
        {
            outputPointers[c] = values + c * points;
        }

        const std::span<const double* const> inputSpan(inputPointers.data(), quantities);
        const std::span<double* const> outputSpan(outputPointers.data(), columnCount);

        return open ? excgrid::EvaluateOpenShellArrays(
                          functional, inputSpan, outputSpan, points, kOrder)
                    : excgrid::EvaluateClosedShellArrays(
                          functional, inputSpan, outputSpan, points, kOrder);
    };

    if (evaluate(base.data()) != excgrid::KernelStatus::kOk)
    {
        std::fprintf(stderr,
                     "excgrid-conditioning: evaluation refused for %.*s\n",
                     static_cast<int>(name.size()),
                     name.data());
        return;
    }

    std::vector<double> spread(columnCount * points, 0.0);
    std::vector<double> worstAbsolute(columnCount, 0.0);

    for (std::size_t q = 0; q < quantities; ++q)
    {
        for (int sign = 0; sign < 2; ++sign)
        {
            std::vector<double> perturbed(points);
            const double direction = sign == 0 ? std::numeric_limits<double>::infinity()
                                               : -std::numeric_limits<double>::infinity();

            for (std::size_t p = 0; p < points; ++p)
            {
                perturbed[p] = std::nextafter(inputs[q][p], direction);
            }

            inputPointers[q] = perturbed.data();

            if (evaluate(output.data()) != excgrid::KernelStatus::kOk)
            {
                std::fprintf(stderr,
                             "excgrid-conditioning: perturbed evaluation refused for %.*s\n",
                             static_cast<int>(name.size()),
                             name.data());
                inputPointers[q] = inputs[q].data();
                return;
            }

            for (std::size_t c = 0; c < columnCount; ++c)
            {
                const double* const referenceColumn = base.data() + c * points;
                const double* const changedColumn = output.data() + c * points;
                double* const spreadColumn = spread.data() + c * points;

                for (std::size_t p = 0; p < points; ++p)
                {
                    const double difference = std::fabs(changedColumn[p] - referenceColumn[p]);
                    if (difference > spreadColumn[p])
                    {
                        spreadColumn[p] = difference;
                    }
                    if (difference > worstAbsolute[c])
                    {
                        worstAbsolute[c] = difference;
                    }
                }
            }

            inputPointers[q] = inputs[q].data();
        }
    }

    for (const Column& column : columns)
    {
        const double* const referenceColumn = base.data() + column.column * points;
        const double* const spreadColumn = spread.data() + column.column * points;
        std::vector<double> relative;
        relative.reserve(points);

        for (std::size_t p = 0; p < points; ++p)
        {
            const double reference = referenceColumn[p];
            if (std::isfinite(reference) && std::fabs(reference) >= column.floor)
            {
                const double difference = spreadColumn[p];
                relative.push_back(std::isfinite(difference)
                                       ? difference / std::fabs(reference)
                                       : std::numeric_limits<double>::infinity());
            }
        }

        const Statistics statistics = Summarize(relative, worstAbsolute[column.column]);
        if (statistics.count == 0)
        {
            continue;
        }

        emit(name, shell, sample, column, statistics, points, seed);
    }
}

struct Row {
    std::string_view functional;
    std::string_view shell;
    std::string_view sample;
    int tier = 1;
    std::string_view component;
    std::size_t points = 0;
    std::size_t count = 0;
    double median = 0.0;
    double p999 = 0.0;
    double worst = 0.0;
    double worstAbsolute = 0.0;
    double floor = 0.0;
    std::uint64_t seed = 0;
};

enum class Format {
    kTable,
    kJson,
    kCsv,
};

void PrintNumber(std::FILE* out, double value) {
    if (std::isfinite(value))
    {
        std::fprintf(out, "%.17g", value);
    } else
    {
        std::fputs("null", out);
    }
}

void PrintRow(std::FILE* out, Format format, const Row& row) {
    if (format == Format::kTable)
    {
        std::fprintf(out,
                     "%-18s %-6s %-6s %d %-18s %6zu %6zu %11.3e %11.3e %11.3e %11.3e\n",
                     std::string(row.functional).c_str(),
                     std::string(row.shell).c_str(),
                     std::string(row.sample).c_str(),
                     row.tier,
                     std::string(row.component).c_str(),
                     row.points,
                     row.count,
                     row.median,
                     row.p999,
                     row.worst,
                     row.worstAbsolute);

        return;
    }

    if (format == Format::kJson)
    {
        std::fprintf(out,
                     "{\"functional\":\"%.*s\",\"shell\":\"%.*s\",\"sample\":\"%.*s\","
                     "\"tier\":%d,\"component\":\"%.*s\",\"points\":%zu,\"n\":%zu,"
                     "\"median\":",
                     static_cast<int>(row.functional.size()),
                     row.functional.data(),
                     static_cast<int>(row.shell.size()),
                     row.shell.data(),
                     static_cast<int>(row.sample.size()),
                     row.sample.data(),
                     row.tier,
                     static_cast<int>(row.component.size()),
                     row.component.data(),
                     row.points,
                     row.count);
        PrintNumber(out, row.median);
        std::fputs(",\"p99_9\":", out);
        PrintNumber(out, row.p999);
        std::fputs(",\"worst\":", out);
        PrintNumber(out, row.worst);
        std::fputs(",\"worst_abs\":", out);
        PrintNumber(out, row.worstAbsolute);
        std::fputs(",\"floor\":", out);
        PrintNumber(out, row.floor);
        std::fprintf(out, ",\"seed\":%llu}\n", static_cast<unsigned long long>(row.seed));
        return;
    }

    std::fprintf(out,
                 "%.*s,%.*s,%.*s,%d,%.*s,%zu,%zu,",
                 static_cast<int>(row.functional.size()),
                 row.functional.data(),
                 static_cast<int>(row.shell.size()),
                 row.shell.data(),
                 static_cast<int>(row.sample.size()),
                 row.sample.data(),
                 row.tier,
                 static_cast<int>(row.component.size()),
                 row.component.data(),
                 row.points,
                 row.count);
    PrintNumber(out, row.median);
    std::fputc(',', out);
    PrintNumber(out, row.p999);
    std::fputc(',', out);
    PrintNumber(out, row.worst);
    std::fputc(',', out);
    PrintNumber(out, row.worstAbsolute);
    std::fputc(',', out);
    PrintNumber(out, row.floor);
    std::fprintf(out, ",%llu\n", static_cast<unsigned long long>(row.seed));
}

void PrintUsage() {
    std::puts(
        "usage: excgrid-conditioning [--points N] [--seed N] [--common] [--format table|json|csv]\n"
        "                            [--output FILE] [functional ...]\n"
        "Without names all functionals are measured at 20,000 points for the common\n"
        "functionals and 1,000 for the others; --points sets both. --common measures only\n"
        "the common functionals. The two samples are the narrow and wide conditioning\n"
        "samples; the rows give the spread of each output when each input is moved by one\n"
        "ulp in either direction.");
}

} // namespace

int main(int argc, char** argv) {
    std::size_t commonPoints = 20000;
    std::size_t otherPoints = 1000;
    std::uint64_t seed = kDefaultSeed;
    bool commonOnly = false;
    Format format = Format::kTable;
    std::string outputPath;
    std::vector<std::string> requested;

    for (int i = 1; i < argc; ++i)
    {
        const std::string_view argument = argv[i];

        if (argument == "--points" && i + 1 < argc)
        {
            commonPoints = otherPoints = std::strtoull(argv[++i], nullptr, 10);
        } else if (argument == "--seed" && i + 1 < argc)
        {
            seed = std::strtoull(argv[++i], nullptr, 10);
        } else if (argument == "--common")
        {
            commonOnly = true;
        } else if (argument == "--format" && i + 1 < argc)
        {
            const std::string_view value = argv[++i];

            if (value == "table")
            {
                format = Format::kTable;
            } else if (value == "json")
            {
                format = Format::kJson;
            } else if (value == "csv")
            {
                format = Format::kCsv;
            } else
            {
                PrintUsage();
                return 2;
            }
        } else if (argument == "--output" && i + 1 < argc)
        {
            outputPath = argv[++i];
        } else if (argument == "--help" || argument == "-h")
        {
            PrintUsage();
            return 0;
        } else if (argument.starts_with("-"))
        {
            PrintUsage();
            return 2;
        } else
        {
            requested.emplace_back(argument);
        }
    }

    for (const std::string& name : requested)
    {
        const bool known = std::ranges::any_of(
            excgrid::internal::kRecipes,
            [&](const excgrid::internal::NamedRecipe& entry) { return entry.name == name; });
        if (!known)
        {
            std::fprintf(stderr, "excgrid-conditioning: unknown functional %s\n", name.c_str());
            return 2;
        }
    }

    std::FILE* out = stdout;
    if (!outputPath.empty())
    {
        out = std::fopen(outputPath.c_str(), "wb");
        if (out == nullptr)
        {
            std::fprintf(stderr, "excgrid-conditioning: cannot open %s\n", outputPath.c_str());
            return 2;
        }
    }

    if (format == Format::kTable)
    {
        std::fprintf(out,
                     "# excgrid-conditioning seed=%llu common_points=%zu other_points=%zu "
                     "floors tier1=%.0e tier2=%.0e tier3=%.0e\n",
                     static_cast<unsigned long long>(seed),
                     commonPoints,
                     otherPoints,
                     kFloor1,
                     kFloor2,
                     kFloor3);
        std::fputs(
            "\nfunctional shell sample tier component points n median p99.9 worst worst_abs\n",
            out);
    } else if (format == Format::kCsv)
    {
        std::fputs("functional,shell,sample,tier,component,points,n,median,p999,worst,worst_abs,"
                   "floor,seed\n",
                   out);
    }

    const auto emit = [&](const Row& row) { PrintRow(out, format, row); };

    Samples narrowCommon;
    Samples wideCommon;
    bool haveCommon = false;
    Samples narrowOther;
    Samples wideOther;
    bool haveOther = false;

    const auto ensureSamples = [&](bool common) {
        if (common && !haveCommon)
        {
            narrowCommon = MakeSamples(commonPoints, seed, false);
            wideCommon = MakeSamples(commonPoints, seed, true);
            haveCommon = true;
        }
        if (!common && !haveOther)
        {
            narrowOther = MakeSamples(otherPoints, seed, false);
            wideOther = MakeSamples(otherPoints, seed, true);
            haveOther = true;
        }
    };

    const auto isRequested = [&](std::string_view name) {
        if (requested.empty())
        {
            return true;
        }
        return std::ranges::any_of(
            requested, [&](const std::string& requestedName) { return requestedName == name; });
    };

    for (std::size_t i = 0; i < std::size(excgrid::internal::kRecipes); ++i)
    {
        const excgrid::internal::NamedRecipe& entry = excgrid::internal::kRecipes[i];
        const bool isCommon = i < excgrid::internal::kCommonCount;

        if (commonOnly && !isCommon)
        {
            continue;
        }
        if (!isRequested(entry.name))
        {
            continue;
        }

        const auto resolved =
            excgrid::ResolveFunctional(entry.name, excgrid::ConsumerSupport{true, true});
        if (!resolved)
        {
            std::fprintf(stderr,
                         "excgrid-conditioning: cannot resolve %.*s\n",
                         static_cast<int>(entry.name.size()),
                         entry.name.data());
            continue;
        }

        const excgrid::XcFunctional* const functional = *resolved;
        const std::size_t points = isCommon ? commonPoints : otherPoints;
        ensureSamples(isCommon);
        const Samples& narrow = isCommon ? narrowCommon : narrowOther;
        const Samples& wide = isCommon ? wideCommon : wideOther;

        const auto emitRow = [&](std::string_view functionalName,
                                 std::string_view shellName,
                                 std::string_view sampleName,
                                 const Column& column,
                                 const Statistics& statistics,
                                 std::size_t rowPoints,
                                 std::uint64_t rowSeed) {
            emit({functionalName,
                  shellName,
                  sampleName,
                  column.tier,
                  column.name,
                  rowPoints,
                  statistics.count,
                  statistics.median,
                  statistics.p999,
                  statistics.worst,
                  statistics.worstAbsolute,
                  column.floor,
                  rowSeed});
        };

        for (const bool open : {false, true})
        {
            const std::string_view shell = open ? "open" : "closed";
            MeasureShell(
                *functional, entry.name, shell, "narrow", narrow, open, points, seed, emitRow);
            MeasureShell(*functional, entry.name, shell, "wide", wide, open, points, seed, emitRow);
        }
    }

    if (out != stdout)
    {
        std::fclose(out);
    }

    return 0;
}
