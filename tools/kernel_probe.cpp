// The kernel probe: a tiny CLI the verification scripts drive.  Reads lines
// "<name> rhoA rhoB sigmaAa sigmaAb sigmaBb [tauA tauB]" on stdin, prints one
// line "exc vrhoA vrhoB vsigmaAa vsigmaAb vsigmaBb vtauA vtauB" per input
// line.  The tau fields are optional: a GGA point keeps its five-value form and
// the tau derivatives print as zero.  A line prefixed "second" selects the
// second-derivative tier and prints one JSON Lines record per point with the
// materialised matrix's packed upper triangle; a line prefixed "third" selects
// the third-derivative tier and prints the materialised tensor's unique
// entries in the contract's packing order.  Built alongside the library (never
// installed); consumed by tools/verify_pyscf.py,
// tools/verify_third_derivatives.py and the SymPy second-derivative check.

#include "excgrid/kernel.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

// One value in a portable spelling: MSVC's %e prints -nan(ind), which the
// verification scripts' float() would reject.
void PrintValue(double value) {
    if (std::isnan(value))
    {
        std::printf("%s", "nan");
        return;
    }

    if (std::isinf(value))
    {
        std::printf("%s", value > 0 ? "inf" : "-inf");
        return;
    }

    std::printf("%.16e", value);
}

// Prints one ref's unique entries, grouped by the largest component.
void PrintThirdTensor(const excgrid::PointThirdDerivativeTensor& tensor, std::size_t active) {
    const std::size_t entries = active * (active + 1) * (active + 2) / 6;

    for (std::size_t k = 0; k < entries; ++k)
    {
        if (k != 0)
        {
            std::printf("%s", " ");
        }

        PrintValue(tensor.upper[k]);
    }

    std::printf("\n");
}

bool ReadPoint(const std::string& line,
               std::istringstream& fields,
               excgrid::PointInputs& inputs) {
    std::vector<double> values;
    double value = 0.0;

    while (fields >> value)
    {
        values.push_back(value);
    }

    if (values.size() != 2 && values.size() != 5 && values.size() != 7)
    {
        std::printf("malformed functional point: %s\n", line.c_str());
        return false;
    }

    inputs.Set(excgrid::Component::RhoA, values[0]);
    inputs.Set(excgrid::Component::RhoB, values[1]);

    if (values.size() >= 5)
    {
        inputs.Set(excgrid::Component::SigmaAa, values[2]);
        inputs.Set(excgrid::Component::SigmaAb, values[3]);
        inputs.Set(excgrid::Component::SigmaBb, values[4]);
    }

    if (values.size() == 7)
    {
        inputs.Set(excgrid::Component::TauA, values[5]);
        inputs.Set(excgrid::Component::TauB, values[6]);
    }

    return true;
}

// The packed upper-triangle index over the active components, row-major:
// entry (i, j), i <= j, at i*active - i(i-1)/2 + (j-i).
std::size_t PackedIndex(std::size_t i, std::size_t j, std::size_t active) {
    return i * active - i * (i - 1) / 2 + (j - i);
}

// One JSON Lines record for the materialised second-derivative matrix: the
// contract's upper row-major packing, every entry printed (zeros included),
// the active components named in identifier order, and max_digits10 so each
// value round-trips.
void PrintSecondMatrix(const std::string& name, const excgrid::ComponentMask& mask,
                       const excgrid::PointSecondDerivativeMatrix& matrix) {
    std::vector<std::string_view> names;

    for (const excgrid::ComponentInfo& info : excgrid::ComponentTable())
    {
        if (mask.Test(info.id))
        {
            names.push_back(info.name);
        }
    }

    const std::size_t active = names.size();
    const std::size_t entries = active * (active + 1) / 2;
    constexpr int kDigits = std::numeric_limits<double>::max_digits10;

    std::printf("{\"schema\":\"excgrid_kernel_probe_d2_v1\",\"kernel\":\"%s\",", name.c_str());
    std::printf("\"active_components\":[");

    for (std::size_t i = 0; i < active; ++i)
    {
        std::printf("%s\"%.*s\"", i == 0 ? "" : ",", static_cast<int>(names[i].size()),
                    names[i].data());
    }

    std::printf("],\"active_count\":%zu,\"layout\":\"upper_row_major_packed\",\"upper_count\":%zu,"
                "\"upper\":[",
                active, entries);

    for (std::size_t i = 0; i < active; ++i)
    {
        for (std::size_t j = i; j < active; ++j)
        {
            std::printf("%s%.*g", (i == 0 && j == 0) ? "" : ",", kDigits,
                        matrix.upper[PackedIndex(i, j, active)]);
        }
    }

    std::printf("],\"status\":\"kOk\"}\n");
}

} // namespace

int main() {
    std::string line;

    while (std::getline(std::cin, line))
    {
        std::istringstream fields(line);
        std::string name;

        if (!(fields >> name))
        {
            continue;
        }

        const bool third = name == "third";
        const bool second = name == "second";

        if ((third || second) && !(fields >> name))
        {
            std::printf("malformed %s-derivative point: %s\n", second ? "second" : "third",
                        line.c_str());
            continue;
        }

        excgrid::PointInputs inputs;

        if (!ReadPoint(line, fields, inputs))
        {
            continue;
        }

        const excgrid::XcFunctional* functional =
            excgrid::ResolveFunctional(name, {.rangeSeparatedExchange = true}).value_or(nullptr);

        if (functional == nullptr)
        {
            std::printf("unknown functional %s\n", name.c_str());
            continue;
        }

        if (second)
        {
            excgrid::PointResult result;
            excgrid::PointSecondDerivativeMatrix matrix;

            if (functional->EvaluatePointMaterialising(inputs, result, matrix) !=
                excgrid::KernelStatus::kOk)
            {
                std::printf("{\"schema\":\"excgrid_kernel_probe_d2_v1\",\"kernel\":\"%s\","
                            "\"status\":\"refused\"}\n",
                            name.c_str());
                continue;
            }

            PrintSecondMatrix(name, matrix.mask, matrix);
            continue;
        }

        if (third)
        {
            excgrid::PointResult result;
            excgrid::PointThirdDerivativeTensor tensor;

            if (functional->EvaluatePointMaterialisingThirdDerivatives(inputs, result, tensor) !=
                excgrid::KernelStatus::kOk)
            {
                std::printf("refused %s\n", name.c_str());
                continue;
            }

            PrintThirdTensor(tensor, functional->ThirdDerivativeMask().ActiveCount());
            continue;
        }

        excgrid::PointResult result;

        if (functional->EvaluatePoint(inputs, result) != excgrid::KernelStatus::kOk)
        {
            std::printf("refused %s\n", name.c_str());
            continue;
        }

        const double values[8] = {
            result.exc,
            result.first[excgrid::IndexOf(excgrid::Component::RhoA)],
            result.first[excgrid::IndexOf(excgrid::Component::RhoB)],
            result.first[excgrid::IndexOf(excgrid::Component::SigmaAa)],
            result.first[excgrid::IndexOf(excgrid::Component::SigmaAb)],
            result.first[excgrid::IndexOf(excgrid::Component::SigmaBb)],
            result.first[excgrid::IndexOf(excgrid::Component::TauA)],
            result.first[excgrid::IndexOf(excgrid::Component::TauB)]};

        for (std::size_t i = 0; i < 8; ++i)
        {
            if (i != 0)
            {
                std::printf("%s", " ");
            }

            PrintValue(values[i]);
        }

        std::printf("\n");
    }

    return 0;
}
