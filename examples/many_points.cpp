// PBE for arrays of points, with energy density, first and second derivatives. The library
// takes the fastest instruction set of the processor.
#include <array>
#include <cstdio>
#include <excgrid/arrays.hpp>
#include <vector>

int main() {
    const auto pbe = excgrid::ResolveFunctional("pbe", {});

    if (!pbe)
    {
        return 1;
    }

    // A closed shell: density n and gamma = |grad n|^2 at each point.
    const std::vector<double> density = {0.60, 0.20, 0.02};
    const std::vector<double> gamma = {0.200, 0.040, 4e-4};
    const std::array<const double*, 2> inputs = {density.data(), gamma.data()};

    constexpr std::size_t kColumns = excgrid::ArrayColumnCount(2, 2); // 2 quantities, second order
    std::array<std::vector<double>, kColumns> results;
    std::array<double*, kColumns> columns;

    for (std::size_t i = 0; i < kColumns; ++i)
    {
        results[i].resize(density.size());
        columns[i] = results[i].data();
    }

    if (excgrid::EvaluateClosedShellArrays(**pbe, inputs, columns, density.size(), 2) !=
        excgrid::KernelStatus::kOk)
    {
        return 1;
    }

    std::puts("      energy        d/dn      d/dgamma     d2/dn2   d2/dn dgamma  d2/dgamma2");

    for (std::size_t point = 0; point < density.size(); ++point)
    {
        for (const auto& column : results)
        {
            std::printf("%12.6f ", column[point]);
        }

        std::puts("");
    }
}
