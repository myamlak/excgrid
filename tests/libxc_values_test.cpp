// The functionals of catalogue_more.inc against values of Libxc: S. Lehtola,
// C. Steigemann, M. J. T. Oliveira, and M. A. L. Marques, SoftwareX 7, 1-5 (2018), doi:10.1016/j.softx.2017.11.002;
// L. Lehtola and M. A. L. Marques, J. Chem. Phys. 159, 114116 (2023), doi:10.1063/5.0167763.
// Values obtained through PySCF: Q. Sun et al., J. Chem. Phys. 165, 102502 (2026), doi:10.1063/5.0337441;
// Q. Sun et al., J. Chem. Phys. 153, 024109 (2020), doi:10.1063/5.0006074; Q. Sun et al.,
// WIREs Comput. Mol. Sci. 8, e1340 (2018), doi:10.1002/wcms.1340.

#include "common_names.hpp"
#include "excgrid/arrays.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <iterator>
#include <string_view>
#include <vector>

#if !defined(EXCGRID_COMMON_FUNCTIONALS)

namespace {

inline constexpr std::size_t kPoints = 3;

/// rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA and tauB of the points.
constexpr std::array<std::array<double, 7>, kPoints> kInputs{{
    {0.31, 0.22, 0.12, 0.05, 0.07, 0.31, 0.24},
    {0.02, 0.013, 9e-5, -2e-5, 4e-5, 0.0021, 0.0014},
    {1.7, 1.7, 2.3, 2.3, 2.3, 4.4, 4.4},
}};

struct LibxcValues {
    std::string_view name;
    std::array<std::array<double, 8>, kPoints> values;
};

constexpr LibxcValues kLibxcValues[] = {
#include "data/libxc_values.inc"
};

/// Exchange has the published constants. The local correlation inside the other functionals
/// has constants that Libxc rounds in another way after about ten digits. In pw91_c Libxc has
/// another coefficient C(rho), see docs/functionals.md.
double Tolerance(std::string_view name) {
    constexpr std::string_view kWithPw91[] = {
        "optc_c", "mpw1k", "b1pw91", "bpw91", "mpw3pw91", "apf"};

    if (std::ranges::find(kWithPw91, name) != std::end(kWithPw91))
    {
        return 2e-4;
    }

    return name.ends_with("_x") ? 1e-10 : 1e-8;
}

} // namespace

TEST(LibxcValuesTest, EveryFurtherFunctionalHasValues) {
    const auto names = excgrid::FunctionalNames().subspan(excgrid::measure::kCommonCount);
    ASSERT_EQ(names.size(), std::size(kLibxcValues));
    EXPECT_TRUE(std::ranges::equal(names, kLibxcValues, {}, {}, &LibxcValues::name));
}

TEST(LibxcValuesTest, EnergiesAndDerivativesAgree) {
    for (const LibxcValues& expected : kLibxcValues)
    {
        const auto functional =
            excgrid::ResolveFunctional(expected.name, excgrid::measure::kFullSupport);
        ASSERT_TRUE(functional.has_value()) << expected.name;
        const std::size_t quantities = (*functional)->RequiredMask().ActiveCount();

        for (std::size_t p = 0; p < kPoints; ++p)
        {
            std::vector<const double*> inputs;
            std::vector<double> values(1 + quantities);
            std::vector<double*> columns;

            for (std::size_t q = 0; q < quantities; ++q)
            {
                inputs.push_back(&kInputs[p][q]);
            }

            for (double& value : values)
            {
                columns.push_back(&value);
            }

            ASSERT_EQ(excgrid::EvaluateOpenShellArrays(**functional, inputs, columns, 1, 1),
                      excgrid::KernelStatus::kOk);

            const double tolerance = Tolerance(expected.name);

            // Quantity times derivative, relative to the energy density.
            const double energy = expected.values[p][0];

            for (std::size_t c = 0; c <= quantities; ++c)
            {
                const double size = c == 0 ? 1.0 : std::abs(kInputs[p][c - 1]);
                EXPECT_NEAR(
                    values[c] * size / energy, expected.values[p][c] * size / energy, tolerance)
                    << expected.name << " point " << p << " column " << c;
            }
        }
    }
}

#endif
