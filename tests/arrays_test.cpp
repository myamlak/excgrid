#include "common_names.hpp"
#include "excgrid/arrays.hpp"
#include "excgrid/vector.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace {

using excgrid::InstructionSet;
using excgrid::KernelStatus;

constexpr std::array kSets{
    InstructionSet::kBaseline, InstructionSet::kAvx2, InstructionSet::kAvx512};

/// Numbers in columns, with the addresses the library wants.
class Table {
public:
    Table(std::size_t columns, std::size_t rows) : rows_(rows), values_(columns * rows, -7.0) {
        for (std::size_t c = 0; c < columns; ++c)
        {
            addresses_.push_back(values_.data() + c * rows);
        }
    }

    double& At(std::size_t column, std::size_t row) {
        return values_[column * rows_ + row];
    }

    [[nodiscard]] std::vector<const double*> Inputs(std::size_t columns) const {
        return {addresses_.begin(), addresses_.begin() + static_cast<std::ptrdiff_t>(columns)};
    }

    [[nodiscard]] const std::vector<double*>& Outputs() const {
        return addresses_;
    }

    [[nodiscard]] double* Data() {
        return values_.data();
    }

private:
    std::size_t rows_;
    std::vector<double> values_;
    std::vector<double*> addresses_;
};

/// Random points that a density can have: tau is at least |grad rho|^2 / (8 rho).
Table RandomPoints(std::size_t count, bool polarized) {
    std::mt19937_64 generator(11);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    Table points(7, count);

    for (std::size_t i = 0; i < count; ++i)
    {
        const double rhoA = std::exp(-12.0 + 17.0 * uniform(generator));
        const double rhoB = polarized ? rhoA * uniform(generator) : rhoA;
        const double a = 3.0 * uniform(generator) * std::pow(rhoA, 4.0 / 3.0);
        const double b = polarized ? 3.0 * uniform(generator) * std::pow(rhoB, 4.0 / 3.0) : a;
        const double cosine = polarized ? 2.0 * uniform(generator) - 1.0 : 1.0;
        const double excess = uniform(generator);
        points.At(0, i) = rhoA;
        points.At(1, i) = rhoB;
        points.At(2, i) = a * a;
        points.At(3, i) = a * b * cosine;
        points.At(4, i) = b * b;
        points.At(5, i) = a * a / (8.0 * rhoA) + 5.0 * excess * std::pow(rhoA, 5.0 / 3.0);
        points.At(6, i) = b * b / (8.0 * rhoB) + 5.0 * excess * std::pow(rhoB, 5.0 / 3.0);
    }

    return points;
}

const excgrid::XcFunctional& Find(std::string_view name) {
    return *excgrid::ResolveFunctional(name, excgrid::measure::kFullSupport).value();
}

/// Restores the instruction set at the end of a test.
class InstructionSetGuard {
public:
    InstructionSetGuard() = default;
    InstructionSetGuard(const InstructionSetGuard&) = delete;
    InstructionSetGuard& operator=(const InstructionSetGuard&) = delete;

    ~InstructionSetGuard() {
        excgrid::UseInstructionSet(saved_);
    }

private:
    InstructionSet saved_ = excgrid::UsedInstructionSet();
};

std::uint64_t Bits(double value) {
    return std::bit_cast<std::uint64_t>(value);
}

} // namespace

TEST(ArraysTest, TheColumnsAreCounted) {
    EXPECT_EQ(excgrid::ArrayColumnCount(2, 1), 3u);
    EXPECT_EQ(excgrid::ArrayColumnCount(5, 2), 21u);
    EXPECT_EQ(excgrid::ArrayColumnCount(7, 3), 120u);

    for (const std::size_t m : {1u, 2u, 3u, 5u, 7u})
    {
        std::size_t next = m + 1;

        for (std::size_t i = 0; i < m; ++i)
        {
            for (std::size_t j = i; j < m; ++j)
            {
                EXPECT_EQ(excgrid::ArrayColumn(m, i, j), next++);
            }
        }

        for (std::size_t k = 0; k < m; ++k)
        {
            for (std::size_t j = 0; j <= k; ++j)
            {
                for (std::size_t i = 0; i <= j; ++i)
                {
                    EXPECT_EQ(excgrid::ArrayColumn(m, i, j, k), next++);
                }
            }
        }

        EXPECT_EQ(next, excgrid::ArrayColumnCount(m, 3));
    }
}

TEST(ArraysTest, EveryInstructionSetGivesTheSameBits) {
    const InstructionSetGuard guard;
    constexpr std::size_t kCount = 61;
    const Table points = RandomPoints(kCount, true);

    for (const std::string_view name : excgrid::FunctionalNames())
    {
        const auto& functional = Find(name);
        const std::size_t m = functional.RequiredMask().ActiveCount();
        const std::size_t columns = excgrid::ArrayColumnCount(m, 3);
        Table reference(columns, kCount);
        ASSERT_TRUE(excgrid::UseInstructionSet(InstructionSet::kBaseline));
        ASSERT_EQ(excgrid::EvaluateOpenShellArrays(
                      functional, points.Inputs(m), reference.Outputs(), kCount, 3),
                  KernelStatus::kOk);

        for (const InstructionSet set : kSets)
        {
            if (!excgrid::UseInstructionSet(set))
            {
                continue;
            }

            for (int order = 1; order <= 3; ++order)
            {
                Table result(excgrid::ArrayColumnCount(m, order), kCount);
                ASSERT_EQ(excgrid::EvaluateOpenShellArrays(
                              functional, points.Inputs(m), result.Outputs(), kCount, order),
                          KernelStatus::kOk);

                for (std::size_t i = 0; i < kCount * excgrid::ArrayColumnCount(m, order); ++i)
                {
                    ASSERT_EQ(Bits(result.Data()[i]), Bits(reference.Data()[i]))
                        << name << " " << excgrid::DescribeInstructionSet(set) << " order " << order
                        << " column " << i / kCount << " point " << i % kCount;
                }
            }
        }
    }
}

TEST(ArraysTest, TheHeadersGiveTheBitsOfTheLibrary) {
    constexpr std::size_t kCount = 21;
    const Table points = RandomPoints(kCount, true);

    for (const std::string_view name : {"pbe0", "b3lyp", "r2scan"})
    {
        const auto& functional = Find(name);
        const std::size_t m = functional.RequiredMask().ActiveCount();
        const std::size_t columns = excgrid::ArrayColumnCount(m, 2);
        Table library(columns, kCount);
        Table header(columns, kCount);
        ASSERT_EQ(excgrid::EvaluateOpenShellArrays(
                      functional, points.Inputs(m), library.Outputs(), kCount, 2),
                  KernelStatus::kOk);
        ASSERT_TRUE(excgrid::vector::VisitCommonFunctional(name, [&](const auto& object) {
            excgrid::vector::EvaluateOpenShell<2>(object,
                                                  points.Inputs(m).data(),
                                                  excgrid::vector::Block{header.Data(), kCount},
                                                  kCount);
        }));

        for (std::size_t i = 0; i < columns * kCount; ++i)
        {
            ASSERT_EQ(Bits(header.Data()[i]), Bits(library.Data()[i])) << name << " " << i;
        }
    }
}

TEST(ArraysTest, TheResultOfAPointDoesNotDependOnItsPlace) {
    // Counts around the widths of the vectors and the block size of the library.
    Table points = RandomPoints(300, true);
    const auto& functional = Find("pbe");
    Table all(21, 300);
    ASSERT_EQ(excgrid::EvaluateOpenShellArrays(functional, points.Inputs(5), all.Outputs(), 300, 2),
              KernelStatus::kOk);

    for (const std::size_t count : {0u, 1u, 2u, 3u, 5u, 7u, 8u, 9u, 15u, 17u, 127u, 129u, 257u})
    {
        for (const std::size_t first : {0u, 1u, 3u})
        {
            Table part(21, count + 1);
            std::vector<const double*> inputs = points.Inputs(5);

            for (const double*& input : inputs)
            {
                input += first;
            }

            ASSERT_EQ(
                excgrid::EvaluateOpenShellArrays(functional, inputs, part.Outputs(), count, 2),
                KernelStatus::kOk);

            for (std::size_t c = 0; c < 21; ++c)
            {
                for (std::size_t i = 0; i < count; ++i)
                {
                    ASSERT_EQ(Bits(part.At(c, i)), Bits(all.At(c, first + i))) << count << " " << c;
                }

                ASSERT_EQ(part.At(c, count), -7.0) << "a value after the last point was written";
            }
        }
    }
}

TEST(ArraysTest, TheArraysAgreeWithSinglePoints) {
    constexpr std::size_t kCount = 9;
    Table points = RandomPoints(kCount, true);

    for (const std::string_view name : excgrid::FunctionalNames())
    {
        const auto& functional = Find(name);
        const std::size_t m = functional.RequiredMask().ActiveCount();
        Table result(excgrid::ArrayColumnCount(m, 3), kCount);
        ASSERT_EQ(excgrid::EvaluateOpenShellArrays(
                      functional, points.Inputs(m), result.Outputs(), kCount, 3),
                  KernelStatus::kOk);

        for (std::size_t p = 0; p < kCount; ++p)
        {
            excgrid::PointInputs point;

            for (std::size_t q = 0; q < m; ++q)
            {
                point.Set(static_cast<excgrid::Component>(q), points.At(q, p));
            }

            excgrid::PointResult value;
            excgrid::PointSecondDerivativeMatrix second;
            excgrid::PointThirdDerivativeTensor third;
            ASSERT_EQ(functional.EvaluatePointMaterialising(point, value, second),
                      KernelStatus::kOk);
            EXPECT_EQ(result.At(0, p), value.exc) << name;

            for (std::size_t q = 0; q < m; ++q)
            {
                EXPECT_EQ(result.At(1 + q, p), value.first[q]) << name;
            }

            for (std::size_t k = 0; k < m * (m + 1) / 2; ++k)
            {
                EXPECT_EQ(result.At(1 + m + k, p), second.upper[k]) << name;
            }

            ASSERT_EQ(functional.EvaluatePointMaterialisingThirdDerivatives(point, value, third),
                      KernelStatus::kOk);

            for (std::size_t k = 0; k < m * (m + 1) * (m + 2) / 6; ++k)
            {
                EXPECT_EQ(result.At(excgrid::ArrayColumnCount(m, 2) + k, p), third.upper[k])
                    << name;
            }
        }
    }
}

// Without polarisation rhoA = rhoB = n/2, sigmaAa = sigmaAb = sigmaBb = gamma/4 and
// tauA = tauB = tau/2, so a derivative by n is the mean of those by rhoA and rhoB, and so on.
TEST(ArraysTest, TheClosedShellFormIsTheOpenShellFormAtEqualSpins) {
    constexpr std::size_t kCount = 40;
    Table spins = RandomPoints(kCount, false);
    Table totals(3, kCount);

    for (std::size_t i = 0; i < kCount; ++i)
    {
        totals.At(0, i) = 2.0 * spins.At(0, i);
        totals.At(1, i) = 4.0 * spins.At(2, i);
        totals.At(2, i) = 2.0 * spins.At(5, i);
    }

    // For every quantity of a closed shell: the spin quantities and d(spin)/d(total).
    const std::vector<std::vector<std::size_t>> parts{{0, 1}, {2, 3, 4}, {5, 6}};
    const std::array<double, 3> weight{0.5, 0.25, 0.5};

    for (const std::string_view name : excgrid::FunctionalNames())
    {
        const auto& functional = Find(name);
        const std::size_t m = functional.RequiredMask().ActiveCount();
        const std::size_t k = m == 2 ? 1 : (m == 5 ? 2 : 3);
        Table open(excgrid::ArrayColumnCount(m, 3), kCount);
        Table closed(excgrid::ArrayColumnCount(k, 3), kCount);
        ASSERT_EQ(excgrid::EvaluateOpenShellArrays(
                      functional, spins.Inputs(m), open.Outputs(), kCount, 3),
                  KernelStatus::kOk);
        ASSERT_EQ(excgrid::EvaluateClosedShellArrays(
                      functional, totals.Inputs(k), closed.Outputs(), kCount, 3),
                  KernelStatus::kOk);

        for (std::size_t p = 0; p < kCount; ++p)
        {
            const double energy = open.At(0, p);
            EXPECT_NEAR(closed.At(0, p), energy, 4e-14 * std::abs(energy)) << name;

            // Compares quantity * derivative, so that all entries have the size of the energy.
            for (std::size_t a = 0; a < k; ++a)
            {
                double first = 0.0;

                for (const std::size_t i : parts[a])
                {
                    first += weight[a] * open.At(1 + i, p);
                }

                const double scaleA = totals.At(a, p) / std::abs(energy);
                EXPECT_NEAR(closed.At(1 + a, p) * scaleA, first * scaleA, 2e-12) << name << a;

                for (std::size_t b = a; b < k; ++b)
                {
                    double second = 0.0;

                    for (const std::size_t i : parts[a])
                    {
                        for (const std::size_t j : parts[b])
                        {
                            second +=
                                weight[a] * weight[b] *
                                open.At(excgrid::ArrayColumn(m, std::min(i, j), std::max(i, j)), p);
                        }
                    }

                    const double scaleB = scaleA * totals.At(b, p);
                    EXPECT_NEAR(closed.At(excgrid::ArrayColumn(k, a, b), p) * scaleB,
                                second * scaleB,
                                2e-10)
                        << name << a << b;

                    for (std::size_t c = b; c < k; ++c)
                    {
                        double third = 0.0;

                        for (const std::size_t i : parts[a])
                        {
                            for (const std::size_t j : parts[b])
                            {
                                for (const std::size_t l : parts[c])
                                {
                                    std::array<std::size_t, 3> order{i, j, l};
                                    std::sort(order.begin(), order.end());
                                    third += weight[a] * weight[b] * weight[c] *
                                             open.At(excgrid::ArrayColumn(
                                                         m, order[0], order[1], order[2]),
                                                     p);
                                }
                            }
                        }

                        const double scaleC = scaleB * totals.At(c, p);
                        EXPECT_NEAR(closed.At(excgrid::ArrayColumn(k, a, b, c), p) * scaleC,
                                    third * scaleC,
                                    2e-8)
                            << name << a << b << c;
                    }
                }
            }
        }
    }
}

TEST(ArraysTest, DensitiesBelowTheLimitGiveZero) {
    for (const std::string_view name : excgrid::FunctionalNames())
    {
        const auto& functional = Find(name);
        const std::size_t m = functional.RequiredMask().ActiveCount();
        Table points(7, 3);

        for (std::size_t q = 0; q < 7; ++q)
        {
            points.At(q, 0) = 0.0;
            points.At(q, 1) = q < 2 ? 3e-16 : 1e-40;
            points.At(q, 2) = q < 2 ? 1e-300 : 0.0;
        }

        Table result(excgrid::ArrayColumnCount(m, 3), 3);
        ASSERT_EQ(
            excgrid::EvaluateOpenShellArrays(functional, points.Inputs(m), result.Outputs(), 3, 3),
            KernelStatus::kOk);

        for (std::size_t i = 0; i < 3 * excgrid::ArrayColumnCount(m, 3); ++i)
        {
            EXPECT_EQ(result.Data()[i], 0.0) << name << " " << i;
        }
    }
}

TEST(ArraysTest, ResultsAreFiniteAtTheEdgesOfTheDomain) {
    // Zero gradients, zero tau, one spin only, tiny and very large densities.
    std::vector<std::array<double, 7>> rows;

    for (const double rho : {1.1e-15, 1e-12, 1e-6, 1.0, 1e4, 1e7})
    {
        for (const double s : {0.0, 1e-3, 1.0, 1e3})
        {
            const double g = s * std::pow(rho, 4.0 / 3.0);
            const double tau = g * g / (8.0 * rho);
            rows.push_back({rho, rho, g * g, g * g, g * g, tau, tau});
            rows.push_back({rho, rho, g * g, -g * g, g * g, tau, tau});
            rows.push_back({rho, 0.0, g * g, 0.0, 0.0, tau, 0.0});
            rows.push_back({0.0, rho, 0.0, 0.0, g * g, 0.0, tau});
            rows.push_back({rho, 1e-3 * rho, g * g, 0.0, 0.0, 2.0 * tau, 0.0});
        }
    }

    Table points(7, rows.size());

    for (std::size_t i = 0; i < rows.size(); ++i)
    {
        for (std::size_t q = 0; q < 7; ++q)
        {
            points.At(q, i) = rows[i][q];
        }
    }

    for (const std::string_view name : excgrid::FunctionalNames())
    {
        const auto& functional = Find(name);
        const std::size_t m = functional.RequiredMask().ActiveCount();
        const std::size_t columns = excgrid::ArrayColumnCount(m, 2);
        Table result(columns, rows.size());
        ASSERT_EQ(excgrid::EvaluateOpenShellArrays(
                      functional, points.Inputs(m), result.Outputs(), rows.size(), 2),
                  KernelStatus::kOk);

        for (std::size_t c = 0; c < columns; ++c)
        {
            for (std::size_t i = 0; i < rows.size(); ++i)
            {
                EXPECT_TRUE(std::isfinite(result.At(c, i)))
                    << name << " column " << c << " rhoA " << rows[i][0] << " rhoB " << rows[i][1]
                    << " sigmaAa " << rows[i][2] << " sigmaAb " << rows[i][3];
            }
        }
    }
}

TEST(ArraysTest, ANumberThatIsNotANumberIsPassedOn) {
    for (const std::string_view name : excgrid::FunctionalNames())
    {
        const auto& functional = Find(name);
        const std::size_t m = functional.RequiredMask().ActiveCount();

        for (std::size_t q = 0; q < m; ++q)
        {
            Table points = RandomPoints(3, true);
            points.At(q, 1) = std::numeric_limits<double>::quiet_NaN();
            Table result(1 + m, 3);
            ASSERT_EQ(excgrid::EvaluateOpenShellArrays(
                          functional, points.Inputs(m), result.Outputs(), 3, 1),
                      KernelStatus::kOk);
            EXPECT_TRUE(std::isfinite(result.At(0, 0))) << name;
            EXPECT_TRUE(std::isfinite(result.At(0, 2))) << name;

            // Exchange does not read sigmaAb, TPSS-like exchange may ignore a part of tau, and
            // three functionals read tau and no gradient.
            const bool isRead = std::isnan(result.At(0, 1));
            const bool isGradientUnused =
                q >= 2 && (name == "lta_x" || name == "hlta_x" || name == "tlda_x");
            EXPECT_TRUE(isRead || q == 3 || q >= 5 || isGradientUnused) << name << " " << q;
        }
    }
}

TEST(ArraysTest, ANullAddressSkipsAColumn) {
    const Table points = RandomPoints(20, true);
    Table all(6, 20);
    Table some(6, 20);
    std::vector<double*> columns = some.Outputs();
    columns[0] = nullptr;
    columns[4] = nullptr;
    ASSERT_EQ(
        excgrid::EvaluateOpenShellArrays(Find("b3lyp"), points.Inputs(5), all.Outputs(), 20, 1),
        KernelStatus::kOk);
    ASSERT_EQ(excgrid::EvaluateOpenShellArrays(Find("b3lyp"), points.Inputs(5), columns, 20, 1),
              KernelStatus::kOk);

    for (std::size_t c = 0; c < 6; ++c)
    {
        for (std::size_t i = 0; i < 20; ++i)
        {
            EXPECT_EQ(some.At(c, i), c == 0 || c == 4 ? -7.0 : all.At(c, i));
        }
    }
}

TEST(ArraysTest, WrongRequestsAreRefused) {
    const Table points = RandomPoints(4, true);
    Table result(21, 4);
    const auto& pbe = Find("pbe");
    const std::vector<double*> first(result.Outputs().begin(), result.Outputs().begin() + 6);
    EXPECT_EQ(excgrid::EvaluateOpenShellArrays(pbe, points.Inputs(2), first, 4, 1),
              KernelStatus::kRefusedUnsupportedCombination);
    EXPECT_EQ(excgrid::EvaluateOpenShellArrays(pbe, points.Inputs(5), result.Outputs(), 4, 1),
              KernelStatus::kRefusedUnsupportedCombination);
    EXPECT_EQ(excgrid::EvaluateOpenShellArrays(pbe, points.Inputs(5), first, 4, 0),
              KernelStatus::kRefusedUnsupportedCombination);
    EXPECT_EQ(excgrid::EvaluateOpenShellArrays(pbe, points.Inputs(5), first, 4, 4),
              KernelStatus::kRefusedUnsupportedCombination);
    EXPECT_EQ(excgrid::EvaluateClosedShellArrays(pbe, points.Inputs(5), first, 4, 1),
              KernelStatus::kRefusedUnsupportedCombination);
}

TEST(ArraysTest, TheInstructionSetsAreNamedAndChosen) {
    const InstructionSetGuard guard;
    EXPECT_EQ(excgrid::DescribeInstructionSet(InstructionSet::kBaseline), "baseline");
    EXPECT_EQ(excgrid::DescribeInstructionSet(InstructionSet::kAvx2), "avx2");
    EXPECT_EQ(excgrid::DescribeInstructionSet(InstructionSet::kAvx512), "avx512");
    EXPECT_TRUE(excgrid::SupportsInstructionSet(InstructionSet::kBaseline));
    EXPECT_FALSE(excgrid::SupportsInstructionSet(static_cast<InstructionSet>(9)));
    EXPECT_TRUE(excgrid::SupportsInstructionSet(excgrid::UsedInstructionSet()));

    for (const InstructionSet set : kSets)
    {
        const InstructionSet before = excgrid::UsedInstructionSet();
        EXPECT_EQ(excgrid::UseInstructionSet(set), excgrid::SupportsInstructionSet(set));
        EXPECT_EQ(excgrid::UsedInstructionSet(),
                  excgrid::SupportsInstructionSet(set) ? set : before);
    }
}
