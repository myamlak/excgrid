#pragma once

// Random points with all properties of a spin density, for measurements.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

namespace excgrid::measure {

/// The most quantities of a point.
inline constexpr std::size_t kMostQuantities = 7;

/// Columns of random numbers in the order of Component, or n, gamma, tau.
struct RandomPoints {
    std::array<std::vector<double>, kMostQuantities> columns; ///< One array per quantity.
    std::array<const double*, kMostQuantities> addresses{}; ///< Their addresses.
};

/// Makes points between 1e-10 and 1e3 electrons per cubic Bohr, evenly distributed in the
/// logarithm, with a reduced gradient s from 0 to 5 and every polarisation. The kinetic
/// energy density lies between its lower limit |grad rho|^2 / (8 rho) and that plus five
/// times the value of the uniform electron gas.
/// \param count The number of points.
/// \param isPolarized Spin quantities, or those of the total density.
/// \param seed The seed of the generator.
inline RandomPoints MakeRandomPoints(std::size_t count, bool isPolarized, unsigned seed = 1) {
    // Own conversion to doubles: the distributions of the standard library differ.
    std::mt19937_64 generator(seed);
    const auto uniform = [&] { return static_cast<double>(generator() >> 11U) * 0x1p-53; };
    constexpr double kUniformGas = 4.557799872345596; // (3/10) (6 pi^2)^(2/3).
    constexpr double kGradient = 7.795554179441509; // 2 (6 pi^2)^(1/3).
    RandomPoints points;

    for (auto& column : points.columns)
    {
        column.resize(count);
    }

    for (std::size_t i = 0; i < count; ++i)
    {
        const double rhoA = std::exp(-23.0 + 30.0 * uniform());
        const double share = uniform();
        const double rhoB = isPolarized ? rhoA * std::max(share * share, 1e-6) : rhoA;
        const double sA = 5.0 * uniform() * uniform();
        const double sB = isPolarized ? 5.0 * uniform() * uniform() : sA;
        const double cosine = isPolarized ? 2.0 * uniform() - 1.0 : 1.0;
        const double excessA = 5.0 * uniform();
        const double excessB = isPolarized ? 5.0 * uniform() : excessA;
        const double gradientA = kGradient * sA * rhoA * std::cbrt(rhoA);
        const double gradientB = kGradient * sB * rhoB * std::cbrt(rhoB);
        const auto tau = [&](double rho, double gradient, double excess) {
            const double root = std::cbrt(rho);
            return gradient * gradient / (8.0 * rho) + excess * kUniformGas * rho * root * root;
        };
        auto& column = points.columns;

        if (isPolarized)
        {
            const std::array<double, kMostQuantities> point{rhoA,
                                                            rhoB,
                                                            gradientA * gradientA,
                                                            gradientA * gradientB * cosine,
                                                            gradientB * gradientB,
                                                            tau(rhoA, gradientA, excessA),
                                                            tau(rhoB, gradientB, excessB)};

            for (std::size_t q = 0; q < kMostQuantities; ++q)
            {
                column[q][i] = point[q];
            }
        } else
        {
            column[0][i] = 2.0 * rhoA;
            column[1][i] = 4.0 * gradientA * gradientA;
            column[2][i] = 2.0 * tau(rhoA, gradientA, excessA);
        }
    }

    for (std::size_t q = 0; q < kMostQuantities; ++q)
    {
        points.addresses[q] = points.columns[q].data();
    }

    return points;
}

} // namespace excgrid::measure
