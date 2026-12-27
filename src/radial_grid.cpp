#include "excgrid/grid.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

namespace excgrid {

namespace {

// The Murray-Handy-Laming substitution (Mol. Phys. 78 (1993) 997):
//     r(q) = alpha (q / (1 - q))^m,   q_i = i / N,   N = pointCount + 1.
void BuildMurrayHandyLaming(std::size_t pointCount,
                            double alpha,
                            std::size_t exponent,
                            std::vector<double>& points,
                            std::vector<double>& weights) {
    const double step = 1.0 / static_cast<double>(pointCount + 1);
    const double m = static_cast<double>(exponent);

    for (std::size_t i = 1; i <= pointCount; ++i)
    {
        const double q = static_cast<double>(i) * step;
        const double ratio = q / (1.0 - q);
        const double r = alpha * std::pow(ratio, m);
        // dr/dq = alpha m q^(m-1) / (1 - q)^(m+1); the trapezoidal weight is dr/dq * step.
        const double jacobian = alpha * m * std::pow(q, m - 1.0) * std::pow(1.0 - q, -(m + 1.0));

        points.push_back(r);
        weights.push_back(jacobian * step);
    }
}

// The Treutler-Ahlrichs M4 map (J. Chem. Phys. 102 (1995) 346), unit scale:
//     x_i = cos(theta_i), theta_i = i pi / (N + 1), i = 1..N,
//     r(x) = (1 / ln 2) (1 + x)^(3/5) ln(2 / (1 - x)).
// The half-angle forms 1 + x = 2 cos^2(theta/2), 1 - x = 2 sin^2(theta/2)
// avoid cancellation at both ends.  The nodes are stored innermost first,
// i = N down to 1.
void BuildTreutlerAhlrichsM4(std::size_t pointCount,
                             std::vector<double>& points,
                             std::vector<double>& weights) {
    const double step = std::numbers::pi / static_cast<double>(pointCount + 1);
    const double inverseLogTwo = 1.0 / std::log(2.0);

    for (std::size_t k = 1; k <= pointCount; ++k)
    {
        const std::size_t i = pointCount + 1 - k;
        const double theta = static_cast<double>(i) * step;
        const double sinHalf = std::sin(0.5 * theta);
        const double cosHalf = std::cos(0.5 * theta);
        const double onePlusX = 2.0 * cosHalf * cosHalf;
        const double oneMinusX = 2.0 * sinHalf * sinHalf;
        // ln(2 / (1 - x)) = ln(1 / sin^2(theta / 2)) = -2 ln(sin(theta / 2)).
        const double logTerm = -2.0 * std::log(sinHalf);
        const double power = std::pow(onePlusX, 0.6);
        const double r = inverseLogTwo * power * logTerm;
        // dr/dx = (1/ln 2)(1+x)^0.6 [0.6 ln(2/(1-x))/(1+x) + 1/(1-x)].
        const double drDx =
            inverseLogTwo * power * (0.6 * logTerm / onePlusX + 1.0 / oneMinusX);
        // x = cos(theta), dx = -sin(theta) dtheta; the trapezoidal rule on
        // [0, pi] has step pi/(N+1) and weight step * sin(theta) * dr/dx.
        const double sineTheta = 2.0 * sinHalf * cosHalf;
        const double weight = step * sineTheta * drDx;

        points.push_back(r);
        weights.push_back(weight);
    }
}

} // namespace

Result<RadialGrid> RadialGrid::Create(std::size_t pointCount,
                                      double alpha,
                                      std::size_t exponent,
                                      RadialMap map) {
    if (pointCount == 0 || pointCount == std::numeric_limits<std::size_t>::max())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    std::vector<double> points;
    std::vector<double> weights;
    points.reserve(pointCount);
    weights.reserve(pointCount);

    switch (map)
    {
    case RadialMap::kMurrayHandyLaming:
        if (exponent == 0 || !(alpha > 0.0) || !std::isfinite(alpha))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
        BuildMurrayHandyLaming(pointCount, alpha, exponent, points, weights);
        if (points.size() != pointCount || weights.size() != pointCount)
        {
            return std::unexpected(ErrorCode::kNumericalFailure);
        }
        for (std::size_t i = 0; i < pointCount; ++i)
        {
            if (!std::isfinite(points[i]) || !std::isfinite(weights[i]) ||
                !(points[i] > 0.0) || !(weights[i] > 0.0))
            {
                return std::unexpected(ErrorCode::kNumericalFailure);
            }
        }
        break;
    case RadialMap::kTreutlerAhlrichsM4:
        BuildTreutlerAhlrichsM4(pointCount, points, weights);
        break;
    default:
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    return RadialGrid(std::move(points), std::move(weights));
}

RadialGrid::RadialGrid(std::vector<double> points, std::vector<double> weights) noexcept :
    _points(std::move(points)), _weights(std::move(weights)) {}

} // namespace excgrid
