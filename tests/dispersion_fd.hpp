#pragma once

// Finite-difference and sum-rule helpers for the dispersion tests.
//
// The gradient reference is a Richardson central difference of the energy:
// with D(h) the central difference at step h, (4 D(h) - D(2h)) / 3 cancels the
// h^2 term and leaves O(h^4). The Hessian reference is the same combination
// applied to an analytic gradient. The sum rules are the ones an isolated
// molecule's derivative must satisfy: the gradient sums to zero (net force)
// and its first moment sums to zero (torque).

#include "excgrid/d4.hpp"
#include "excgrid/geometry.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <span>
#include <vector>

namespace excgrid::test {

/// One gradient: three Cartesian components per atom, in the geometry's order.
using Gradient = std::vector<std::array<double, 3>>;

/// A geometry's energy, in Hartree.
using EnergyFunction = std::function<Result<double>(const Geometry&)>;

/// A geometry's coordinate gradient, in Hartree/Bohr.
using GradientFunction = std::function<Result<Gradient>(const Geometry&)>;

/// The geometry with one Cartesian component displaced.
/// \param geometry The base geometry.
/// \param atom The atom index.
/// \param direction The Cartesian direction (0, 1, 2).
/// \param delta The displacement, Bohr.
/// \returns The displaced copy.
inline Geometry Displaced(const Geometry& geometry, std::size_t atom, int direction,
                          double delta) {
    Geometry moved = geometry;
    moved.atoms[atom].position[direction] += delta;
    return moved;
}

/// The Richardson central-difference gradient of an energy.
/// \param geometry The molecule.
/// \param energy The energy function, in Hartree.
/// \param step The smaller step, Bohr; the second step is twice it.
/// \returns The gradient, or kInvalidArgument when the energy refuses a displaced geometry.
inline Result<Gradient> EnergyGradient(const Geometry& geometry, const EnergyFunction& energy,
                                       double step) {
    const std::size_t count = geometry.atoms.size();
    Gradient gradient(count, {0.0, 0.0, 0.0});

    for (std::size_t atom = 0; atom < count; ++atom)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            const auto value = [&](double delta) -> Result<double> {
                return energy(Displaced(geometry, atom, direction, delta));
            };

            const Result<double> plus = value(step);
            const Result<double> minus = value(-step);
            const Result<double> widePlus = value(2.0 * step);
            const Result<double> wideMinus = value(-2.0 * step);

            if (!plus || !minus || !widePlus || !wideMinus)
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }

            const double narrow = (*plus - *minus) / (2.0 * step);
            const double wide = (*widePlus - *wideMinus) / (4.0 * step);
            gradient[atom][direction] = (4.0 * narrow - wide) / 3.0;
        }
    }

    return gradient;
}

/// The Richardson central-difference Hessian of an analytic gradient.
/// \param geometry The molecule.
/// \param gradient The analytic gradient function, in Hartree/Bohr.
/// \param step The smaller step, Bohr; the second step is twice it.
/// \returns The row-major 3N x 3N Hessian, or kInvalidArgument when the gradient refuses.
inline Result<std::vector<double>> GradientHessian(const Geometry& geometry,
                                                   const GradientFunction& gradient,
                                                   double step) {
    const std::size_t count = geometry.atoms.size();
    const std::size_t dimension = 3 * count;
    std::vector<double> hessian(dimension * dimension, 0.0);

    for (std::size_t atom = 0; atom < count; ++atom)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            const std::size_t column = 3 * atom + static_cast<std::size_t>(direction);
            const auto value = [&](double delta) -> Result<Gradient> {
                return gradient(Displaced(geometry, atom, direction, delta));
            };

            const Result<Gradient> plus = value(step);
            const Result<Gradient> minus = value(-step);
            const Result<Gradient> widePlus = value(2.0 * step);
            const Result<Gradient> wideMinus = value(-2.0 * step);

            if (!plus || !minus || !widePlus || !wideMinus)
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }

            for (std::size_t row = 0; row < dimension; ++row)
            {
                const std::size_t source = row / 3;
                const std::size_t component = row % 3;
                const double narrow =
                    ((*plus)[source][component] - (*minus)[source][component]) / (2.0 * step);
                const double wide = ((*widePlus)[source][component]
                                     - (*wideMinus)[source][component]) / (4.0 * step);
                hessian[row * dimension + column] = (4.0 * narrow - wide) / 3.0;
            }
        }
    }

    return hessian;
}

/// The largest absolute difference between two gradients.
/// \param left The first gradient.
/// \param right The second, of the same atom count.
/// \returns The maximum |left - right|, Hartree/Bohr.
inline double MaxDifference(const Gradient& left, const Gradient& right) {
    double largest = 0.0;

    for (std::size_t atom = 0; atom < left.size(); ++atom)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            largest = std::max(largest, std::abs(left[atom][direction]
                                                 - right[atom][direction]));
        }
    }

    return largest;
}

/// The largest absolute entry of a flat array.
/// \param values The entries.
/// \returns The maximum |value|.
inline double MaxAbsolute(std::span<const double> values) {
    double largest = 0.0;
    for (double value : values)
    {
        largest = std::max(largest, std::abs(value));
    }
    return largest;
}

/// The net-force sum of a gradient: the sum over atoms, component by component.
/// \param gradient The gradient, Hartree/Bohr.
/// \returns The summed 3-vector, Hartree/Bohr; zero to rounding for an isolated molecule.
inline std::array<double, 3> NetForce(const Gradient& gradient) {
    std::array<double, 3> total{0.0, 0.0, 0.0};
    for (const std::array<double, 3>& atom : gradient)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            total[direction] += atom[direction];
        }
    }
    return total;
}

/// The torque about a point: sum_a (R_a - origin) x g_a.
/// \param geometry The molecule.
/// \param gradient The gradient, Hartree/Bohr.
/// \param origin The reference point, Bohr.
/// \returns The torque 3-vector; zero to rounding for an isolated molecule.
inline std::array<double, 3> Torque(const Geometry& geometry, const Gradient& gradient,
                                    const std::array<double, 3>& origin) {
    std::array<double, 3> total{0.0, 0.0, 0.0};

    for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
    {
        const std::array<double, 3>& position = geometry.atoms[atom].position;
        const std::array<double, 3>& force = gradient[atom];
        const std::array<double, 3> arm{position[0] - origin[0], position[1] - origin[1],
                                        position[2] - origin[2]};
        total[0] += arm[1] * force[2] - arm[2] * force[1];
        total[1] += arm[2] * force[0] - arm[0] * force[2];
        total[2] += arm[0] * force[1] - arm[1] * force[0];
    }

    return total;
}

/// The frozen-charge D4 gradient: the interatomic-distance derivative with the
/// pair coefficients held at the geometry's values.
///
/// This is the tier the consumer ships today. It is not the derivative of the
/// D4 energy, because C6, C8 and the damping radius are themselves functions
/// of the geometry; the tests keep it to check that a frozen-charge
/// implementation fails the energy's finite difference.
/// \param geometry The molecule.
/// \param parameters The functional's parameter set.
/// \returns The gradient, or the pair list's refusal.
inline Result<Gradient> FrozenChargeD4Gradient(const Geometry& geometry,
                                               const D4Parameters& parameters) {
    Result<std::vector<D4TwoBodyPair>> pairs = D4TwoBodyPairs(geometry, parameters);

    if (!pairs.has_value())
    {
        return std::unexpected(pairs.error());
    }

    Gradient gradient(geometry.atoms.size(), {0.0, 0.0, 0.0});

    for (const D4TwoBodyPair& pair : *pairs)
    {
        const std::array<double, 3>& first = geometry.atoms[pair.first].position;
        const std::array<double, 3>& second = geometry.atoms[pair.second].position;
        const double dx = first[0] - second[0];
        const double dy = first[1] - second[1];
        const double dz = first[2] - second[2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        const double r = std::sqrt(r2);

        if (!(r > 0.0))
        {
            continue;
        }

        const double r6 = r2 * r2 * r2;
        const double r8 = r6 * r2;
        const double radius6 = std::pow(pair.radius, 6.0);
        const double radius8 = radius6 * pair.radius * pair.radius;
        const double denominator6 = r6 + radius6;
        const double denominator8 = r8 + radius8;
        const double radial = 6.0 * parameters.s6 * pair.c6 * (r6 / r2)
                                  / (denominator6 * denominator6)
                              + 8.0 * parameters.s8 * pair.c8 * r6
                                    / (denominator8 * denominator8);

        const std::array<double, 3> displacement{dx, dy, dz};

        for (int direction = 0; direction < 3; ++direction)
        {
            const double term = radial * displacement[direction];
            gradient[pair.first][direction] += term;
            gradient[pair.second][direction] -= term;
        }
    }

    return gradient;
}

} // namespace excgrid::test
