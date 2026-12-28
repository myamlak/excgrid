#include "grid_symmetry.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>

namespace excgrid::internal {

namespace {

using Vector = std::array<double, 3>;
using Matrix = std::array<double, 9>; // Row by row.

constexpr Matrix kIdentity = {1, 0, 0, 0, 1, 0, 0, 0, 1};
constexpr double kMatrixTolerance = 1e-6; // Between elements of two operations.
constexpr double kNodeTolerance = 1e-9; // Between coordinates of two angular nodes.
constexpr std::size_t kMaxOperations = 240;

Vector Apply(const Matrix& m, const Vector& v) {
    return {m[0] * v[0] + m[1] * v[1] + m[2] * v[2],
            m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
            m[6] * v[0] + m[7] * v[1] + m[8] * v[2]};
}

Matrix Multiply(const Matrix& a, const Matrix& b) {
    Matrix c{};

    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            c[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
        }
    }

    return c;
}

Matrix Transpose(const Matrix& m) {
    return {m[0], m[3], m[6], m[1], m[4], m[7], m[2], m[5], m[8]};
}

bool Near(const Matrix& a, const Matrix& b, double tolerance) {
    for (std::size_t i = 0; i < 9; ++i)
    {
        if (!(std::abs(a[i] - b[i]) <= tolerance))
        {
            return false;
        }
    }

    return true;
}

Vector Cross(const Vector& a, const Vector& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

double Dot(const Vector& a, const Vector& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Vector Normalized(const Vector& v) {
    const double inverse = 1.0 / std::sqrt(Dot(v, v));

    return {v[0] * inverse, v[1] * inverse, v[2] * inverse};
}

// The matrix whose columns are the three vectors.
Matrix FromColumns(const Vector& a, const Vector& b, const Vector& c) {
    return {a[0], b[0], c[0], a[1], b[1], c[1], a[2], b[2], c[2]};
}

struct Axis {
    Vector direction;
    bool threefold;
};

// The rotation axis of an operation, or of its product with the inversion when
// it is improper (for a mirror this is the normal); none for the identity and
// the inversion.
std::optional<Axis> AxisOf(const Matrix& operation) {
    const Vector rowX = {operation[0], operation[1], operation[2]};
    const Vector rowY = {operation[3], operation[4], operation[5]};
    const Vector rowZ = {operation[6], operation[7], operation[8]};
    const double sign = Dot(rowX, Cross(rowY, rowZ)) < 0.0 ? -1.0 : 1.0;
    Matrix rotation = operation;

    for (double& element : rotation)
    {
        element *= sign;
    }

    const double trace = rotation[0] + rotation[4] + rotation[8]; // 1 + 2 cos(angle).

    if (trace > 3.0 - kMatrixTolerance)
    {
        return std::nullopt;
    }

    Vector direction = {rotation[7] - rotation[5],
                        rotation[2] - rotation[6],
                        rotation[3] - rotation[1]}; // 2 sin(angle) times the axis.

    if (Dot(direction, direction) < 1e-6)
    {
        // A half turn: R + 1 is twice the projector on the axis.
        double longest = 0.0;

        for (std::size_t column = 0; column < 3; ++column)
        {
            Vector candidate = {rotation[column], rotation[3 + column], rotation[6 + column]};
            candidate[column] += 1.0;

            if (Dot(candidate, candidate) > longest)
            {
                longest = Dot(candidate, candidate);
                direction = candidate;
            }
        }
    }

    return Axis{Normalized(direction), std::abs(trace) < kMatrixTolerance};
}

// Some unit vector perpendicular to the axis.
Vector Perpendicular(const Vector& axis) {
    std::size_t smallest = 0;

    for (std::size_t k = 1; k < 3; ++k)
    {
        if (std::abs(axis[k]) < std::abs(axis[smallest]) - kMatrixTolerance)
        {
            smallest = k;
        }
    }

    Vector unit{};
    unit[smallest] = 1.0;

    return Normalized(Cross(axis, unit));
}

// The orientation that puts `axis` on the z axis of the rule and `side` on x.
Matrix AlongZ(const Vector& axis, const Vector& side) {
    return FromColumns(side, Cross(axis, side), axis);
}

// The orientation that puts `axis` on the diagonal (1, 1, 1) of the rule and
// `side` on (1, -1, 0), which is where an octahedral rule has a threefold axis
// with a twofold axis across it.
Matrix AlongDiagonal(const Vector& axis, const Vector& side) {
    const Vector diagonal = Normalized({1.0, 1.0, 1.0});
    const Vector across = Normalized({1.0, -1.0, 0.0});

    return Multiply(FromColumns(axis, side, Cross(axis, side)),
                    Transpose(FromColumns(diagonal, across, Cross(diagonal, across))));
}

// The operation seen from an oriented rule, when it is one of the 48 of the
// octahedral group, which are the matrices with one element of +1 or -1 in each
// row and column.
std::optional<Matrix> OctahedralOperation(const Matrix& operation, const Matrix& orientation) {
    const Matrix local = Multiply(Transpose(orientation), Multiply(operation, orientation));
    Matrix rounded{};

    for (std::size_t i = 0; i < 9; ++i)
    {
        rounded[i] = std::round(local[i]);
    }

    return Near(local, rounded, kMatrixTolerance) ? std::optional<Matrix>(rounded) : std::nullopt;
}

std::vector<Matrix> OctahedralSubgroup(std::span<const Matrix> operations,
                                       const Matrix& orientation) {
    std::vector<Matrix> subgroup;

    for (const Matrix& operation : operations)
    {
        if (const std::optional<Matrix> local = OctahedralOperation(operation, orientation))
        {
            subgroup.push_back(*local);
        }
    }

    return subgroup;
}

// Turns the atom's rule so that as many site operations as possible belong to
// the octahedral group, whose operations map every Lebedev rule to itself. The
// rule stays as it is unless another orientation keeps more of them.
void OrientRule(std::span<const Matrix> operations, AtomSymmetry& atom) {
    atom.siteOperations = OctahedralSubgroup(operations, kIdentity);

    if (atom.siteOperations.size() == operations.size())
    {
        return;
    }

    std::vector<Axis> axes;

    for (const Matrix& operation : operations)
    {
        const std::optional<Axis> axis = AxisOf(operation);

        if (axis && std::none_of(axes.begin(), axes.end(), [&](const Axis& known) {
                return std::abs(std::abs(Dot(known.direction, axis->direction)) - 1.0) <
                           kMatrixTolerance &&
                       known.threefold == axis->threefold;
            }))
        {
            axes.push_back(*axis);
        }
    }

    const auto consider = [&](const Matrix& orientation) {
        std::vector<Matrix> subgroup = OctahedralSubgroup(operations, orientation);

        if (subgroup.size() > atom.siteOperations.size())
        {
            atom.siteOperations = std::move(subgroup);
            atom.orientation = orientation;
            atom.oriented = true;
        }
    };

    for (const Axis& axis : axes)
    {
        const auto place = [&](const Vector& side) {
            consider(AlongZ(axis.direction, side));

            if (axis.threefold)
            {
                consider(AlongDiagonal(axis.direction, side));
            }
        };

        for (const Axis& other : axes)
        {
            const double overlap = Dot(axis.direction, other.direction);

            if (std::abs(overlap) < kMatrixTolerance)
            {
                place(Normalized({other.direction[0] - overlap * axis.direction[0],
                                  other.direction[1] - overlap * axis.direction[1],
                                  other.direction[2] - overlap * axis.direction[2]}));
            }
        }

        place(Perpendicular(axis.direction));
    }
}

// The atom to which the operation maps atom `a`, or the atom count.
std::size_t ImageOf(const Geometry& geometry,
                    const GridSymmetry& symmetry,
                    const Matrix& operation,
                    std::size_t a) {
    const Vector& position = geometry.atoms[a].position;
    const Vector& center = symmetry.center;
    const Vector turned = Apply(
        operation, {position[0] - center[0], position[1] - center[1], position[2] - center[2]});

    for (std::size_t b = 0; b < geometry.atoms.size(); ++b)
    {
        const Vector& other = geometry.atoms[b].position;
        const Vector gap = {turned[0] + center[0] - other[0],
                            turned[1] + center[1] - other[1],
                            turned[2] + center[2] - other[2]};

        if (geometry.atoms[b].atomicNumber == geometry.atoms[a].atomicNumber &&
            Dot(gap, gap) <= symmetry.tolerance * symmetry.tolerance)
        {
            return b;
        }
    }

    return geometry.atoms.size();
}

// Whether the matrices are orthogonal and the product of any two is among them.
bool IsGroup(std::span<const Matrix> operations) {
    for (const Matrix& operation : operations)
    {
        if (!Near(Multiply(operation, Transpose(operation)), kIdentity, kMatrixTolerance))
        {
            return false;
        }
    }

    for (const Matrix& left : operations)
    {
        for (const Matrix& right : operations)
        {
            const Matrix product = Multiply(left, right);

            if (std::none_of(operations.begin(), operations.end(), [&](const Matrix& known) {
                    return Near(product, known, 4.0 * kMatrixTolerance);
                }))
            {
                return false;
            }
        }
    }

    return true;
}

} // namespace

Result<std::vector<AtomSymmetry>> ResolveSymmetry(const Geometry& geometry,
                                                  const GridSymmetry& symmetry,
                                                  bool orientRules) {
    const std::size_t atomCount = geometry.atoms.size();
    const std::vector<Matrix>& operations = symmetry.operations;
    std::vector<AtomSymmetry> atoms(atomCount);

    for (std::size_t a = 0; a < atomCount; ++a)
    {
        atoms[a].representative = a;
    }

    if (operations.empty())
    {
        return atoms;
    }

    if (operations.size() > kMaxOperations || !(symmetry.tolerance > 0.0) ||
        !std::isfinite(symmetry.tolerance) || !IsGroup(operations))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    std::vector<bool> found(atomCount, false);

    for (std::size_t a = 0; a < atomCount; ++a)
    {
        const bool unique = !found[a];
        std::size_t equivalent = 0;
        std::vector<Matrix> site;

        for (const Matrix& operation : operations)
        {
            const std::size_t image = ImageOf(geometry, symmetry, operation, a);

            if (image == atomCount)
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }

            if (!found[image])
            {
                found[image] = true;
                atoms[image].representative = a;
                ++equivalent;
            }

            if (image == a)
            {
                site.push_back(operation);
            }
        }

        atoms[a].equivalentAtoms = unique ? equivalent : 0;

        if (!unique)
        {
            continue;
        }

        if (orientRules)
        {
            OrientRule(site, atoms[a]);
        } else
        {
            atoms[a].siteOperations = std::move(site);
        }
    }

    return atoms;
}

std::vector<UniqueNode> UniqueNodes(std::span<const std::array<double, 3>> nodes,
                                    std::span<const double> weights,
                                    std::span<const std::array<double, 9>> siteOperations) {
    const std::size_t count = nodes.size();

    // The nodes in ascending x, so that an image is found without a full search.
    std::vector<std::size_t> order(count);

    for (std::size_t i = 0; i < count; ++i)
    {
        order[i] = i;
    }

    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return nodes[a][0] < nodes[b][0];
    });

    const auto imageOf = [&](const Matrix& operation, std::size_t i) {
        const Vector image = Apply(operation, nodes[i]);
        auto candidate = std::lower_bound(
            order.begin(), order.end(), image[0] - kNodeTolerance, [&](std::size_t node, double x) {
                return nodes[node][0] < x;
            });

        for (; candidate != order.end() && nodes[*candidate][0] <= image[0] + kNodeTolerance;
             ++candidate)
        {
            const Vector& node = nodes[*candidate];

            if (std::abs(node[1] - image[1]) <= kNodeTolerance &&
                std::abs(node[2] - image[2]) <= kNodeTolerance &&
                std::abs(weights[*candidate] - weights[i]) <= kNodeTolerance)
            {
                return *candidate;
            }
        }

        return count;
    };

    // The images of every node, for the operations that map the rule to itself.
    std::vector<std::vector<std::size_t>> images;

    for (const Matrix& operation : siteOperations)
    {
        std::vector<std::size_t> image(count);
        bool closed = true;

        for (std::size_t i = 0; i < count && closed; ++i)
        {
            image[i] = imageOf(operation, i);
            closed = image[i] != count;
        }

        if (closed)
        {
            images.push_back(std::move(image));
        }
    }

    // Of equivalent nodes the one nearest to a direction without symmetry
    // stands for all, so the unique nodes lie together on one part of the sphere.
    const Vector preferred = Normalized({0.33, 0.55, 0.77});
    std::vector<UniqueNode> unique;
    std::vector<bool> done(count, false);

    for (std::size_t i = 0; i < count; ++i)
    {
        if (done[i])
        {
            continue;
        }

        done[i] = true;
        UniqueNode node{i, 1};

        for (const std::vector<std::size_t>& image : images)
        {
            const std::size_t j = image[i];

            if (!done[j])
            {
                done[j] = true;
                ++node.multiplicity;

                if (Dot(nodes[j], preferred) > Dot(nodes[node.index], preferred))
                {
                    node.index = j;
                }
            }
        }

        unique.push_back(node);
    }

    std::sort(unique.begin(), unique.end(), [](const UniqueNode& a, const UniqueNode& b) {
        return a.index < b.index;
    });

    return unique;
}

} // namespace excgrid::internal
