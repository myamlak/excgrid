#include "excgrid/grid.hpp"

namespace excgrid {

Result<AngularGrid> AngularGrid::Create(std::size_t pointCount) {
    for (std::size_t i = 0; i < internal::kLebedevSizeCount; ++i)
    {
        if (internal::kLebedevSizes[i] == pointCount)
        {
            return AngularGrid(
                pointCount, internal::kLebedevDegrees[i], internal::kLebedevOffsets[i]);
        }
    }

    return std::unexpected(ErrorCode::kInvalidArgument);
}

AngularGrid::AngularGrid(std::size_t size, std::size_t degree, std::size_t offset) noexcept :
    _size(size), _degree(degree), _offset(offset) {}

std::array<double, 3> AngularGrid::Point(std::size_t index) const noexcept {
    // The tables are flat x,y,z triples, orbit-major.
    const std::size_t base = 3 * (_offset + index);

    const std::array<double, 3> node = {internal::kLebedevPoints[base],
                                        internal::kLebedevPoints[base + 1],
                                        internal::kLebedevPoints[base + 2]};

    if (!_rotated)
    {
        return node;
    }

    return {_rotation[0] * node[0] + _rotation[1] * node[1] + _rotation[2] * node[2],
            _rotation[3] * node[0] + _rotation[4] * node[1] + _rotation[5] * node[2],
            _rotation[6] * node[0] + _rotation[7] * node[1] + _rotation[8] * node[2]};
}

AngularGrid AngularGrid::Rotated(const std::array<double, 9>& rotation) const noexcept {
    AngularGrid turned = *this;

    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            turned._rotation[3 * i + j] = rotation[3 * i] * _rotation[j] +
                                          rotation[3 * i + 1] * _rotation[3 + j] +
                                          rotation[3 * i + 2] * _rotation[6 + j];
        }
    }

    turned._rotated = true;

    return turned;
}

double AngularGrid::Weight(std::size_t index) const noexcept {
    return internal::kLebedevWeights[_offset + index];
}

} // namespace excgrid
