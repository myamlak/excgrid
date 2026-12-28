#include "device_array.hpp"
#include "excgrid/cuda/grid.hpp"
#include "partition_kernel.hpp"
#include "partition_molecule.hpp"

#include <expected>

namespace excgrid::cuda {

Result<void> ApplyPartition(const Geometry& geometry,
                            PartitionKind partition,
                            std::span<const std::array<double, 3>> points,
                            std::span<const std::size_t> owners,
                            std::span<double> weights) {
    const auto data = device::MakePartitionData(geometry, partition, points, owners, weights);

    if (!data)
    {
        return std::unexpected(data.error());
    }

    if (points.empty())
    {
        return {};
    }

    const std::size_t atoms = geometry.atoms.size();
    device::DeviceArray<double> positions;
    device::DeviceArray<double> radius;
    device::DeviceArray<double> sqrtRadius;
    device::DeviceArray<double> neighbourDistance;
    device::DeviceArray<double> devicePoints;
    device::DeviceArray<std::size_t> deviceOwners;
    device::DeviceArray<double> deviceWeights;

    if (!device::HasDevice() || !positions.Upload(data->positions.data(), 3 * atoms) ||
        !radius.Upload(data->radius.data(), atoms) ||
        !sqrtRadius.Upload(data->sqrtRadius.data(), atoms) ||
        !neighbourDistance.Upload(data->neighbourDistance.data(), atoms) ||
        !devicePoints.Upload(points.front().data(), 3 * points.size()) ||
        !deviceOwners.Upload(owners.data(), owners.size()) ||
        !deviceWeights.Upload(weights.data(), weights.size()))
    {
        return std::unexpected(ErrorCode::kDeviceFailure);
    }

    device::PartitionRequest request;
    request.molecule = data->View();
    request.molecule.positions = positions.Data();
    request.molecule.radius = radius.Data();
    request.molecule.sqrtRadius = sqrtRadius.Data();
    request.molecule.neighbourDistance = neighbourDistance.Data();
    request.points = devicePoints.Data();
    request.owners = deviceOwners.Data();
    request.weights = deviceWeights.Data();
    request.count = points.size();

    if (!device::LaunchPartition(request, nullptr) || cudaDeviceSynchronize() != cudaSuccess ||
        !deviceWeights.Download(weights.data()))
    {
        return std::unexpected(ErrorCode::kDeviceFailure);
    }

    return {};
}

} // namespace excgrid::cuda
