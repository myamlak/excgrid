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

    device::DeviceArray<internal::PartitionAtom> atoms;
    device::DeviceArray<internal::NeighbourGroup> lists;
    device::DeviceArray<internal::BoxGroup> boxes;
    device::DeviceArray<double> shift;
    device::DeviceArray<double> devicePoints;
    device::DeviceArray<std::size_t> deviceOwners;
    device::DeviceArray<double> deviceWeights;

    // A single atom has no neighbours.
    if (!device::HasDevice() || !atoms.Upload(data->atoms.data(), data->atoms.size()) ||
        (!data->lists.empty() && !lists.Upload(data->lists.data(), data->lists.size())) ||
        !boxes.Upload(data->boxes.data(), data->boxes.size()) ||
        !shift.Upload(data->shift.data(), data->shift.size()) ||
        !devicePoints.Upload(points.front().data(), 3 * points.size()) ||
        !deviceOwners.Upload(owners.data(), owners.size()) ||
        !deviceWeights.Upload(weights.data(), weights.size()))
    {
        return std::unexpected(ErrorCode::kDeviceFailure);
    }

    device::PartitionRequest request;
    request.molecule = data->View();
    request.molecule.atoms = atoms.Data();
    request.molecule.lists = lists.Data();
    request.molecule.boxes = boxes.Data();
    request.molecule.shift = shift.Data();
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
