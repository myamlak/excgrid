// The host side of the functionals on a GPU: checks, device memory, the start of the
// kernels and the translation of their outcome. Nothing falls back to the host.

#include "device_array.hpp"
#include "excgrid/cuda/arrays.hpp"
#include "excgrid/cuda/xc_batch.hpp"
#include "functional_kernels.hpp"
#include "functional_recipes.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <utility>
#include <vector>

namespace excgrid {

namespace {

using device::DeviceArray;
using device::FunctionalRequest;
using device::kMostInputs;
using xc::XcStatus;

constexpr std::size_t kBatchOutputs = 8;

/// The place of a functional in FunctionalNames(), or -1.
int IndexOf(const XcFunctional& functional) noexcept {
    const std::string_view name = FunctionalNameOf(functional);
    const auto names = FunctionalNames();
    const auto found = std::find(names.begin(), names.end(), name);
    return name.empty() || found == names.end() ? -1 : static_cast<int>(found - names.begin());
}

/// How many quantities a spin-polarised functional reads.
std::size_t QuantityCount(const XcFunctional& functional) noexcept {
    return functional.RequiredMask().ActiveCount();
}

using PartLauncher = bool (*)(int, const void*, bool, const FunctionalRequest&, void*);

template <int kOrder, int... kShards>
constexpr std::array<PartLauncher, device::kPartShardCount> PartLaunchers(
    std::integer_sequence<int, kShards...> /*shards*/) noexcept {
    return {&device::LaunchPartShard<kOrder, kShards>...};
}

/// Starts the kernel of a common functional.
bool LaunchCommon(
    int functional, bool isPolarized, int order, const FunctionalRequest& request, void* stream) {
    switch (order)
    {
    case 1:
        return device::LaunchFirstOrder(functional, isPolarized, request, stream);
    case 2:
        return device::LaunchSecondOrder(functional, isPolarized, request, stream);
    default:
        return device::LaunchThirdOrder(functional, isPolarized, request, stream);
    }
}

/// Starts the kernel of one term.
bool LaunchTerm(const internal::Term& term,
                bool isPolarized,
                int order,
                const FunctionalRequest& request,
                void* stream) {
    using Shards = std::make_integer_sequence<int, device::kPartShardCount>;
    static constexpr std::array kLaunchers{
        PartLaunchers<1>(Shards{}), PartLaunchers<2>(Shards{}), PartLaunchers<3>(Shards{})};
    const int part = static_cast<int>(term.part);
    return kLaunchers[static_cast<std::size_t>(order - 1)][static_cast<std::size_t>(
        part % device::kPartShardCount)](part, term.functional, isPolarized, request, stream);
}

/// Starts the kernels of a functional.
bool Launch(
    int functional, bool isPolarized, int order, const FunctionalRequest& request, void* stream) {
    const auto index = static_cast<std::size_t>(functional);

    if (index < internal::kCommonCount)
    {
        return LaunchCommon(functional, isPolarized, order, request, stream);
    }

    if (index >= std::size(internal::kRecipes))
    {
        return false;
    }

    const internal::Recipe& recipe = internal::kRecipes[index].recipe;

    if (recipe.count == 1 && recipe.terms[0].weight == 1.0)
    {
        return LaunchTerm(recipe.terms[0], isPolarized, order, request, stream);
    }

    // The kernels of one stream run one after the other.
    bool isStarted = device::LaunchClear(request, stream);
    const std::size_t quantities = internal::CountQuantities(recipe.level, isPolarized);

    for (std::size_t t = 0; isStarted && t < recipe.count; ++t)
    {
        const internal::Term& term = recipe.terms[t];
        const std::size_t termQuantities = internal::CountQuantities(term.level, isPolarized);
        FunctionalRequest part = request;
        part.weight = term.weight;
        part.isAdding = true;
        std::ranges::fill(part.columns, nullptr);

        for (std::size_t c = 0; c < ArrayColumnCount(termQuantities, order); ++c)
        {
            part.columns[c] = request.columns[internal::WiderColumn(c, termQuantities, quantities)];
        }

        isStarted = LaunchTerm(term, isPolarized, order, part, stream);
    }

    return isStarted;
}

XcStatus EvaluateArrays(const XcFunctional& functional,
                        bool isPolarized,
                        std::span<const double* const> inputs,
                        std::span<double* const> columns,
                        std::size_t count,
                        int order,
                        void* stream) noexcept {
    const int index = IndexOf(functional);

    if (index < 0)
    {
        return XcStatus::kInvalidFunctional;
    }

    if (order < 1 || order > 3)
    {
        return XcStatus::kUnsupportedDerivativeOrder;
    }

    const std::size_t spinQuantities = QuantityCount(functional);
    const std::size_t quantities =
        isPolarized ? spinQuantities : (spinQuantities == 2 ? 1 : (spinQuantities == 5 ? 2 : 3));

    if (inputs.size() != quantities || columns.size() != ArrayColumnCount(quantities, order))
    {
        return XcStatus::kInvalidSpan;
    }

    if (!device::HasDevice())
    {
        return XcStatus::kNoDevice;
    }

    if (count == 0)
    {
        return XcStatus::kSuccess;
    }

    FunctionalRequest request;
    std::copy(inputs.begin(), inputs.end(), request.inputs);
    std::copy(columns.begin(), columns.end(), request.columns);
    request.count = count;
    return Launch(index, isPolarized, order, request, stream) ? XcStatus::kSuccess
                                                              : XcStatus::kLaunchFailure;
}

/// The arrays of a batch, in the order of Component; the energy density comes first
/// among the outputs.
struct BatchArrays {
    std::array<const double*, kMostInputs> inputs;
    std::array<double*, kBatchOutputs> outputs;
    double* upper = nullptr;
    KernelStatus* status = nullptr;
};

/// Starts the kernel of a batch whose arrays are on the device.
bool LaunchBatch(const XcFunctional& functional,
                 const BatchArrays& arrays,
                 ComponentMask mask,
                 std::size_t count,
                 int order,
                 void* stream) {
    const std::size_t quantities = QuantityCount(functional);
    FunctionalRequest request;
    std::copy(arrays.inputs.begin(), arrays.inputs.end(), request.inputs);

    for (std::size_t i = 0; i < arrays.inputs.size(); ++i)
    {
        if (!mask.Test(static_cast<Component>(i)))
        {
            request.inputs[i] = nullptr;
        }
    }

    for (std::size_t i = 0; i < arrays.outputs.size(); ++i)
    {
        if (i <= quantities)
        {
            request.columns[i] = arrays.outputs[i];
        } else
        {
            request.zeros[i - 1] = arrays.outputs[i];
        }
    }

    for (std::size_t i = 0; order == 2 && i < quantities * (quantities + 1) / 2; ++i)
    {
        request.columns[1 + quantities + i] = arrays.upper + i * count;
    }

    request.status = arrays.status;
    request.mask = mask.bits;
    request.count = count;
    return Launch(IndexOf(functional), true, order, request, stream);
}

bool HasShape(const BatchPointInputs& inputs,
              const BatchPointOutputs& outputs,
              ComponentMask required) noexcept {
    const std::size_t count = inputs.rhoA.size();
    const bool hasLengths = inputs.rhoB.size() == count && inputs.sigmaAa.size() == count &&
                            inputs.sigmaAb.size() == count && inputs.sigmaBb.size() == count &&
                            inputs.tauA.size() == count && inputs.tauB.size() == count &&
                            outputs.exc.size() == count && outputs.vrhoA.size() == count &&
                            outputs.vrhoB.size() == count && outputs.vsigmaAa.size() == count &&
                            outputs.vsigmaAb.size() == count && outputs.vsigmaBb.size() == count &&
                            outputs.vtauA.size() == count && outputs.vtauB.size() == count &&
                            outputs.pointStatus.size() == count;
    return hasLengths && (inputs.mask.bits & required.bits) == required.bits;
}

bool HasArrays(const xc::DeviceBatchPointInputs& inputs,
               const xc::DeviceBatchPointOutputs& outputs,
               ComponentMask required) noexcept {
    if ((inputs.mask.bits & required.bits) != required.bits)
    {
        return false;
    }

    return inputs.count == 0 ||
           (inputs.rhoA != nullptr && inputs.rhoB != nullptr && inputs.sigmaAa != nullptr &&
            inputs.sigmaAb != nullptr && inputs.sigmaBb != nullptr && inputs.tauA != nullptr &&
            inputs.tauB != nullptr && outputs.exc != nullptr && outputs.vrhoA != nullptr &&
            outputs.vrhoB != nullptr && outputs.vsigmaAa != nullptr &&
            outputs.vsigmaAb != nullptr && outputs.vsigmaBb != nullptr &&
            outputs.vtauA != nullptr && outputs.vtauB != nullptr && outputs.pointStatus != nullptr);
}

/// Copies a batch to the device, evaluates it there and copies the results back.
XcStatus EvaluateHostBatch(const XcFunctional& functional,
                           const BatchPointInputs& inputs,
                           BatchPointOutputs& outputs,
                           double* upper,
                           std::size_t entries) {
    const std::size_t count = inputs.size();
    const std::array<const double*, kMostInputs> hostInputs{inputs.rhoA.data(),
                                                            inputs.rhoB.data(),
                                                            inputs.sigmaAa.data(),
                                                            inputs.sigmaAb.data(),
                                                            inputs.sigmaBb.data(),
                                                            inputs.tauA.data(),
                                                            inputs.tauB.data()};
    const std::array<double*, kBatchOutputs> hostOutputs{outputs.exc.data(),
                                                         outputs.vrhoA.data(),
                                                         outputs.vrhoB.data(),
                                                         outputs.vsigmaAa.data(),
                                                         outputs.vsigmaAb.data(),
                                                         outputs.vsigmaBb.data(),
                                                         outputs.vtauA.data(),
                                                         outputs.vtauB.data()};
    std::array<DeviceArray<double>, kMostInputs> deviceInputs;
    std::array<DeviceArray<double>, kBatchOutputs> deviceOutputs;
    DeviceArray<double> deviceUpper;
    DeviceArray<KernelStatus> deviceStatus;
    BatchArrays arrays;

    for (std::size_t i = 0; i < hostInputs.size(); ++i)
    {
        if (!deviceInputs[i].Upload(hostInputs[i], count))
        {
            return XcStatus::kAllocationFailure;
        }

        arrays.inputs[i] = deviceInputs[i].Data();
    }

    // The outputs are uploaded too: the kernel leaves refused points untouched.
    for (std::size_t i = 0; i < hostOutputs.size(); ++i)
    {
        if (!deviceOutputs[i].Upload(hostOutputs[i], count))
        {
            return XcStatus::kAllocationFailure;
        }

        arrays.outputs[i] = deviceOutputs[i].Data();
    }

    if (!deviceStatus.Allocate(count) ||
        (entries > 0 && !deviceUpper.Upload(upper, entries * count)))
    {
        return XcStatus::kAllocationFailure;
    }

    arrays.upper = deviceUpper.Data();
    arrays.status = deviceStatus.Data();

    if (!LaunchBatch(functional, arrays, inputs.mask, count, entries > 0 ? 2 : 1, nullptr))
    {
        return XcStatus::kLaunchFailure;
    }

    bool isDone = cudaDeviceSynchronize() == cudaSuccess;

    for (std::size_t i = 0; i < hostOutputs.size(); ++i)
    {
        isDone = isDone && deviceOutputs[i].Download(hostOutputs[i]);
    }

    isDone = isDone && (entries == 0 || deviceUpper.Download(upper)) &&
             deviceStatus.Download(outputs.pointStatus.data());
    return isDone ? XcStatus::kSuccess : XcStatus::kDeviceRuntimeFailure;
}

std::size_t EntryCount(ComponentMask active) noexcept {
    const std::size_t components = active.ActiveCount();
    return components * (components + 1) / 2;
}

BatchArrays ArraysOf(const xc::DeviceBatchPointInputs& inputs,
                     const xc::DeviceBatchPointOutputs& outputs,
                     double* upper) noexcept {
    return {{inputs.rhoA,
             inputs.rhoB,
             inputs.sigmaAa,
             inputs.sigmaAb,
             inputs.sigmaBb,
             inputs.tauA,
             inputs.tauB},
            {outputs.exc,
             outputs.vrhoA,
             outputs.vrhoB,
             outputs.vsigmaAa,
             outputs.vsigmaAb,
             outputs.vsigmaBb,
             outputs.vtauA,
             outputs.vtauB},
            upper,
            outputs.pointStatus};
}

} // namespace

namespace cuda {

XcStatus EvaluateClosedShellArrays(const XcFunctional& functional,
                                   std::span<const double* const> inputs,
                                   std::span<double* const> columns,
                                   std::size_t count,
                                   int order,
                                   void* stream) noexcept {
    return EvaluateArrays(functional, false, inputs, columns, count, order, stream);
}

XcStatus EvaluateOpenShellArrays(const XcFunctional& functional,
                                 std::span<const double* const> inputs,
                                 std::span<double* const> columns,
                                 std::size_t count,
                                 int order,
                                 void* stream) noexcept {
    return EvaluateArrays(functional, true, inputs, columns, count, order, stream);
}

} // namespace cuda

namespace xc {

XcStatus EvaluateBatchCuda(const XcFunctional& functional,
                           const BatchPointInputs& inputs,
                           BatchPointOutputs& outputs) noexcept {
    if (!HasShape(inputs, outputs, functional.RequiredMask()))
    {
        return XcStatus::kInvalidSpan;
    }

    if (IndexOf(functional) < 0)
    {
        return XcStatus::kInvalidFunctional;
    }

    if (!device::HasDevice())
    {
        return XcStatus::kNoDevice;
    }

    return inputs.size() == 0 ? XcStatus::kSuccess
                              : EvaluateHostBatch(functional, inputs, outputs, nullptr, 0);
}

XcStatus EvaluateBatchCudaSecondDerivatives(const XcFunctional& functional,
                                            const BatchPointInputs& inputs,
                                            BatchPointOutputs& outputs,
                                            BatchSecondDerivativeOutputs& second) noexcept {
    const ComponentMask active{inputs.mask.bits & functional.SecondDerivativeMask().bits};
    const std::size_t entries = EntryCount(active);

    if (!HasShape(inputs, outputs, functional.RequiredMask()) ||
        second.upper.size() != entries * inputs.size())
    {
        return XcStatus::kInvalidSpan;
    }

    if (IndexOf(functional) < 0)
    {
        return XcStatus::kInvalidFunctional;
    }

    second.mask = active;
    second.entries = entries;

    if (!device::HasDevice())
    {
        return XcStatus::kNoDevice;
    }

    return inputs.size() == 0
               ? XcStatus::kSuccess
               : EvaluateHostBatch(functional, inputs, outputs, second.upper.data(), entries);
}

XcStatus EvaluateBatchCudaResident(const XcFunctional& functional,
                                   const DeviceBatchPointInputs& inputs,
                                   DeviceBatchPointOutputs& outputs,
                                   void* stream) noexcept {
    if (!HasArrays(inputs, outputs, functional.RequiredMask()))
    {
        return XcStatus::kInvalidSpan;
    }

    if (IndexOf(functional) < 0)
    {
        return XcStatus::kInvalidFunctional;
    }

    if (!device::HasDevice())
    {
        return XcStatus::kNoDevice;
    }

    return inputs.count == 0 || LaunchBatch(functional,
                                            ArraysOf(inputs, outputs, nullptr),
                                            inputs.mask,
                                            inputs.count,
                                            1,
                                            stream)
               ? XcStatus::kSuccess
               : XcStatus::kLaunchFailure;
}

XcStatus EvaluateBatchCudaResidentSecondDerivatives(const XcFunctional& functional,
                                                    const DeviceBatchPointInputs& inputs,
                                                    DeviceBatchPointOutputs& outputs,
                                                    DeviceBatchSecondDerivativeOutputs& second,
                                                    void* stream) noexcept {
    if (!HasArrays(inputs, outputs, functional.RequiredMask()) ||
        (inputs.count != 0 && second.upper == nullptr))
    {
        return XcStatus::kInvalidSpan;
    }

    if (IndexOf(functional) < 0)
    {
        return XcStatus::kInvalidFunctional;
    }

    second.mask = ComponentMask{inputs.mask.bits & functional.SecondDerivativeMask().bits};
    second.entries = EntryCount(second.mask);

    if (!device::HasDevice())
    {
        return XcStatus::kNoDevice;
    }

    return inputs.count == 0 || LaunchBatch(functional,
                                            ArraysOf(inputs, outputs, second.upper),
                                            inputs.mask,
                                            inputs.count,
                                            2,
                                            stream)
               ? XcStatus::kSuccess
               : XcStatus::kLaunchFailure;
}

} // namespace xc

} // namespace excgrid
