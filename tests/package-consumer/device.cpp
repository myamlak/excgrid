// The device-consumer mode: links the always-present excgrid::xc-device
// target from the installed package and confirms the CPU-only build answers
// the named kCudaNotBuilt instead of an unresolved symbol.

#include <excgrid/cuda/xc_batch.hpp>
#include <excgrid/kernel.hpp>

#include <cstdio>
#include <vector>

int main() {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe");
    if (functional == nullptr) {
        std::printf("pbe not found\n");
        return 1;
    }

    constexpr std::size_t count = 2;
    std::vector<double> rhoA(count, 0.31);
    std::vector<double> rhoB(count, 0.17);
    std::vector<double> zero(count, 0.0);
    std::vector<double> exc(count, 0.0);
    std::vector<excgrid::KernelStatus> status(count);
    excgrid::BatchPointInputs inputs{rhoA, rhoB, zero, zero, zero, zero, zero,
                                     excgrid::ComponentMask::Collinear()};
    excgrid::BatchPointOutputs outputs{exc, zero, zero, zero, zero, zero, zero, zero,
                                       status};

    const excgrid::xc::XcStatus result = excgrid::xc::EvaluateBatchCuda(*functional,
                                                                        inputs, outputs);
    if (result != excgrid::xc::XcStatus::kCudaNotBuilt) {
        std::printf("unexpected status %d\n", static_cast<int>(result));
        return 1;
    }

    excgrid::xc::DeviceBatchPointInputs residentInputs;
    residentInputs.rhoA = rhoA.data();
    residentInputs.rhoB = rhoB.data();
    residentInputs.sigmaAa = zero.data();
    residentInputs.sigmaAb = zero.data();
    residentInputs.sigmaBb = zero.data();
    residentInputs.tauA = zero.data();
    residentInputs.tauB = zero.data();
    residentInputs.mask = excgrid::ComponentMask::Collinear();
    residentInputs.count = count;

    excgrid::xc::DeviceBatchPointOutputs residentOutputs;
    residentOutputs.exc = exc.data();
    residentOutputs.vrhoA = zero.data();
    residentOutputs.vrhoB = zero.data();
    residentOutputs.vsigmaAa = zero.data();
    residentOutputs.vsigmaAb = zero.data();
    residentOutputs.vsigmaBb = zero.data();
    residentOutputs.vtauA = zero.data();
    residentOutputs.vtauB = zero.data();
    residentOutputs.pointStatus = status.data();
    excgrid::xc::DeviceBatchSecondDerivativeOutputs residentSecond;

    if (excgrid::xc::EvaluateBatchCudaResident(*functional, residentInputs, residentOutputs)
            != excgrid::xc::XcStatus::kCudaNotBuilt
        || excgrid::xc::EvaluateBatchCudaResidentSecondDerivatives(
               *functional, residentInputs, residentOutputs, residentSecond)
               != excgrid::xc::XcStatus::kCudaNotBuilt) {
        std::printf("unexpected resident status\n");
        return 1;
    }

    std::printf("device consumer ok: kCudaNotBuilt\n");
    return 0;
}
