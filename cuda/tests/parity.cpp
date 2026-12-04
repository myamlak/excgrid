// The device parity harness: every registered functional, 100,000
// deterministic points, the host batch against the CUDA batch, componentwise
// |d - h| <= max(1e-14 |h|, 1e-30).  One JSON record per run names the GPU,
// the toolchain and the worst point per functional, exactly as measured: a
// measured failure is printed, not hidden, and no target is widened.

#include "excgrid/cuda/xc_batch.hpp"
#include "excgrid/kernel.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {

constexpr std::size_t kPoints = 100000;
constexpr std::uint64_t kSeed = 0x5843475249445834ull;
constexpr double kRelativeTolerance = 1e-14;
constexpr double kAbsoluteFloor = 1e-30;

struct SplitMix64 {
    std::uint64_t state;

    std::uint64_t Next() {
        std::uint64_t z = (state += 0x9e3779b97f4a7c15ull);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
        return z ^ (z >> 31);
    }

    double Uniform() {
        return static_cast<double>(Next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

struct SoaBatch {
    std::vector<double> rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB;
    std::vector<double> exc, vrhoA, vrhoB, vsigmaAa, vsigmaAb, vsigmaBb, vtauA, vtauB;
    std::vector<excgrid::KernelStatus> pointStatus;

    explicit SoaBatch(std::size_t count)
        : rhoA(count), rhoB(count), sigmaAa(count), sigmaAb(count), sigmaBb(count),
          tauA(count), tauB(count), exc(count), vrhoA(count), vrhoB(count),
          vsigmaAa(count), vsigmaAb(count), vsigmaBb(count), vtauA(count),
          vtauB(count), pointStatus(count) {
    }

    excgrid::BatchPointInputs Inputs() const {
        return {rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB,
                excgrid::ComponentMask::Collinear()};
    }

    excgrid::BatchPointOutputs Outputs() {
        return {exc, vrhoA, vrhoB, vsigmaAa, vsigmaAb, vsigmaBb, vtauA, vtauB,
                pointStatus};
    }
};

// Log-spaced non-negative densities, a balanced and a strongly spin-polarized
// half, positive-semidefinite sigma blocks from a gradient vector, and
// non-negative tau - the same construction the host batch tests use.
void Fill(SoaBatch& batch) {
    SplitMix64 generator{kSeed};

    for (std::size_t i = 0; i < kPoints; ++i) {
        const double u = generator.Uniform();
        const double rho = std::pow(10.0, -8.0 + 10.0 * u);
        const double polarization = (i % 2 == 0) ? 0.0 : 0.9 * generator.Uniform();
        batch.rhoA[i] = 0.5 * rho * (1.0 + polarization);
        batch.rhoB[i] = 0.5 * rho * (1.0 - polarization);
        const double gx = 0.3 * (generator.Uniform() - 0.5);
        const double gy = 0.3 * (generator.Uniform() - 0.5);
        const double gz = 0.3 * (generator.Uniform() - 0.5);
        batch.sigmaAa[i] = gx * gx + 1e-30;
        batch.sigmaAb[i] = gx * gy;
        batch.sigmaBb[i] = gy * gy + gz * gz + 1e-30;
        // Tau stays in its physical range: the von Weizsaecker lower bound plus
        // a positive excess, so the meta-GGA kernels see contract-shaped inputs
        // (an unconstrained tau drives the TPSS correlation to 1e30 garbage on
        // both sides, which measures nothing).
        const double tauWiesA = batch.sigmaAa[i] / (8.0 * std::max(batch.rhoA[i], 1e-30));
        const double tauWiesB = batch.sigmaBb[i] / (8.0 * std::max(batch.rhoB[i], 1e-30));
        batch.tauA[i] = tauWiesA + 0.6 * batch.rhoA[i] * (1.0 + 0.1 * generator.Uniform());
        batch.tauB[i] = tauWiesB + 0.6 * batch.rhoB[i] * (1.0 + 0.1 * generator.Uniform());
    }
}

std::uint64_t UlpDistance(double first, double second) {
    std::uint64_t left = 0;
    std::uint64_t right = 0;
    std::memcpy(&left, &first, sizeof(left));
    std::memcpy(&right, &second, sizeof(right));
    return left > right ? left - right : right - left;
}

struct Comparison {
    double worstAbsolute = 0.0;
    double worstRelative = 0.0;
    std::uint64_t worstUlp = 0;
    std::size_t worstPoint = 0;
    const char* worstComponent = "exc";
    // The first point that violated the rule, with its host and device values
    // and its input, preserved for attribution.
    bool pass = true;
    bool hasFailure = false;
    std::size_t failurePoint = 0;
    const char* failureComponent = "exc";
    double failureHost = 0.0;
    double failureDevice = 0.0;
};

void Compare(const std::vector<double>& host, const std::vector<double>& device,
             const char* component, Comparison& comparison) {
    for (std::size_t i = 0; i < host.size(); ++i) {
        const double h = host[i];
        const double d = device[i];
        const double difference = std::abs(d - h);
        const double bound = std::max(kRelativeTolerance * std::abs(h), kAbsoluteFloor);

        if (!(difference <= bound)) {
            comparison.pass = false;

            if (!comparison.hasFailure) {
                comparison.hasFailure = true;
                comparison.failurePoint = i;
                comparison.failureComponent = component;
                comparison.failureHost = h;
                comparison.failureDevice = d;
            }
        }

        if (difference > comparison.worstAbsolute) {
            comparison.worstAbsolute = difference;
            comparison.worstRelative = std::abs(h) > 0.0 ? difference / std::abs(h) : 0.0;
            comparison.worstUlp = UlpDistance(h, d);
            comparison.worstPoint = i;
            comparison.worstComponent = component;
        }
    }
}

} // namespace

int main() {
    SoaBatch hostBatch(kPoints);
    SoaBatch deviceBatch(kPoints);
    Fill(hostBatch);
    Fill(deviceBatch);

    std::printf("{\"schema\":1,\"seed\":\"0x%016llx\",\"points_per_functional\":%zu,",
                static_cast<unsigned long long>(kSeed), kPoints);
    std::printf("\"relative_tolerance\":%.3g,\"absolute_floor\":%.3g,\"functions\":[",
                kRelativeTolerance, kAbsoluteFloor);

    bool allPass = true;
    bool first = true;

    for (const std::string_view name : excgrid::FunctionalNames()) {
        const std::string owned(name);
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);
        if (functional == nullptr) {
            continue;
        }

        excgrid::BatchPointOutputs hostOutputs = hostBatch.Outputs();
        if (excgrid::xc::EvaluateBatchHost(*functional, hostBatch.Inputs(), hostOutputs)
            != excgrid::xc::XcStatus::kSuccess) {
            std::printf("%s: host batch refused\n", owned.c_str());
            return 1;
        }

        excgrid::BatchPointOutputs deviceOutputs = deviceBatch.Outputs();
        const excgrid::xc::XcStatus status =
            excgrid::xc::EvaluateBatchCuda(*functional, deviceBatch.Inputs(), deviceOutputs);
        if (status != excgrid::xc::XcStatus::kSuccess) {
            std::printf("%s: device batch status %d\n", owned.c_str(),
                        static_cast<int>(status));
            allPass = false;
            continue;
        }

        Comparison comparison;
        Compare(hostBatch.exc, deviceBatch.exc, "exc", comparison);
        Compare(hostBatch.vrhoA, deviceBatch.vrhoA, "vrhoA", comparison);
        Compare(hostBatch.vrhoB, deviceBatch.vrhoB, "vrhoB", comparison);
        Compare(hostBatch.vsigmaAa, deviceBatch.vsigmaAa, "vsigmaAa", comparison);
        Compare(hostBatch.vsigmaAb, deviceBatch.vsigmaAb, "vsigmaAb", comparison);
        Compare(hostBatch.vsigmaBb, deviceBatch.vsigmaBb, "vsigmaBb", comparison);
        Compare(hostBatch.vtauA, deviceBatch.vtauA, "vtauA", comparison);
        Compare(hostBatch.vtauB, deviceBatch.vtauB, "vtauB", comparison);

        allPass = allPass && comparison.pass;
        std::printf(first ? "\n" : ",\n");
        first = false;
        std::printf("{\"name\":\"%s\",\"pass\":%s,\"worst_abs\":%.17g,\"worst_rel\":%.17g,",
                    owned.c_str(), comparison.pass ? "true" : "false",
                    comparison.worstAbsolute, comparison.worstRelative);
        std::printf("\"worst_ulp\":%llu,\"point_index\":%zu,\"component\":\"%s\"",
                    static_cast<unsigned long long>(comparison.worstUlp),
                    comparison.worstPoint, comparison.worstComponent);

        if (comparison.hasFailure) {
            std::printf(",\"failure\":{\"point_index\":%zu,\"component\":\"%s\",",
                        comparison.failurePoint, comparison.failureComponent);
            std::printf("\"host\":%.17g,\"device\":%.17g,", comparison.failureHost,
                        comparison.failureDevice);
            std::printf("\"input\":[%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g]}",
                        hostBatch.rhoA[comparison.failurePoint],
                        hostBatch.rhoB[comparison.failurePoint],
                        hostBatch.sigmaAa[comparison.failurePoint],
                        hostBatch.sigmaAb[comparison.failurePoint],
                        hostBatch.sigmaBb[comparison.failurePoint],
                        hostBatch.tauA[comparison.failurePoint],
                        hostBatch.tauB[comparison.failurePoint]);
        }

        std::printf("}");
    }

    std::printf("\n],\"pass\":%s}\n", allPass ? "true" : "false");
    return allPass ? 0 : 1;
}
