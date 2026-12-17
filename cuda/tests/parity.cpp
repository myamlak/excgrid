// The device parity harness: every registered functional, 100,000
// deterministic points, both batch masks (the functional's required mask and
// the collinear superset), and both derivative tiers.
//
// Tier 1 compares the host batch against the CUDA batch per channel.  Tier 2
// compares every packed entry of the materialised matrices, per entry class
// (rho.rho, rho.sigma, sigma.sigma, tau), and additionally requires the
// tier-2 call's first-derivative outputs to be BITWISE the tier-1 call's, the
// same device code having produced them.
//
// The acceptance is the committed per-(functional, tier, channel) bounds file:
// a run passes when |d - h| <= max(rel_ceiling * |h|, abs_ceiling) at every
// scored point.  The ceilings were measured on the primary sample and rounded
// up to two significant figures; --no-gate takes a fresh measurement (for the
// bounds generator and the attribution experiments) and gates nothing.
//
// One JSON record per run names the seed, the sample, the bounds file, and
// every row's worst absolute difference, worst relative, worst ULP, entry and
// point, exactly as measured: a failure is printed, never hidden, and no
// target is widened.

#include "excgrid/cuda/xc_batch.hpp"
#include "excgrid/kernel.hpp"
#include "xc_dispatch.cuh"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

namespace {

constexpr std::size_t kDefaultPoints = 100000;
constexpr std::uint64_t kPrimarySeed = 0x5843475249445834ull;
constexpr std::size_t kMaxEntries = 28;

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

    excgrid::BatchPointInputs Inputs(excgrid::ComponentMask mask) const {
        return {rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB, mask};
    }

    excgrid::BatchPointOutputs Outputs() {
        return {exc, vrhoA, vrhoB, vsigmaAa, vsigmaAb, vsigmaBb, vtauA, vtauB,
                pointStatus};
    }
};

// Log-spaced non-negative densities, a balanced and a strongly spin-polarized
// half, positive-semidefinite sigma blocks from a gradient vector, and
// non-negative tau - the same construction the host batch tests use.
void Fill(SoaBatch& batch, std::uint64_t seed) {
    SplitMix64 generator{seed};

    for (std::size_t i = 0; i < batch.rhoA.size(); ++i) {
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
    const std::uint64_t left = std::bit_cast<std::uint64_t>(first);
    const std::uint64_t right = std::bit_cast<std::uint64_t>(second);
    return left > right ? left - right : right - left;
}

// The eight first-derivative channels, in the order the JSON names them.
constexpr std::size_t kChannels = 8;
constexpr const char* kChannelNames[kChannels] = {"exc",    "vrhoA",    "vrhoB",    "vsigmaAa",
                                                  "vsigmaAb", "vsigmaBb", "vtauA", "vtauB"};

// The second-derivative entry classes, coarsest split the bounds table uses.
constexpr std::size_t kClasses = 4;
constexpr const char* kClassNames[kClasses] = {"rho.rho", "rho.sigma", "sigma.sigma", "tau"};

double ChannelValue(const SoaBatch& batch, std::size_t channel, std::size_t point) {
    switch (channel) {
    case 0: return batch.exc[point];
    case 1: return batch.vrhoA[point];
    case 2: return batch.vrhoB[point];
    case 3: return batch.vsigmaAa[point];
    case 4: return batch.vsigmaAb[point];
    case 5: return batch.vsigmaBb[point];
    case 6: return batch.vtauA[point];
    default: return batch.vtauB[point];
    }
}

const char* ComponentName(excgrid::Component component) {
    switch (component) {
    case excgrid::Component::RhoA: return "rhoA";
    case excgrid::Component::RhoB: return "rhoB";
    case excgrid::Component::SigmaAa: return "sigmaAa";
    case excgrid::Component::SigmaAb: return "sigmaAb";
    case excgrid::Component::SigmaBb: return "sigmaBb";
    case excgrid::Component::TauA: return "tauA";
    default: return "tauB";
    }
}

const char* EntryClass(const char* first, const char* second) {
    const auto isTau = [](const char* name) {
        return std::strcmp(name, "tauA") == 0 || std::strcmp(name, "tauB") == 0;
    };
    const auto isSigma = [](const char* name) {
        return std::strcmp(name, "sigmaAa") == 0 || std::strcmp(name, "sigmaAb") == 0
               || std::strcmp(name, "sigmaBb") == 0;
    };

    if (isTau(first) || isTau(second)) {
        return "tau";
    }

    if (isSigma(first) && isSigma(second)) {
        return "sigma.sigma";
    }

    return (isSigma(first) || isSigma(second)) ? "rho.sigma" : "rho.rho";
}

struct Worst {
    double absolute = 0.0;
    std::size_t absolutePoint = 0;
    double absoluteHost = 0.0;
    double absoluteDevice = 0.0;
    std::string absoluteEntry;
    double relative = 0.0;
    std::size_t relativePoint = 0;
    double relativeHost = 0.0;
    double relativeDevice = 0.0;
    std::string relativeEntry;
    std::uint64_t ulp = 0;
    std::size_t ulpPoint = 0;
    std::string ulpEntry;
    // The largest fraction of the 0.19.0 contract bar any point of the row
    // uses: |d - h| / max(contract_rel |h|, contract_abs).  <= 1 means the row
    // sits inside the bar; the worst rel and abs alone cannot decide that near
    // cancellation.
    double contractRatio = 0.0;
    std::size_t contractPoint = 0;
    double contractHost = 0.0;
    double contractDevice = 0.0;
    std::string contractEntry;
};

// The 0.19.0 cross-compiler contract, per tier.
constexpr double kContractRel[3] = {0.0, 1e-12, 1e-10};
constexpr double kContractAbs[3] = {0.0, 1e-14, 1e-12};

struct Failure {
    bool present = false;
    int tier = 1;
    std::string channel;
    std::string mask;
    std::size_t point = 0;
    std::string entry;
    double host = 0.0;
    double device = 0.0;
    double bound = 0.0;
};

void UpdateWorst(Worst& worst, double host, double device, std::size_t point,
                 std::string_view entry, int tier) {
    const double difference = std::abs(device - host);

    if (difference > worst.absolute) {
        worst.absolute = difference;
        worst.absolutePoint = point;
        worst.absoluteHost = host;
        worst.absoluteDevice = device;
        worst.absoluteEntry = std::string(entry);
    }

    const double contract =
        std::max(kContractRel[tier] * std::abs(host), kContractAbs[tier]);

    if (difference / contract > worst.contractRatio) {
        worst.contractRatio = difference / contract;
        worst.contractPoint = point;
        worst.contractHost = host;
        worst.contractDevice = device;
        worst.contractEntry = std::string(entry);
    }

    if (std::abs(host) > 0.0) {
        const double relative = difference / std::abs(host);

        if (relative > worst.relative) {
            worst.relative = relative;
            worst.relativePoint = point;
            worst.relativeHost = host;
            worst.relativeDevice = device;
            worst.relativeEntry = std::string(entry);
        }
    }

    const std::uint64_t ulp = UlpDistance(host, device);

    if (ulp > worst.ulp) {
        worst.ulp = ulp;
        worst.ulpPoint = point;
        worst.ulpEntry = std::string(entry);
    }
}

struct Bound {
    double relative = 0.0;
    double absolute = 0.0;
};

using BoundKey = std::tuple<std::string, int, std::string>;

// The committed bounds: one line per row, "first|second functional channel
// rel_ceiling abs_ceiling" followed by the measurement columns the generator
// keeps for the record.  Comments and blank lines are skipped.
bool LoadBounds(const std::string& path, std::map<BoundKey, Bound>& bounds) {
    std::ifstream file(path);

    if (!file) {
        std::fprintf(stderr, "cannot read the bounds file %s\n", path.c_str());
        return false;
    }

    std::string line;

    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }

        std::istringstream stream(line);
        std::string layer;
        int tier = 0;
        std::string functional;
        std::string channel;
        double relative = 0.0;
        double absolute = 0.0;

        if (!(stream >> layer >> tier >> functional >> channel >> relative >> absolute)) {
            std::fprintf(stderr, "malformed bounds line: %s\n", line.c_str());
            return false;
        }

        bounds[BoundKey(functional, tier, channel)] = Bound{relative, absolute};
    }

    return true;
}

const Bound* FindBound(const std::map<BoundKey, Bound>& bounds, const std::string& functional,
                       int tier, const std::string& channel) {
    const auto found = bounds.find(BoundKey(functional, tier, channel));
    return found == bounds.end() ? nullptr : &found->second;
}

void PrintFailure(const Failure& failure) {
    std::fprintf(stderr,
                 "FAIL tier %d %s mask=%s point=%zu entry=%s host=%.17g device=%.17g "
                 "bound=%.3g\n",
                 failure.tier, failure.channel.c_str(), failure.mask.c_str(), failure.point,
                 failure.entry.c_str(), failure.host, failure.device, failure.bound);
}

std::string JsonEscape(const std::string& text) {
    std::string escaped;
    escaped.reserve(text.size());

    for (const char character : text) {
        if (character == '\\' || character == '"') {
            escaped += '\\';
        }

        escaped += character;
    }

    return escaped;
}

struct ChannelReport {
    Worst worst;
    Failure failure;
};

void PrintWorst(std::FILE* out, const Worst& worst, const char* entryFallback) {
    std::fprintf(out,
                 "\"worst_abs\":%.17g,\"abs_point\":%zu,\"abs_host\":%.17g,"
                 "\"abs_device\":%.17g,\"abs_entry\":\"%s\",\"worst_rel\":%.17g,"
                 "\"rel_point\":%zu,\"rel_host\":%.17g,\"rel_device\":%.17g,\"entry\":\"%s\","
                 "\"worst_ulp\":%llu,\"ulp_point\":%zu,"
                 "\"contract_ratio\":%.6g,\"contract_point\":%zu,\"contract_host\":%.17g,"
                 "\"contract_device\":%.17g,\"contract_entry\":\"%s\"",
                 worst.absolute, worst.absolutePoint, worst.absoluteHost, worst.absoluteDevice,
                 worst.absoluteEntry.empty() ? entryFallback : worst.absoluteEntry.c_str(),
                 worst.relative, worst.relativePoint, worst.relativeHost, worst.relativeDevice,
                 worst.relativeEntry.empty() ? entryFallback : worst.relativeEntry.c_str(),
                 static_cast<unsigned long long>(worst.ulp), worst.ulpPoint,
                 worst.contractRatio, worst.contractPoint, worst.contractHost,
                 worst.contractDevice, worst.contractEntry.c_str());
}

} // namespace

int main(int argc, char** argv) {
    std::size_t points = kDefaultPoints;
    std::uint64_t seed = kPrimarySeed;
    bool gate = true;
    std::string jsonPath;
    std::string boundsPath = EXCGRID_CUDA_PARITY_BOUNDS_PATH;

    for (int argument = 1; argument < argc; ++argument) {
        const std::string_view option(argv[argument]);

        if (option == "--no-gate") {
            gate = false;
        } else if (option == "--json" && argument + 1 < argc) {
            jsonPath = argv[++argument];
        } else if (option == "--bounds" && argument + 1 < argc) {
            boundsPath = argv[++argument];
        } else if (option == "--seed" && argument + 1 < argc) {
            seed = std::strtoull(argv[++argument], nullptr, 0);
        } else if (option == "--points" && argument + 1 < argc) {
            points = static_cast<std::size_t>(std::strtoull(argv[++argument], nullptr, 0));
        } else {
            std::fprintf(stderr,
                         "usage: %s [--seed 0x...] [--points N] [--json PATH] "
                         "[--bounds PATH] [--no-gate]\n",
                         argv[0]);
            return 2;
        }
    }

    std::map<BoundKey, Bound> bounds;

    // A measurement run (--no-gate) does not consult the committed table; it
    // exists to produce the numbers a new table is generated from.
    if (gate && !LoadBounds(boundsPath, bounds)) {
        return 2;
    }

    SoaBatch hostBatch(points);
    SoaBatch deviceBatch(points);
    SoaBatch hostSecondBatch(points);
    SoaBatch deviceSecondBatch(points);
    Fill(hostBatch, seed);
    Fill(deviceBatch, seed);
    Fill(hostSecondBatch, seed);
    Fill(deviceSecondBatch, seed);

    std::vector<double> hostUpper(kMaxEntries * points);
    std::vector<double> deviceUpper(kMaxEntries * points);

    std::FILE* json = stdout;

    if (!jsonPath.empty()) {
        json = std::fopen(jsonPath.c_str(), "w");

        if (json == nullptr) {
            std::fprintf(stderr, "cannot write %s\n", jsonPath.c_str());
            return 2;
        }
    }

    const std::string escapedBounds = JsonEscape(boundsPath);
    std::fprintf(json,
                 "{\"schema\":2,\"seed\":\"0x%016llx\",\"points_per_functional\":%zu,"
                 "\"gated\":%s,\"bounds_file\":\"%s\",\"functions\":[",
                 static_cast<unsigned long long>(seed), points, gate ? "true" : "false",
                 escapedBounds.c_str());

    bool allPass = true;
    bool firstFunction = true;

    for (const std::string_view nameView : excgrid::FunctionalNames()) {
        const std::string name(nameView);
        // Host-only rows have no device arm (the device refuses them by name),
        // and range-separated names are not resolved by the plain lookup; the
        // parity harness compares only functionals the device can evaluate.
        const int deviceId = excgrid::device::FindDeviceFunctionalId(name.c_str());
        if (deviceId < 0 || excgrid::device::DeviceIsHostOnly(deviceId)) {
            continue;
        }
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);
        if (functional == nullptr) {
            continue;
        }

        const excgrid::ComponentMask required = functional->RequiredMask();
        const excgrid::ComponentMask collinear = excgrid::ComponentMask::Collinear();

        const std::uint32_t activeBits =
            collinear.bits & functional->SecondDerivativeMask().bits;
        const std::size_t components = excgrid::ComponentMask{activeBits}.ActiveCount();
        const std::size_t entries = components * (components + 1) / 2;

        // The entry's component pair and class, in the active identifier order.
        std::vector<std::string> entryNames(entries);
        std::vector<std::string> entryClasses(entries);
        bool classPresent[4] = {};
        {
            std::size_t index = 0;
            for (std::size_t i = 0; i < components; ++i) {
                for (std::size_t j = i; j < components; ++j) {
                    const char* first = ComponentName(static_cast<excgrid::Component>(i));
                    const char* second = ComponentName(static_cast<excgrid::Component>(j));
                    entryNames[index] = std::string(first) + "." + second;
                    entryClasses[index] = EntryClass(first, second);
                    ++index;
                }
            }

            for (const std::string& entryClass : entryClasses) {
                for (std::size_t k = 0; k < 4; ++k) {
                    if (entryClass == kClassNames[k]) {
                        classPresent[k] = true;
                    }
                }
            }
        }

        ChannelReport channels[kChannels];
        ChannelReport classes[4];
        bool statusParity = true;
        bool tierOneBitwise = true;

        const Bound* channelBounds[kChannels] = {};
        const Bound* classBounds[4] = {};

        if (gate) {
            for (std::size_t channel = 0; channel < kChannels; ++channel) {
                channelBounds[channel] = FindBound(bounds, name, 1, kChannelNames[channel]);

                if (channelBounds[channel] == nullptr) {
                    std::fprintf(stderr, "no committed bound for %s tier 1 %s\n", name.c_str(),
                                 kChannelNames[channel]);
                    return 2;
                }
            }

            for (std::size_t classIndex = 0; classIndex < 4; ++classIndex) {
                if (!classPresent[classIndex]) {
                    continue;
                }

                classBounds[classIndex] = FindBound(bounds, name, 2, kClassNames[classIndex]);

                if (classBounds[classIndex] == nullptr) {
                    std::fprintf(stderr, "no committed bound for %s tier 2 %s\n", name.c_str(),
                                 kClassNames[classIndex]);
                    return 2;
                }
            }
        }

        excgrid::ComponentMask masks[2] = {required, collinear};
        const std::size_t maskCount = required.bits == collinear.bits ? 1 : 2;

        for (std::size_t maskIndex = 0; maskIndex < maskCount; ++maskIndex) {
            const excgrid::ComponentMask mask = masks[maskIndex];
            const std::string maskName = maskIndex == 0 ? "required" : "collinear";

            // Tier 1: the host batch against the CUDA batch.
            excgrid::BatchPointOutputs hostOutputs = hostBatch.Outputs();
            excgrid::BatchPointOutputs deviceOutputs = deviceBatch.Outputs();

            if (excgrid::xc::EvaluateBatchHost(*functional, hostBatch.Inputs(mask), hostOutputs)
                    != excgrid::xc::XcStatus::kSuccess
                || excgrid::xc::EvaluateBatchCuda(*functional, deviceBatch.Inputs(mask),
                                                  deviceOutputs)
                       != excgrid::xc::XcStatus::kSuccess) {
                std::fprintf(stderr, "%s: batch refusal on the %s mask\n", name.c_str(),
                             maskName.c_str());
                allPass = false;
                continue;
            }

            for (std::size_t i = 0; i < points; ++i) {
                if (hostBatch.pointStatus[i] != deviceBatch.pointStatus[i]) {
                    statusParity = false;
                }
            }

            for (std::size_t channel = 0; channel < kChannels; ++channel) {
                for (std::size_t i = 0; i < points; ++i) {
                    const double host = ChannelValue(hostBatch, channel, i);
                    const double device = ChannelValue(deviceBatch, channel, i);
                    UpdateWorst(channels[channel].worst, host, device, i, kChannelNames[channel], 1);

                    if (gate && !channels[channel].failure.present) {
                        const Bound* bound = channelBounds[channel];
                        const double boundValue =
                            std::max(bound->relative * std::abs(host), bound->absolute);

                        if (!(std::abs(device - host) <= boundValue)) {
                            channels[channel].failure = Failure{true, 1, kChannelNames[channel],
                                                                maskName, i, kChannelNames[channel],
                                                                host, device, boundValue};
                            allPass = false;
                        }
                    }
                }
            }

            // Tier 2: the host materialising batch against the device one.
            excgrid::BatchPointOutputs hostSecondOutputs = hostSecondBatch.Outputs();
            excgrid::BatchPointOutputs deviceSecondOutputs = deviceSecondBatch.Outputs();
            excgrid::xc::BatchSecondDerivativeOutputs hostSecond{
                std::span<double>(hostUpper.data(), entries * points), {}, 0};
            excgrid::xc::BatchSecondDerivativeOutputs deviceSecond{
                std::span<double>(deviceUpper.data(), entries * points), {}, 0};

            if (excgrid::xc::EvaluateBatchHostSecondDerivatives(
                    *functional, hostSecondBatch.Inputs(mask), hostSecondOutputs, hostSecond)
                    != excgrid::xc::XcStatus::kSuccess
                || excgrid::xc::EvaluateBatchCudaSecondDerivatives(
                       *functional, deviceSecondBatch.Inputs(mask), deviceSecondOutputs,
                       deviceSecond)
                       != excgrid::xc::XcStatus::kSuccess) {
                std::fprintf(stderr, "%s: second-derivative refusal on the %s mask\n",
                             name.c_str(), maskName.c_str());
                allPass = false;
                continue;
            }

            if (hostSecond.entries != entries || deviceSecond.entries != entries) {
                std::fprintf(stderr, "%s: entry count disagreement\n", name.c_str());
                allPass = false;
                continue;
            }

            for (std::size_t i = 0; i < points; ++i) {
                if (hostSecondBatch.pointStatus[i] != deviceSecondBatch.pointStatus[i]) {
                    statusParity = false;
                }

                // The tier-2 call's first-derivative outputs are the same code
                // as the tier-1 call; any difference is a composition bug.
                if (ChannelValue(deviceSecondBatch, 0, i) != ChannelValue(deviceBatch, 0, i)) {
                    tierOneBitwise = false;
                }

                for (std::size_t channel = 1; channel < kChannels; ++channel) {
                    if (ChannelValue(deviceSecondBatch, channel, i)
                        != ChannelValue(deviceBatch, channel, i)) {
                        tierOneBitwise = false;
                    }
                }
            }

            for (std::size_t entry = 0; entry < entries; ++entry) {
                std::size_t classIndex = 0;

                while (std::string_view(kClassNames[classIndex]) != entryClasses[entry]) {
                    ++classIndex;
                }

                for (std::size_t i = 0; i < points; ++i) {
                    const double host = hostUpper[entry * points + i];
                    const double device = deviceUpper[entry * points + i];
                    UpdateWorst(classes[classIndex].worst, host, device, i, entryNames[entry], 2);

                    if (gate && !classes[classIndex].failure.present) {
                        const Bound* bound = classBounds[classIndex];
                        const double boundValue =
                            std::max(bound->relative * std::abs(host), bound->absolute);

                        if (!(std::abs(device - host) <= boundValue)) {
                            classes[classIndex].failure = Failure{
                                true, 2, kClassNames[classIndex], maskName, i,
                                entryNames[entry], host, device, boundValue};
                            allPass = false;
                        }
                    }
                }
            }
        }

        if (!statusParity) {
            std::fprintf(stderr, "%s: device point statuses differ from the host's\n",
                         name.c_str());
            allPass = false;
        }

        if (!tierOneBitwise) {
            std::fprintf(stderr,
                         "%s: the tier-2 call's first derivatives are not bitwise the "
                         "tier-1 call's\n",
                         name.c_str());
            allPass = false;
        }

        std::fprintf(json, firstFunction ? "\n" : ",\n");
        firstFunction = false;
        std::fprintf(json, "{\"name\":\"%s\",\"entries\":%zu,", name.c_str(), entries);

        std::fprintf(json, "\"tier1\":{");
        for (std::size_t channel = 0; channel < kChannels; ++channel) {
            std::fprintf(json, "%s\"%s\":{", channel == 0 ? "" : ",", kChannelNames[channel]);
            PrintWorst(json, channels[channel].worst, kChannelNames[channel]);

            if (channels[channel].failure.present) {
                const Failure& failure = channels[channel].failure;
                std::fprintf(json,
                             ",\"failure\":{\"mask\":\"%s\",\"point\":%zu,\"host\":%.17g,"
                             "\"device\":%.17g,\"bound\":%.3g}",
                             failure.mask.c_str(), failure.point, failure.host, failure.device,
                             failure.bound);
            }

            std::fprintf(json, "}");
        }

        std::fprintf(json, "},\"tier2\":{");
        bool firstClass = true;
        for (std::size_t classIndex = 0; classIndex < kClasses; ++classIndex) {
            if (!classPresent[classIndex]) {
                continue;
            }

            std::fprintf(json, "%s\"%s\":{", firstClass ? "" : ",", kClassNames[classIndex]);
            firstClass = false;
            PrintWorst(json, classes[classIndex].worst, kClassNames[classIndex]);

            if (classes[classIndex].failure.present) {
                const Failure& failure = classes[classIndex].failure;
                std::fprintf(json,
                             ",\"failure\":{\"mask\":\"%s\",\"point\":%zu,\"entry\":\"%s\","
                             "\"host\":%.17g,\"device\":%.17g,\"bound\":%.3g}",
                             failure.mask.c_str(), failure.point, failure.entry.c_str(),
                             failure.host, failure.device, failure.bound);
            }

            std::fprintf(json, "}");
        }

        std::fprintf(json, "},\"status_parity\":%s,\"tier1_bitwise\":%s}",
                     statusParity ? "true" : "false", tierOneBitwise ? "true" : "false");

        for (std::size_t channel = 0; channel < kChannels; ++channel) {
            if (channels[channel].failure.present) {
                std::fprintf(stderr, "%s: ", name.c_str());
                PrintFailure(channels[channel].failure);
            }
        }

        for (std::size_t classIndex = 0; classIndex < kClasses; ++classIndex) {
            if (classes[classIndex].failure.present) {
                std::fprintf(stderr, "%s: ", name.c_str());
                PrintFailure(classes[classIndex].failure);
            }
        }
    }

    std::fprintf(json, "\n],\"pass\":%s}\n", allPass ? "true" : "false");

    if (json != stdout) {
        std::fclose(json);
    }

    return allPass ? 0 : 1;
}
