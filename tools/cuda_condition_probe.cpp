// The condition probe behind the CUDA parity record's named exceptions.
//
// Reads targets from a file, one per line: "functional tier entry point",
// where tier 1's entry is a Component value and tier 2's entry is the packed
// upper-triangle index in the functional's own width.  For each target it
// reproduces the parity harness's point (the same SplitMix64 stream, the same
// construction and the same seed), evaluates the host scalar path, perturbs
// each supplied input by one ULP in both directions, and prints how far the
// value moved.
//
// A host/device difference no larger than a one-ULP input response is an
// amplification of last-digit arithmetic at an ill-conditioned point, not a
// composition defect; the parity record cites this probe for that statement.
//
// It shares the harness's generator on purpose: it must reproduce the exact
// points the measurement names.

#include "excgrid/kernel.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>

namespace {

constexpr std::uint64_t kSeed = 0x5843475249445834ull; // the parity harness's primary seed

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

struct Point {
    double rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB;
};

// The harness's Fill, point 0 through `index`.
Point Generate(long index, std::uint64_t seed) {
    SplitMix64 generator{seed};
    Point point{};

    for (long i = 0; i <= index; ++i) {
        const double u = generator.Uniform();
        const double rho = std::pow(10.0, -8.0 + 10.0 * u);
        const double polarization = (i % 2 == 0) ? 0.0 : 0.9 * generator.Uniform();
        point.rhoA = 0.5 * rho * (1.0 + polarization);
        point.rhoB = 0.5 * rho * (1.0 - polarization);
        const double gx = 0.3 * (generator.Uniform() - 0.5);
        const double gy = 0.3 * (generator.Uniform() - 0.5);
        const double gz = 0.3 * (generator.Uniform() - 0.5);
        point.sigmaAa = gx * gx + 1e-30;
        point.sigmaAb = gx * gy;
        point.sigmaBb = gy * gy + gz * gz + 1e-30;
        const double tauWiesA = point.sigmaAa / (8.0 * std::max(point.rhoA, 1e-30));
        const double tauWiesB = point.sigmaBb / (8.0 * std::max(point.rhoB, 1e-30));
        point.tauA = tauWiesA + 0.6 * point.rhoA * (1.0 + 0.1 * generator.Uniform());
        point.tauB = tauWiesB + 0.6 * point.rhoB * (1.0 + 0.1 * generator.Uniform());
    }

    return point;
}

excgrid::PointInputs Inputs(const Point& point) {
    excgrid::PointInputs inputs;
    inputs.Set(excgrid::Component::RhoA, point.rhoA);
    inputs.Set(excgrid::Component::RhoB, point.rhoB);
    inputs.Set(excgrid::Component::SigmaAa, point.sigmaAa);
    inputs.Set(excgrid::Component::SigmaAb, point.sigmaAb);
    inputs.Set(excgrid::Component::SigmaBb, point.sigmaBb);
    inputs.Set(excgrid::Component::TauA, point.tauA);
    inputs.Set(excgrid::Component::TauB, point.tauB);
    return inputs;
}

double ValueAt(const excgrid::XcFunctional& functional, const excgrid::PointInputs& inputs,
               int tier, int entry) {
    excgrid::PointResult result;

    if (tier == 1) {
        if (functional.EvaluatePoint(inputs, result) != excgrid::KernelStatus::kOk) {
            return std::nan("");
        }
        return result.first[entry];
    }

    excgrid::PointSecondDerivativeMatrix matrix;
    if (functional.EvaluatePointMaterialising(inputs, result, matrix)
        != excgrid::KernelStatus::kOk) {
        return std::nan("");
    }
    return matrix.upper[entry];
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2 || argc > 3) {
        std::fprintf(stderr, "usage: %s TARGETS_FILE [SEED]\n"
                             "  each line: functional tier entry point\n"
                             "  SEED defaults to the parity harness's primary seed\n",
                     argv[0]);
        return 2;
    }

    const std::uint64_t seed =
        argc == 3 ? std::strtoull(argv[2], nullptr, 0) : kSeed;

    std::ifstream targets(argv[1]);

    if (!targets) {
        std::fprintf(stderr, "cannot read %s\n", argv[1]);
        return 2;
    }

    std::printf("functional,tier,entry,point,value,moved\n");

    const excgrid::Component components[7] = {
        excgrid::Component::RhoA,    excgrid::Component::RhoB,
        excgrid::Component::SigmaAa, excgrid::Component::SigmaAb,
        excgrid::Component::SigmaBb, excgrid::Component::TauA,
        excgrid::Component::TauB,
    };

    std::string line;

    while (std::getline(targets, line)) {
        std::istringstream stream(line);
        std::string name;
        int tier = 0;
        int entry = 0;
        long point = 0;

        if (!(stream >> name >> tier >> entry >> point)) {
            std::fprintf(stderr, "malformed target: %s\n", line.c_str());
            return 2;
        }

        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);

        if (functional == nullptr) {
            std::fprintf(stderr, "unknown functional: %s\n", name.c_str());
            return 2;
        }

        const excgrid::PointInputs base = Inputs(Generate(point, seed));
        const double value = ValueAt(*functional, base, tier, entry);
        double moved = 0.0;

        for (const excgrid::Component component : components) {
            const int slot = static_cast<int>(component);
            const double original = base.values[static_cast<std::size_t>(slot)];

            for (const double direction : {1.0, -1.0}) {
                excgrid::PointInputs perturbed = base;
                perturbed.values[static_cast<std::size_t>(slot)] =
                    std::nextafter(original, direction * INFINITY);

                if (perturbed.values[static_cast<std::size_t>(slot)] == original) {
                    continue;
                }

                const double candidate = ValueAt(*functional, perturbed, tier, entry);

                if (std::isfinite(candidate)) {
                    moved = std::max(moved, std::abs(candidate - value));
                }
            }
        }

        std::printf("%s,%d,%d,%ld,%.17g,%.17g\n", name.c_str(), tier, entry, point, value,
                    moved);
    }

    return 0;
}
