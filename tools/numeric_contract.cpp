// The numeric-contract harness: a fixed, deterministic input set evaluated
// across every registered functional on the first- and second-derivative
// tiers, written as JSON with exact hexfloat values.  A candidate build's
// output is compared against a committed reference from the pinned
// linux-x86_64/GCC leg by tools/numeric_contract_compare.py: no bitwise
// identity is promised across compilers, the comparison's per-quantity bars
// are the contract.
//
// The fixture lives in a committed file of exact hexfloat values
// (tests/numeric_contract/fixture.txt), generated once by `--emit-fixture`
// from the version-1 generator in this source: every leg evaluates the same
// binary64 values, so no libm difference in fixture construction can leak
// into the comparison.  The file is hashed (SHA-256) into every output.
//
// Fixture version 1: the five points of the SymPy second-derivative
// cross-check, boundary points on both sides of the generated kernels' input
// guards (rho + 1e-16 and SigmaGuard = 1e-300), log-spaced density/tau sets,
// spin-balanced and strongly polarized sets, and a SplitMix64 extension with a
// fixed seed.  Sigma entries are built from gradient vectors and their dot
// products, so every point's sigma block is physically consistent.
//
// Usage: excgrid-numeric-contract --fixture <fixture.txt> [--revision <sha>]
//        excgrid-numeric-contract --emit-fixture

#include "excgrid/kernel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numbers>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace {

using excgrid::Component;
using excgrid::KernelStatus;
using excgrid::PointInputs;
using excgrid::PointResult;
using excgrid::PointSecondDerivativeMatrix;

// The seven components every tier spans, in identifier order.
constexpr std::array<Component, 7> kComponents = {
    Component::RhoA, Component::RhoB, Component::SigmaAa,
    Component::SigmaAb, Component::SigmaBb, Component::TauA, Component::TauB};

const char* ComponentName(Component component) {
    switch (component)
    {
    case Component::RhoA:
        return "rhoA";
    case Component::RhoB:
        return "rhoB";
    case Component::SigmaAa:
        return "sigmaAa";
    case Component::SigmaAb:
        return "sigmaAb";
    case Component::SigmaBb:
        return "sigmaBb";
    case Component::TauA:
        return "tauA";
    default:
        return "tauB";
    }
}

const char* StatusName(KernelStatus status) {
    switch (status)
    {
    case KernelStatus::kOk:
        return "kOk";
    case KernelStatus::kRefusedUnsupportedCapability:
        return "kRefusedUnsupportedCapability";
    case KernelStatus::kRefusedMissingProvider:
        return "kRefusedMissingProvider";
    case KernelStatus::kRefusedExhaustedCapacity:
        return "kRefusedExhaustedCapacity";
    case KernelStatus::kRefusedVersionMismatch:
        return "kRefusedVersionMismatch";
    case KernelStatus::kRefusedUnsupportedCombination:
        return "kRefusedUnsupportedCombination";
    case KernelStatus::kRefusedSecondDerivativeCoverage:
        return "kRefusedSecondDerivativeCoverage";
    default:
        return "kRefusedThirdDerivativeCoverage";
    }
}

// One value in its exact spelling: hexfloat, NaN/Inf named portably.
void PrintHex(double value) {
    if (std::isnan(value))
    {
        std::printf("\"nan\"");
    }
    else if (std::isinf(value))
    {
        std::printf(value > 0.0 ? "\"inf\"" : "\"-inf\"");
    }
    else
    {
        std::printf("\"%a\"", value);
    }
}

// ---- SHA-256 (the fixture's digest travels with every output) --------------

struct Sha256 {
    std::uint32_t state[8] = {0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
                              0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u};
    std::uint64_t bits = 0;
    std::uint8_t block[64] = {};
    std::size_t fill = 0;

    static std::uint32_t Rotate(std::uint32_t value, int count) {
        return (value >> count) | (value << (32 - count));
    }

    void Compress() {
        static constexpr std::uint32_t kRound[64] = {
            0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u,
            0x923f82a4u, 0xab1c5ed5u, 0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u,
            0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u, 0xe49b69c1u, 0xefbe4786u,
            0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
            0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u,
            0x06ca6351u, 0x14292967u, 0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u,
            0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u, 0xa2bfe8a1u, 0xa81a664bu,
            0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
            0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au,
            0x5b9cca4fu, 0x682e6ff3u, 0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
            0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u};
        std::uint32_t w[64];

        for (int i = 0; i < 16; ++i)
        {
            w[i] = (static_cast<std::uint32_t>(block[4 * i]) << 24) |
                   (static_cast<std::uint32_t>(block[4 * i + 1]) << 16) |
                   (static_cast<std::uint32_t>(block[4 * i + 2]) << 8) |
                   static_cast<std::uint32_t>(block[4 * i + 3]);
        }

        for (int i = 16; i < 64; ++i)
        {
            const std::uint32_t s0 =
                Rotate(w[i - 15], 7) ^ Rotate(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const std::uint32_t s1 =
                Rotate(w[i - 2], 17) ^ Rotate(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }

        std::uint32_t a = state[0], b = state[1], c = state[2], d = state[3];
        std::uint32_t e = state[4], f = state[5], g = state[6], h = state[7];

        for (int i = 0; i < 64; ++i)
        {
            const std::uint32_t s1 = Rotate(e, 6) ^ Rotate(e, 11) ^ Rotate(e, 25);
            const std::uint32_t choice = (e & f) ^ (~e & g);
            const std::uint32_t t1 = h + s1 + choice + kRound[i] + w[i];
            const std::uint32_t s0 = Rotate(a, 2) ^ Rotate(a, 13) ^ Rotate(a, 22);
            const std::uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
            const std::uint32_t t2 = s0 + majority;
            h = g;
            g = f;
            f = e;
            e = d + t1;
            d = c;
            c = b;
            b = a;
            a = t1 + t2;
        }

        state[0] += a;
        state[1] += b;
        state[2] += c;
        state[3] += d;
        state[4] += e;
        state[5] += f;
        state[6] += g;
        state[7] += h;
    }

    void Update(const std::uint8_t* data, std::size_t size) {
        bits += 8u * size;

        while (size > 0)
        {
            const std::size_t take = std::min(64 - fill, size);
            std::memcpy(block + fill, data, take);
            fill += take;
            data += take;
            size -= take;

            if (fill == 64)
            {
                Compress();
                fill = 0;
            }
        }
    }

    std::array<std::uint8_t, 32> Finish() {
        const std::uint64_t total = bits;
        const std::uint8_t one = 0x80;
        Update(&one, 1);
        const std::uint8_t zero = 0;
        const std::uint64_t remaining = (fill <= 56) ? (56 - fill) : (120 - fill);

        for (std::uint64_t i = 0; i < remaining; ++i)
        {
            Update(&zero, 1);
        }

        std::uint8_t length[8];

        for (int i = 0; i < 8; ++i)
        {
            length[7 - i] = static_cast<std::uint8_t>(total >> (8 * i));
        }

        Update(length, 8);
        std::array<std::uint8_t, 32> digest = {};

        for (int i = 0; i < 8; ++i)
        {
            digest[4 * i] = static_cast<std::uint8_t>(state[i] >> 24);
            digest[4 * i + 1] = static_cast<std::uint8_t>(state[i] >> 16);
            digest[4 * i + 2] = static_cast<std::uint8_t>(state[i] >> 8);
            digest[4 * i + 3] = static_cast<std::uint8_t>(state[i]);
        }

        return digest;
    }
};

std::string HexDigest(const std::string& bytes) {
    Sha256 hasher;
    hasher.Update(reinterpret_cast<const std::uint8_t*>(bytes.data()), bytes.size());
    const std::array<std::uint8_t, 32> digest = hasher.Finish();
    static constexpr char kHex[] = "0123456789abcdef";
    std::string text;

    for (const std::uint8_t byte : digest)
    {
        text.push_back(kHex[byte >> 4]);
        text.push_back(kHex[byte & 15u]);
    }

    return text;
}

// ---- the fixture generator (version 1) -------------------------------------

// The generated kernels' additive guards: rho enters as rho + 1e-16, sigma as
// sigma + SigmaGuard (1e-300).
constexpr double kRhoGuard = 1e-16;
constexpr double kSigmaGuard = 1e-300;

struct SplitMix64 {
    std::uint64_t state;

    std::uint64_t Next() {
        state += 0x9E3779B97F4A7C15ull;
        std::uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    }

    // Uniform in [0, 1).
    double Uniform() {
        return static_cast<double>(Next() >> 11) * 0x1.0p-53;
    }
};

// The tau guess the SymPy cross-check uses: 1.1 times the uniform value.
double TauGuess(double rho) {
    return 1.1 * 0.3 * std::pow(6.0 * std::numbers::pi * std::numbers::pi, 2.0 / 3.0) *
           std::pow(rho + kRhoGuard, 5.0 / 3.0);
}

struct Point {
    std::string kind;
    std::array<double, 7> value; // rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB
};

// A unit direction from three uniforms, and a gradient of the given magnitude.
std::array<double, 3> Direction(SplitMix64& rng) {
    const double z = 2.0 * rng.Uniform() - 1.0;
    const double angle = 2.0 * std::numbers::pi * rng.Uniform();
    const double radius = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {radius * std::cos(angle), radius * std::sin(angle), z};
}

Point MakePoint(const char* kind,
                double rhoA,
                double rhoB,
                const std::array<double, 3>& ga,
                const std::array<double, 3>& gb) {
    const double sigmaAa = ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2];
    const double sigmaBb = gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2];
    Point point;
    point.kind = kind;

    // tau above the Pauli bound: tau = tau_uniform-guess + sigma/(8 rho).  A
    // tau below sigma/(8 rho) is not a physical density, and the tau-tier
    // expressions near that regime reach 1e50 and beyond, where a relative
    // comparison measures chaos, not the compiler.
    point.value = {rhoA,
                   rhoB,
                   sigmaAa,
                   ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2],
                   sigmaBb,
                   TauGuess(rhoA) + sigmaAa / (8.0 * (rhoA + kRhoGuard)),
                   TauGuess(rhoB) + sigmaBb / (8.0 * (rhoB + kRhoGuard))};
    return point;
}

std::vector<Point> Fixtures() {
    std::vector<Point> points;
    SplitMix64 rng{0x65786367726964ull}; // "excgrid"

    // The five points of the SymPy second-derivative cross-check, unchanged;
    // tau follows the same physical guess the cross-check uses.
    constexpr double kSympy[5][5] = {{0.31, 0.31, 0.05, 0.02, 0.05},
                                     {0.31, 0.22, 0.05, 0.02, 0.04},
                                     {1.00, 0.80, 0.20, 0.10, 0.15},
                                     {0.02, 0.01, 0.001, 0.0005, 0.0008},
                                     {0.31, 0.22, 1.00, 0.50, 0.80}};

    for (const auto& sympy : kSympy)
    {
        Point point;
        point.kind = "sympy";
        point.value = {sympy[0], sympy[1], sympy[2], sympy[3], sympy[4], TauGuess(sympy[0]),
                       TauGuess(sympy[1])};
        points.push_back(point);
    }

    // The rho guard: below, at and above 1e-16, on either channel, and the
    // exact zero the guards exist for.
    const double belowRho = std::nextafter(kRhoGuard, 0.0);
    const double aboveRho = std::nextafter(kRhoGuard, 2.0 * kRhoGuard);
    const std::array<double, 4> rhoGuards = {belowRho, kRhoGuard, aboveRho, 0.0};

    for (const double rho : rhoGuards)
    {
        const std::array<double, 3> ga = Direction(rng);
        const std::array<double, 3> gb = Direction(rng);
        points.push_back(MakePoint("boundary-rho-a", rho, 0.31, ga, gb));
        points.push_back(MakePoint("boundary-rho-b", 0.31, rho, ga, gb));
    }

    // The sigma guard: |ga|^2 below, at and above 1e-300.
    const double belowSigma = std::nextafter(kSigmaGuard, 0.0);
    const double aboveSigma = std::nextafter(kSigmaGuard, 2.0 * kSigmaGuard);

    for (const double sigma : {belowSigma, kSigmaGuard, aboveSigma})
    {
        const double magnitude = std::sqrt(sigma);
        const std::array<double, 3> unitA = Direction(rng);
        const std::array<double, 3> unitB = Direction(rng);
        const std::array<double, 3> ga = {unitA[0] * magnitude, unitA[1] * magnitude,
                                          unitA[2] * magnitude};
        points.push_back(MakePoint("boundary-sigma", 0.31, 0.22, ga, unitB));
    }

    // Log-spaced densities with a consistent reduced gradient, tau from the
    // physical guess.
    for (const double rho : {1e-16, 1e-12, 1e-8, 1e-4, 1e0, 1e2})
    {
        const double magnitude = std::pow(rho, 4.0 / 3.0) * 0.1;
        const std::array<double, 3> unitA = Direction(rng);
        const std::array<double, 3> unitB = Direction(rng);
        const std::array<double, 3> ga = {unitA[0] * magnitude, unitA[1] * magnitude,
                                          unitA[2] * magnitude};
        const std::array<double, 3> gb = {unitB[0] * magnitude, unitB[1] * magnitude,
                                          unitB[2] * magnitude};
        points.push_back(MakePoint("log", rho, rho, ga, gb));
    }

    // Spin sets: balanced, strongly polarized, and a tiny minority channel.
    {
        const std::array<double, 3> ga = Direction(rng);
        const std::array<double, 3> gb = Direction(rng);
        points.push_back(MakePoint("spin-balanced", 0.305, 0.305, ga, gb));
        points.push_back(MakePoint("spin-polarized", 0.58, 0.03, ga, gb));
        points.push_back(MakePoint("spin-minority", 0.61, kRhoGuard, ga, gb));
    }

    // The fixed-seed extension; rho log-uniform over the accepted domain,
    // gradients log-uniform in magnitude.
    for (int k = 0; k < 8; ++k)
    {
        const double rhoA = std::pow(10.0, -16.0 + 18.0 * rng.Uniform());
        const double rhoB = std::pow(10.0, -16.0 + 18.0 * rng.Uniform());
        // The reduced gradient |grad rho| / rho^(4/3) stays in [0.1, 1]: sigma
        // independent of the density would put the tau tier at reduced
        // gradients of 1e16, where the expressions reach 1e48 and a relative
        // comparison measures their conditioning, not the compiler.
        const double magnitudeA = std::pow(rhoA, 4.0 / 3.0) * std::pow(10.0, -1.0 + rng.Uniform());
        const double magnitudeB = std::pow(rhoB, 4.0 / 3.0) * std::pow(10.0, -1.0 + rng.Uniform());
        const std::array<double, 3> unitA = Direction(rng);
        const std::array<double, 3> unitB = Direction(rng);
        const std::array<double, 3> ga = {unitA[0] * magnitudeA, unitA[1] * magnitudeA,
                                          unitA[2] * magnitudeA};
        const std::array<double, 3> gb = {unitB[0] * magnitudeB, unitB[1] * magnitudeB,
                                          unitB[2] * magnitudeB};
        points.push_back(MakePoint("random", rhoA, rhoB, ga, gb));
    }

    return points;
}

// The committed fixture format: one line per point, the kind then the seven
// components as C99 hex floats (strtod reads them exactly on every leg).
void EmitFixture() {
    for (const Point& point : Fixtures())
    {
        std::printf("%s", point.kind.c_str());

        for (const double value : point.value)
        {
            std::printf(" %a", value);
        }

        std::printf("\n");
    }
}

std::vector<Point> ReadFixture(const std::string& text) {
    std::vector<Point> points;
    std::size_t begin = 0;

    while (begin < text.size())
    {
        std::size_t end = text.find('\n', begin);

        if (end == std::string::npos)
        {
            end = text.size();
        }

        std::string line = text.substr(begin, end - begin);
        begin = end + 1;

        if (line.empty() || line[0] == '#')
        {
            continue;
        }

        char kind[64] = {};
        double value[7] = {};
        const int fields = std::sscanf(line.c_str(),
                                       "%63s %la %la %la %la %la %la %la",
                                       kind, &value[0], &value[1], &value[2], &value[3],
                                       &value[4], &value[5], &value[6]);

        if (fields != 8)
        {
            std::fprintf(stderr, "malformed fixture line: %s\n", line.c_str());
            std::exit(2);
        }

        Point point;
        point.kind = kind;
        std::copy(std::begin(value), std::end(value), point.value.begin());
        points.push_back(point);
    }

    return points;
}

PointInputs Inputs(const Point& point) {
    PointInputs inputs;

    for (std::size_t i = 0; i < kComponents.size(); ++i)
    {
        inputs.Set(kComponents[i], point.value[i]);
    }

    return inputs;
}

void PrintPoint(std::size_t index, const Point& point) {
    std::printf("{\"id\":%zu,\"kind\":\"%s\"", index, point.kind.c_str());

    for (std::size_t i = 0; i < kComponents.size(); ++i)
    {
        std::printf(",\"%s\":", ComponentName(kComponents[i]));
        PrintHex(point.value[i]);
    }

    std::printf("}");
}

std::string Compiler() {
    std::string text;

#if defined(_MSC_VER)
    text = "msvc ";
    text += std::to_string(_MSC_VER);
#elif defined(__clang__)
    text = "clang ";
    text += __clang_version__;
#elif defined(__GNUC__)
    text = "gcc ";
    text += std::to_string(__GNUC__) + "." + std::to_string(__GNUC_MINOR__) + "." +
            std::to_string(__GNUC_PATCHLEVEL__);
#else
    text = "unknown";
#endif

    return text;
}

std::string Target() {
    std::string text;

#if defined(__x86_64__) || defined(_M_X64)
    text = "x86_64";
#elif defined(__aarch64__) || defined(_M_ARM64)
    text = "aarch64";
#else
    text = "unknown";
#endif

    text += "-";
    text += sizeof(void*) == 8 ? "64" : "32";
    return text;
}

bool ReadFile(const std::string& path, std::string& text) {
    std::FILE* file = std::fopen(path.c_str(), "rb");

    if (file == nullptr)
    {
        return false;
    }

    char buffer[4096];
    std::size_t got = 0;

    while ((got = std::fread(buffer, 1, sizeof(buffer), file)) > 0)
    {
        text.append(buffer, got);
    }

    std::fclose(file);
    return true;
}

} // namespace

int main(int argc, char** argv) {
    std::string_view revision = "unknown";
    std::string fixturePath;

    for (int i = 1; i < argc; ++i)
    {
        const std::string_view argument = argv[i];

        if (argument == "--revision" && i + 1 < argc)
        {
            revision = argv[++i];
        }
        else if (argument == "--fixture" && i + 1 < argc)
        {
            fixturePath = argv[++i];
        }
        else if (argument == "--emit-fixture")
        {
            EmitFixture();
            return 0;
        }
    }

    if (fixturePath.empty())
    {
        std::fprintf(stderr, "usage: %s --fixture <fixture.txt> [--revision <sha>]\n", argv[0]);
        return 2;
    }

    std::string fixtureText;

    if (!ReadFile(fixturePath, fixtureText))
    {
        std::fprintf(stderr, "cannot read fixture: %s\n", fixturePath.c_str());
        return 2;
    }

    const std::vector<Point> points = ReadFixture(fixtureText);
    const std::string digest = HexDigest(fixtureText);
    const std::span<const std::string_view> names = excgrid::FunctionalNames();

    std::printf("{\"schema\":1,\"harness\":\"excgrid_numeric_contract_v1\",");
    std::printf("\"fixture_version\":2,");
    std::printf("\"fixture_sha256\":\"%s\",", digest.c_str());
    std::printf("\"revision\":\"%s\",\"compiler\":\"%s\",\"target\":\"%s\",",
                std::string(revision).c_str(), Compiler().c_str(), Target().c_str());
#ifdef NDEBUG
    std::printf("\"build_type\":\"Release\",");
#else
    std::printf("\"build_type\":\"Debug\",");
#endif
#ifndef EXCGRID_FP_CONTRACT_STATE
#define EXCGRID_FP_CONTRACT_STATE "unknown"
#endif
    std::printf("\"fp_contract\":\"%s\",", EXCGRID_FP_CONTRACT_STATE);
    std::printf("\"fixture\":[");

    for (std::size_t i = 0; i < points.size(); ++i)
    {
        if (i != 0)
        {
            std::printf(",");
        }

        PrintPoint(i, points[i]);
    }

    std::printf("],\"results\":[");
    bool first = true;

    for (const std::string_view name : names)
    {
        const excgrid::XcFunctional* functional = excgrid::ResolveFunctional(name, {.rangeSeparatedExchange = true}).value_or(nullptr);

        if (functional == nullptr)
        {
            continue;
        }

        // Tier 1: the energy density and its first derivatives.
        for (std::size_t i = 0; i < points.size(); ++i)
        {
            const PointInputs inputs = Inputs(points[i]);
            PointResult result;
            const KernelStatus status = functional->EvaluatePoint(inputs, result);

            if (!first)
            {
                std::printf(",");
            }

            first = false;
            std::printf("\n");
            std::printf("{\"functional\":\"%s\",\"tier\":1,\"point\":%zu,\"status\":\"%s\"",
                        std::string(name).c_str(), i, StatusName(status));

            if (status == KernelStatus::kOk)
            {
                std::printf(",\"exc\":");
                PrintHex(result.exc);
                std::printf(",\"first\":[");

                for (std::size_t c = 0; c < kComponents.size(); ++c)
                {
                    if (c != 0)
                    {
                        std::printf(",");
                    }

                    PrintHex(result.first[excgrid::IndexOf(kComponents[c])]);
                }

                std::printf("]");
            }

            std::printf("}");
        }

        // Tier 2: the materialised second-derivative matrix.
        for (std::size_t i = 0; i < points.size(); ++i)
        {
            const PointInputs inputs = Inputs(points[i]);
            PointResult result;
            PointSecondDerivativeMatrix matrix;
            const KernelStatus status =
                functional->EvaluatePointMaterialising(inputs, result, matrix);

            std::printf(",\n");
            std::printf("{\"functional\":\"%s\",\"tier\":2,\"point\":%zu,\"status\":\"%s\"",
                        std::string(name).c_str(), i, StatusName(status));

            if (status == KernelStatus::kOk)
            {
                std::vector<std::size_t> active;

                for (std::size_t c = 0; c < kComponents.size(); ++c)
                {
                    if (matrix.mask.Test(kComponents[c]))
                    {
                        active.push_back(c);
                    }
                }

                std::printf(",\"components\":[");

                for (std::size_t k = 0; k < active.size(); ++k)
                {
                    std::printf(k == 0 ? "\"%s\"" : ",\"%s\"",
                                ComponentName(kComponents[active[k]]));
                }

                std::printf("],\"upper\":[");

                bool firstValue = true;

                for (std::size_t row = 0; row < active.size(); ++row)
                {
                    for (std::size_t column = row; column < active.size(); ++column)
                    {
                        if (!firstValue)
                        {
                            std::printf(",");
                        }

                        firstValue = false;
                        PrintHex(matrix.upper[row * active.size() - row * (row - 1) / 2 +
                                             (column - row)]);
                    }
                }

                std::printf("]");
            }

            std::printf("}");
        }
    }

    std::printf("\n]}\n");
    return 0;
}
