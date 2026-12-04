// The dispersion operation-count harness: builds the fixed argon fixtures and
// runs the fixed model matrix, writing one JSON document per invocation with
// the counters observed at the library's real loop, factorisation and solve
// sites, plus a scoped allocation high-water mark.  Counts are counts only:
// no wall-clock, throughput or cost-per-atom claim belongs in this record.
//
// Usage: excgrid-dispersion-counts --fixture <name> [--revision <sha>]
//        fixtures: argon_10x10x10_3A (N=1000, derivative order 1),
//                  argon_5x6x10_3A   (N=300,  derivative order 2)

#include "excgrid/d4.hpp"
#include "excgrid/dispersion.hpp"
#include "excgrid/internal/dispersion_counts.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <string>
#include <string_view>
#include <vector>

namespace {

// ---- the scoped allocation tracker ----------------------------------------
//
// The executable replaces the global operator new and operator delete with a
// malloc-backed pair carrying an 8-byte size header; the counter is active
// only around one evaluated model, so the peak and the total cover exactly the
// library call and nothing before or after it.  The library allocates through
// std::vector only, which uses these global operators; the tracker does not
// intercept malloc reached through a C runtime by other libraries, and no
// such library is linked into this tool.

struct AllocationTotals {
    std::uint64_t count = 0;   ///< Allocation calls observed.
    std::uint64_t live = 0;    ///< Bytes live at the current instant.
    std::uint64_t peak = 0;    ///< Peak live bytes.
    std::uint64_t total = 0;   ///< Sum of every observed allocation.
    std::uint64_t largest = 0; ///< Largest single allocation.
    bool active = false;
};

AllocationTotals gAllocations;

} // namespace

void* operator new(std::size_t size) {
    constexpr std::size_t kHeader = sizeof(std::max_align_t);
    void* block = std::malloc(size + kHeader);

    if (block == nullptr)
    {
        throw std::bad_alloc();
    }

    *static_cast<std::size_t*>(block) = size;
    void* payload = static_cast<char*>(block) + kHeader;

    if (gAllocations.active)
    {
        gAllocations.count += 1;
        gAllocations.live += size;
        gAllocations.total += size;

        if (gAllocations.live > gAllocations.peak)
        {
            gAllocations.peak = gAllocations.live;
        }

        if (size > gAllocations.largest)
        {
            gAllocations.largest = size;
        }
    }

    return payload;
}

void operator delete(void* payload) noexcept {
    if (payload == nullptr)
    {
        return;
    }

    constexpr std::size_t kHeader = sizeof(std::max_align_t);
    void* block = static_cast<char*>(payload) - kHeader;
    const std::size_t size = *static_cast<std::size_t*>(block);

    if (gAllocations.active)
    {
        gAllocations.live -= size;
    }

    std::free(block);
}

void operator delete(void* payload, std::size_t) noexcept {
    operator delete(payload);
}

namespace {

// ---- the fixtures ----------------------------------------------------------

// One angstrom in Bohr (CODATA 2018).
constexpr double kAngstromToBohr = 1.8897261246257702;

// The counting policy the records state: the pair and three-body cutoffs are
// raised to 60 angstrom, above every fixture's diameter (46.8 angstrom at
// N=1000), so no visited pair or triple is cutoff-pruned.  D3's pair and
// coordination-number pass and D4's three-body pass take the policy through
// their requests; D4's pair loop applies no distance cutoff at all.
constexpr double kCutoffAngstrom = 60.0;

struct Coordinates {
    std::vector<std::array<double, 3>> angstrom; ///< The canonical fixture, angstrom.
    excgrid::Geometry bohr;                      ///< The same lattice, Bohr.
};

Coordinates ArgonLattice(int nx, int ny, int nz, double spacingAngstrom) {
    Coordinates coordinates;
    const double centerX = 0.5 * spacingAngstrom * (nx - 1);
    const double centerY = 0.5 * spacingAngstrom * (ny - 1);
    const double centerZ = 0.5 * spacingAngstrom * (nz - 1);

    for (int i = 0; i < nx; ++i)
    {
        for (int j = 0; j < ny; ++j)
        {
            for (int k = 0; k < nz; ++k)
            {
                const std::array<double, 3> position = {
                    i * spacingAngstrom - centerX,
                    j * spacingAngstrom - centerY,
                    k * spacingAngstrom - centerZ,
                };
                coordinates.angstrom.push_back(position);
                coordinates.bohr.atoms.push_back(
                    {18, {position[0] * kAngstromToBohr, position[1] * kAngstromToBohr,
                          position[2] * kAngstromToBohr}});
            }
        }
    }

    return coordinates;
}

// ---- the canonical coordinate digest --------------------------------------

// SHA-256 of the canonical coordinate text: one line per atom in construction
// order, "<Z> <x> <y> <z>\n" with the angstrom coordinates printed at 17
// significant digits.  The fixture definitions are exact multiples of 1.5
// angstrom, so the text is identical on every platform and the digest names
// the fixture independently of the Bohr conversion.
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
            const std::uint32_t s1 = Rotate(w[i - 2], 17) ^ Rotate(w[i - 2], 19) ^ (w[i - 2] >> 10);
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
            const std::size_t take = (64 - fill < size) ? (64 - fill) : size;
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

std::string CoordinateDigest(const std::vector<std::array<double, 3>>& angstrom) {
    Sha256 hasher;
    char line[160];

    for (const std::array<double, 3>& position : angstrom)
    {
        const int text = std::snprintf(line, sizeof(line), "%d %.17g %.17g %.17g\n", 18,
                                       position[0], position[1], position[2]);
        hasher.Update(reinterpret_cast<const std::uint8_t*>(line),
                      static_cast<std::size_t>(text));
    }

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

// ---- the build's identity --------------------------------------------------

const char* Compiler() {
#if defined(_MSC_VER)
    return "MSVC " "19.51 (14.51.36231.0)";
#elif defined(__GNUC__)
    return "gcc " __VERSION__;
#else
    return "unknown";
#endif
}

const char* Flags() {
#if defined(_MSC_VER)
    return "Release /O2, /fp:precise (no contraction)";
#elif defined(__GNUC__)
    return "Release -O3, -ffp-contract=off";
#else
    return "unknown";
#endif
}

// ---- the model runs --------------------------------------------------------

struct RunRecord {
    std::string model;
    int derivativeOrder = 0;
    bool threeBody = false;
    excgrid::internal::DispersionOperationCounts counts;
    AllocationTotals allocations;
};

RunRecord RunD3(const excgrid::Geometry& geometry, const char* model, excgrid::D3Damping damping,
                int order) {
    const auto preset = excgrid::D3Preset("pbe", damping);

    if (!preset)
    {
        std::printf("d3 preset refused\n");
        std::exit(1);
    }

    excgrid::D3Request request;
    request.derivativeOrder = order;
    request.pairCutoffSquaredBohr = (kCutoffAngstrom * kAngstromToBohr)
                                    * (kCutoffAngstrom * kAngstromToBohr);

    RunRecord run;
    run.model = model;
    run.derivativeOrder = order;
    run.threeBody = false;
    gAllocations = AllocationTotals{};
    gAllocations.active = true;
    const auto result =
        excgrid::internal::D3EvaluateCounted(geometry, *preset, request, run.counts);
    gAllocations.active = false;
    run.allocations = gAllocations;

    if (!result)
    {
        std::printf("d3 evaluation refused\n");
        std::exit(1);
    }

    return run;
}

RunRecord RunD4(const excgrid::Geometry& geometry, const char* model, bool threeBody, int order) {
    const auto parameters = excgrid::D4Preset("pbe");

    if (!parameters)
    {
        std::printf("d4 preset refused\n");
        std::exit(1);
    }

    excgrid::D4Request request;
    request.derivativeOrder = order;
    request.threeBody = threeBody;
    request.totalCharge = 0.0;
    request.threeBodyCutoffBohr = kCutoffAngstrom * kAngstromToBohr;

    RunRecord run;
    run.model = model;
    run.derivativeOrder = order;
    run.threeBody = threeBody;
    gAllocations = AllocationTotals{};
    gAllocations.active = true;
    const auto result = excgrid::internal::D4EvaluateCounted(geometry, *parameters, request,
                                                             run.counts);
    gAllocations.active = false;
    run.allocations = gAllocations;

    if (!result)
    {
        std::printf("d4 evaluation refused\n");
        std::exit(1);
    }

    return run;
}

} // namespace

int main(int argc, char** argv) {
    std::string fixtureName = "argon_5x6x10_3A";
    std::string revision = "unknown";

    for (int i = 1; i < argc; ++i)
    {
        const std::string_view argument = argv[i];

        if (argument == "--fixture" && i + 1 < argc)
        {
            fixtureName = argv[++i];
        } else if (argument == "--revision" && i + 1 < argc)
        {
            revision = argv[++i];
        }
    }

    int nx = 5;
    int ny = 6;
    int nz = 10;
    int order = 2;

    if (fixtureName == "argon_10x10x10_3A")
    {
        nx = 10;
        ny = 10;
        nz = 10;
        order = 1;
    } else if (fixtureName != "argon_5x6x10_3A")
    {
        std::printf("unknown fixture %s\n", fixtureName.c_str());
        return 2;
    }

    const Coordinates coordinates = ArgonLattice(nx, ny, nz, 3.0);
    const std::string digest = CoordinateDigest(coordinates.angstrom);

    std::fprintf(stderr, "fixture %s: %zu atoms, %s\n", fixtureName.c_str(),
                 coordinates.bohr.atoms.size(), digest.c_str());

    std::vector<RunRecord> runs = {
        RunD3(coordinates.bohr, "d3_zero", excgrid::D3Damping::kZero, order),
        RunD3(coordinates.bohr, "d3_bj", excgrid::D3Damping::kBeckeJohnson, order),
        RunD4(coordinates.bohr, "d4_atm_on", true, order),
        RunD4(coordinates.bohr, "d4_atm_off", false, order),
    };

    std::printf("{\"schema\":1,\"harness\":\"excgrid_dispersion_counts_v1\",");
    std::printf("\"excgrid_revision\":\"%s\",", revision.c_str());
    std::printf("\"compiler\":\"%s\",\"flags\":\"%s\",", Compiler(), Flags());
    std::printf("\"geometry\":{\"name\":\"%s\",\"atom_count\":%zu,",
                fixtureName.c_str(), coordinates.bohr.atoms.size());
    std::printf("\"coordinate_unit\":\"angstrom\",\"spacing\":3.0,");
    std::printf("\"cutoff_policy_angstrom\":%.1f,\"three_body_cutoff_bohr\":%.17g,",
                kCutoffAngstrom, kCutoffAngstrom * kAngstromToBohr);
    std::printf("\"sha256\":\"%s\"},", digest.c_str());
    std::printf("\"runs\":[");

    bool first = true;

    for (const RunRecord& run : runs)
    {
        std::printf(first ? "\n" : ",\n");
        first = false;
        std::printf("{\"model\":\"%s\",\"derivative_order\":%d,\"three_body\":%s,",
                    run.model.c_str(), run.derivativeOrder, run.threeBody ? "true" : "false");
        std::printf("\"total_charge\":0,\"counts\":{");
        std::printf("\"pair_candidates\":%llu,\"pair_cutoff_rejects\":%llu,",
                    static_cast<unsigned long long>(run.counts.pairCandidates),
                    static_cast<unsigned long long>(run.counts.pairCutoffRejects));
        std::printf("\"pair_terms_accumulated\":%llu,",
                    static_cast<unsigned long long>(run.counts.pairTermsAccumulated));
        std::printf("\"triple_candidates\":%llu,\"triple_cutoff_rejects\":%llu,",
                    static_cast<unsigned long long>(run.counts.tripleCandidates),
                    static_cast<unsigned long long>(run.counts.tripleCutoffRejects));
        std::printf("\"triple_terms_accumulated\":%llu,",
                    static_cast<unsigned long long>(run.counts.tripleTermsAccumulated));
        std::printf("\"cholesky_orders\":[");

        for (std::size_t i = 0; i < run.counts.choleskyOrders.size(); ++i)
        {
            std::printf(i == 0 ? "%llu" : ",%llu",
                        static_cast<unsigned long long>(run.counts.choleskyOrders[i]));
        }

        std::printf("],\"triangular_solve_calls\":%llu,\"solve_orders\":[",
                    static_cast<unsigned long long>(run.counts.triangularSolveCalls));

        for (std::size_t i = 0; i < run.counts.solveOrders.size(); ++i)
        {
            std::printf(i == 0 ? "%llu" : ",%llu",
                        static_cast<unsigned long long>(run.counts.solveOrders[i]));
        }

        std::printf("],");
        std::printf("\"d3_c6_pair_accumulations\":%llu,\"d3_c8_pair_accumulations\":%llu,",
                    static_cast<unsigned long long>(run.counts.d3C6PairAccumulations),
                    static_cast<unsigned long long>(run.counts.d3C8PairAccumulations));
        std::printf("\"d3_atm_triplet_accumulations\":%llu,",
                    static_cast<unsigned long long>(run.counts.d3AtmTripletAccumulations));
        std::printf("\"d4_two_body_pair_accumulations\":%llu,",
                    static_cast<unsigned long long>(run.counts.d4TwoBodyPairAccumulations));
        std::printf("\"d4_atm_triplet_accumulations\":%llu,",
                    static_cast<unsigned long long>(run.counts.d4AtmTripletAccumulations));
        std::printf("\"allocation_count\":%llu,\"total_allocated_bytes\":%llu,",
                    static_cast<unsigned long long>(run.allocations.count),
                    static_cast<unsigned long long>(run.allocations.total));
        std::printf("\"peak_live_bytes\":%llu,\"largest_single_allocation_bytes\":%llu}}",
                    static_cast<unsigned long long>(run.allocations.peak),
                    static_cast<unsigned long long>(run.allocations.largest));
    }

    std::printf("\n]}\n");
    return 0;
}
