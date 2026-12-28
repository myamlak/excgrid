// The D4 dispersion parameter surface: Caldeweyher et al., J. Chem. Phys. 150
// (2019) 154122, and its Supplementary Material.

#include "excgrid/d4.hpp"

#include "d3_tables.inc"
#include "d4_cn_tables.inc"
#include "d4_conventions.hpp"
#include "d4_eeq_tables.inc"
#include "d4_hardness_tables.inc"
#include "d4_reference.inc"
#include "d4_reference_counts.inc"
#include "d4_reference_variants.inc"
#include "d4_tables.inc"
#include "excgrid/internal/d4_hessian_terms.hpp"
#include "excgrid/internal/d4_scale.hpp"
#include "excgrid/internal/dispersion_counts.hpp"
#include "geometry_validation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <span>
#include <string_view>
#include <utility>
#include <vector>

namespace excgrid {

namespace {

/// One method family's published D4 parameter set.
struct Preset {
    std::string_view name; ///< The method key, as the method is named in the literature.
    D4Parameters parameters; ///< Its published D4 parameters.
};

// The default model is "bj-eeq-atm": s6, s9 and alp are its defaults; s8, a1 and
// a2 are the fitted per-functional parameters.
constexpr Preset kPresets[] = {
    // name                 s6          s8          a1          a2     s9    alp
    {"am05", {1.00000000, 1.71885838, 0.47901431, 5.96771581, 1.0, 16.0}},
    {"b1b95", {1.00000000, 1.27701162, 0.40554715, 4.63323074, 1.0, 16.0}},
    {"b1lyp", {1.00000000, 1.98553711, 0.39309040, 4.55465145, 1.0, 16.0}},
    {"b1p", {1.00000000, 3.36115015, 0.48665293, 5.05219572, 1.0, 16.0}},
    {"b1pw", {1.00000000, 3.02227550, 0.47396846, 4.49845309, 1.0, 16.0}},
    {"b2gpplyp", {0.56000000, 0.94633372, 0.42907301, 5.18802602, 1.0, 16.0}},
    {"b2plyp", {0.64000000, 1.16888646, 0.44154604, 4.73114642, 1.0, 16.0}},
    {"b3lyp", {1.00000000, 2.02929367, 0.40868035, 4.53807137, 1.0, 16.0}},
    {"b3p", {1.00000000, 3.08822155, 0.47324238, 4.98682134, 1.0, 16.0}},
    {"b3pw", {1.00000000, 2.88364295, 0.46990860, 4.51641422, 1.0, 16.0}},
    {"b97", {1.00000000, 0.87854260, 0.29319126, 4.51647719, 1.0, 16.0}},
    {"b97d", {1.00000000, 1.69460052, 0.28904684, 4.13407323, 1.0, 16.0}},
    {"b97m", {1.00000000, 0.66330000, 0.42880000, 3.99350000, 1.0, 16.0}},
    {"bhlyp", {1.00000000, 1.65281646, 0.27263660, 5.48634586, 1.0, 16.0}},
    {"blyp", {1.00000000, 2.34076671, 0.44488865, 4.09330090, 1.0, 16.0}},
    {"bp", {1.00000000, 3.35497927, 0.43645861, 4.92406854, 1.0, 16.0}},
    {"bpbe", {1.00000000, 3.64405246, 0.52905620, 4.11311891, 1.0, 16.0}},
    {"bpw", {1.00000000, 3.24571506, 0.50050454, 4.12346483, 1.0, 16.0}},
    {"camb3lyp", {1.00000000, 1.66041301, 0.40267156, 5.17432195, 1.0, 16.0}},
    {"camqtp01", {1.00000000, 1.15600000, 0.46100000, 6.37500000, 1.0, 16.0}},
    {"dodblyp", {0.47000000, 1.31146043, 0.43407294, 4.27914360, 1.0, 16.0}},
    {"dodpbe", {0.48000000, 0.92051454, 0.43037052, 4.38067238, 1.0, 16.0}},
    {"dodpbeb95", {0.56000000, 0.01574635, 0.43745720, 3.69180763, 1.0, 16.0}},
    {"dodpbep86", {0.46000000, 0.71405681, 0.42408665, 4.52884439, 1.0, 16.0}},
    {"dodsvwn", {0.42000000, 0.94500207, 0.47449026, 5.05316093, 1.0, 16.0}},
    {"dsdblyp", {0.54000000, 0.63018237, 0.47591835, 4.73713781, 1.0, 16.0}},
    {"dsdpbe", {0.45000000, 0.70584116, 0.45787085, 4.44566742, 1.0, 16.0}},
    {"dsdpbep86", {0.47000000, 0.37586675, 0.53698768, 5.13022435, 1.0, 16.0}},
    {"dsdsvwn", {0.41000000, 0.72914436, 0.51347412, 5.11858541, 1.0, 16.0}},
    {"glyp", {1.00000000, 4.23798924, 0.38426465, 4.38412863, 1.0, 16.0}},
    {"hf", {1.00000000, 1.61679827, 0.44959224, 3.35743605, 1.0, 16.0}},
    {"hse03", {1.00000000, 1.19812280, 0.38662939, 5.22925796, 1.0, 16.0}},
    {"hse06", {1.00000000, 1.19528249, 0.38663183, 5.19133469, 1.0, 16.0}},
    {"hse12", {1.00000000, 1.23500792, 0.39226921, 5.22036266, 1.0, 16.0}},
    {"hse12s", {1.00000000, 1.23767762, 0.39989137, 5.34809245, 1.0, 16.0}},
    {"hsesol", {1.00000000, 1.82207807, 0.45646268, 5.59662251, 1.0, 16.0}},
    {"kpr2scan50", {0.84020000, 0.12120000, 0.43820000, 5.82320000, 1.0, 16.0}},
    {"lb94", {1.00000000, 2.59538499, 0.42088944, 3.28193223, 1.0, 16.0}},
    {"lcblyp", {1.00000000, 1.60344180, 0.45769839, 7.86924893, 1.0, 16.0}},
    {"lcwpbe", {1.00000000, 1.17000000, 0.37800000, 4.81600000, 1.0, 16.0}},
    {"lcwpbeh", {1.00000000, 1.31800000, 0.38600000, 5.01000000, 1.0, 16.0}},
    {"lh07ssvwn", {1.00000000, 3.16675531, 0.35965552, 4.31947614, 1.0, 16.0}},
    {"lh07tsvwn", {1.00000000, 2.09333001, 0.35025189, 4.34166515, 1.0, 16.0}},
    {"lh12ctssifpw92", {1.00000000, 2.68467610, 0.34190416, 3.91039666, 1.0, 16.0}},
    {"lh12ctssirpw92", {1.00000000, 2.48973402, 0.34026075, 3.96948081, 1.0, 16.0}},
    {"lh14tcalpbe", {1.00000000, 1.28130770, 0.38822021, 4.92501211, 1.0, 16.0}},
    {"lh20t", {1.00000000, 0.11300000, 0.47900000, 4.63500000, 1.0, 16.0}},
    {"m06", {1.00000000, 0.16366729, 0.53456413, 6.06192174, 1.0, 16.0}},
    {"m06l", {1.00000000, 0.59493760, 0.71422359, 6.35314182, 1.0, 16.0}},
    {"mn12sx", {1.00000000, 0.85964873, 0.62662681, 5.62088906, 1.0, 16.0}},
    {"mpw1b95", {1.00000000, 0.50093024, 0.41585097, 4.99154869, 1.0, 16.0}},
    {"mpw1lyp", {1.00000000, 1.15591153, 0.25603493, 5.32083895, 1.0, 16.0}},
    {"mpw1pw", {1.00000000, 1.80841716, 0.42961819, 4.68892341, 1.0, 16.0}},
    {"mpw2plyp", {0.75000000, 0.45788846, 0.42997704, 5.07650682, 1.0, 16.0}},
    {"mpwb1k", {1.00000000, 0.57338313, 0.44687975, 5.21266777, 1.0, 16.0}},
    {"mpwlyp", {1.00000000, 1.25842942, 0.25773894, 5.02319542, 1.0, 16.0}},
    {"mpwpw", {1.00000000, 1.82596836, 0.34526745, 4.84620734, 1.0, 16.0}},
    {"o3lyp", {1.00000000, 1.75762508, 0.10348980, 6.16233282, 1.0, 16.0}},
    {"olyp", {1.00000000, 2.74836820, 0.60184498, 2.53292167, 1.0, 16.0}},
    {"opbe", {1.00000000, 3.06917417, 0.68267534, 2.22849018, 1.0, 16.0}},
    {"pbe", {1.00000000, 0.95948085, 0.38574991, 4.80688534, 1.0, 16.0}},
    {"pbe0", {1.00000000, 1.20065498, 0.40085597, 5.02928789, 1.0, 16.0}},
    {"pbesol", {1.00000000, 1.71885698, 0.47901421, 5.96771589, 1.0, 16.0}},
    {"pr2scan50", {0.79640000, 0.34210000, 0.46630000, 5.79160000, 1.0, 16.0}},
    {"pr2scan69", {0.71670000, 0.00000000, 0.46440000, 5.25630000, 1.0, 16.0}},
    {"pw1pw", {1.00000000, 0.96850170, 0.42427511, 5.02060636, 1.0, 16.0}},
    {"pw86pbe", {1.00000000, 1.21362856, 0.40510366, 4.66737724, 1.0, 16.0}},
    {"pw91", {1.00000000, 0.77283111, 0.39581542, 4.93405761, 1.0, 16.0}},
    {"pwp", {1.00000000, 0.32801227, 0.35874687, 6.05861168, 1.0, 16.0}},
    {"pwp1", {1.00000000, 0.60492565, 0.46855837, 5.76921413, 1.0, 16.0}},
    {"r2scan", {1.00000000, 0.60187490, 0.51559235, 5.77342911, 1.0, 16.0}},
    {"r2scan-0-2", {0.73860000, 0.00000000, 0.40300000, 5.51420000, 1.0, 16.0}},
    {"r2scan-3c", {1.00000000, 0.00000000, 0.42000000, 5.65000000, 2.0, 16.0}},
    {"r2scan-cidh", {0.86660000, 0.53360000, 0.41710000, 5.85650000, 1.0, 16.0}},
    {"r2scan-qidh", {0.78670000, 0.29550000, 0.40010000, 5.83000000, 1.0, 16.0}},
    {"r2scan0", {1.00000000, 0.89920000, 0.47780000, 5.87790000, 1.0, 16.0}},
    {"r2scan0-dh", {0.94240000, 0.38560000, 0.42710000, 5.85650000, 1.0, 16.0}},
    {"r2scan50", {1.00000000, 1.04710000, 0.45740000, 5.89690000, 1.0, 16.0}},
    {"r2scanh", {1.00000000, 0.83240000, 0.49440000, 5.90190000, 1.0, 16.0}},
    {"revdodpbep86", {0.55520000, 0.00000000, 0.44000000, 3.60000000, 1.0, 16.0}},
    {"revdsdblyp", {0.61410000, 0.00000000, 0.38000000, 3.52000000, 1.0, 16.0}},
    {"revdsdpbe", {0.67060000, 0.00000000, 0.40000000, 3.60000000, 1.0, 16.0}},
    {"revdsdpbep86", {0.51320000, 0.00000000, 0.44000000, 3.60000000, 1.0, 16.0}},
    {"revpbe", {1.00000000, 1.74676530, 0.53634900, 3.07261485, 1.0, 16.0}},
    {"revpbe0", {1.00000000, 1.57185414, 0.38705966, 4.11028876, 1.0, 16.0}},
    {"revpbe0dh", {0.87500000, 1.24456037, 0.36730560, 4.71126482, 1.0, 16.0}},
    {"revpbe38", {1.00000000, 1.66597472, 0.39476833, 4.39026628, 1.0, 16.0}},
    {"revtpss", {1.00000000, 1.53089454, 0.44880597, 4.64042317, 1.0, 16.0}},
    {"revtpss0", {1.00000000, 1.54664499, 0.45890964, 4.78426405, 1.0, 16.0}},
    {"revtpssh", {1.00000000, 1.52740307, 0.45161957, 4.70779483, 1.0, 16.0}},
    {"rpbe", {1.00000000, 1.31183787, 0.46169493, 3.15711757, 1.0, 16.0}},
    {"rpw86pbe", {1.00000000, 1.12624034, 0.38151218, 4.75480472, 1.0, 16.0}},
    {"rscan", {1.00000000, 0.87728975, 0.49116966, 5.75859346, 1.0, 16.0}},
    {"scan", {1.00000000, 1.46126056, 0.62930855, 6.31284039, 1.0, 16.0}},
    {"tpss", {1.00000000, 1.76596355, 0.42822303, 4.54257102, 1.0, 16.0}},
    {"tpss0", {1.00000000, 1.62438102, 0.40329022, 4.80537871, 1.0, 16.0}},
    {"tpssh", {1.00000000, 1.85897750, 0.44286966, 4.60230534, 1.0, 16.0}},
    {"wb97", {1.00000000, 6.55792598, 0.76666802, 8.36027334, 1.0, 16.0}},
    {"wb97m", {1.00000000, 0.77610000, 0.75140000, 2.70990000, 1.0, 16.0}},
    {"wb97m-rev", {1.00000000, 0.84200000, 0.35900000, 4.66800000, 1.0, 16.0}},
    {"wb97x", {1.00000000, 0.50930000, 0.06620000, 5.44870000, 1.0, 16.0}},
    {"wb97x-3c", {1.00000000, 0.00000000, 0.24640000, 4.73700000, 1.0, 16.0}},
    {"wb97x-rev", {1.00000000, 0.44850000, 0.33060000, 4.27900000, 1.0, 16.0}},
    {"wpr2scan50", {0.81430000, 0.38420000, 0.41350000, 5.87730000, 1.0, 16.0}},
    {"wr2scan", {1.00000000, 1.00000000, 0.38340000, 5.78890000, 1.0, 16.0}},
    {"x3lyp", {1.00000000, 1.54701429, 0.20318443, 5.61852648, 1.0, 16.0}},
    {"xlyp", {1.00000000, 1.62972054, 0.11268673, 5.40786417, 1.0, 16.0}},
};

// The counting function's published constants: steepness, and the
// electronegativity factor's scale, offset and width (the paper's k0, k1, k2
// and k3 = 2 * 11.28174^2).
constexpr double kCnSteepness = 7.5;
constexpr double kCnEnScale = 4.10451;
constexpr double kCnEnOffset = 19.08857;
constexpr double kCnEnExponent = 2.0 * 11.28174 * 11.28174;

// Charge scaling, equation 2: exp[beta (1 - exp(k * h * (1 - z_ref/z)))], with
// k = kChargeScalingSteepness and h the element hardness - the product, not h alone.
constexpr double kChargeScalingBeta = 3.0;
constexpr double kChargeScalingSteepness = 2.0;

// The global parameter of the reference weighting function.
constexpr double kReferenceWeightingBeta = 6.0;

// The counting function's electronegativity-difference factor on the Pauling scale.
double ElectronegativityFactor(double electronegativityA, double electronegativityB) {
    const double difference = std::abs(electronegativityA - electronegativityB) + kCnEnOffset;
    return kCnEnScale * std::exp(-(difference * difference) / kCnEnExponent);
}

const d4tables::CnElement& ElementOf(const Geometry& geometry, std::size_t index) {
    return d4tables::kCnElementTable[geometry.atoms[index].atomicNumber - 1];
}

// The elements whose reference data is ECP-based, with the core electrons the
// potential absorbs; every element outside these ranges is all-electron.
struct CoreRange {
    int first;
    int last;
    int coreElectrons;
};

constexpr CoreRange kCoreRanges[] = {
    {37, 54, 28}, // Rb-Xe
    {55, 57, 46}, // Cs-La
    {58, 71, 28}, // Ce-Lu
    {72, 86, 60}, // Hf-Rn
};

int CoreElectronsOf(int atomicNumber) {
    for (const CoreRange& range : kCoreRanges)
    {
        if (atomicNumber >= range.first && atomicNumber <= range.last)
        {
            return range.coreElectrons;
        }
    }

    return 0;
}

// Dense row-major n x n Gaussian elimination with partial pivoting; a is consumed,
// the solution is left in b.
bool SolveInPlace(std::vector<double>& a, std::vector<double>& b, std::size_t n) {
    for (std::size_t col = 0; col < n; ++col)
    {
        std::size_t pivot = col;

        for (std::size_t row = col + 1; row < n; ++row)
        {
            if (std::abs(a[row * n + col]) > std::abs(a[pivot * n + col]))
            {
                pivot = row;
            }
        }

        if (a[pivot * n + col] == 0.0)
        {
            return false;
        }

        if (pivot != col)
        {
            for (std::size_t k = 0; k < n; ++k)
            {
                std::swap(a[col * n + k], a[pivot * n + k]);
            }

            std::swap(b[col], b[pivot]);
        }

        const double diagonal = a[col * n + col];

        for (std::size_t row = col + 1; row < n; ++row)
        {
            const double factor = a[row * n + col] / diagonal;

            if (factor == 0.0)
            {
                continue;
            }

            for (std::size_t k = col; k < n; ++k)
            {
                a[row * n + k] -= factor * a[col * n + k];
            }

            b[row] -= factor * b[col];
        }
    }

    for (std::size_t i = n; i-- > 0;)
    {
        double sum = b[i];

        for (std::size_t k = i + 1; k < n; ++k)
        {
            sum -= a[i * n + k] * b[k];
        }

        b[i] = sum / a[i * n + i];
    }

    return true;
}

// The charge model's kernel width: (a_i^2 + a_j^2)^(-1/2).
double ChargeWidth(double radiusA, double radiusB) {
    return 1.0 / std::sqrt(radiusA * radiusA + radiusB * radiusB);
}

// The charge model's coordination number: equation 6 without the
// electronegativity-difference factor.
double ChargeCoordinationNumber(const Geometry& geometry, std::size_t a) {
    const double radiusA =
        d4tables::kCnElementTable[geometry.atoms[a].atomicNumber - 1].covalentRadiusD3;
    double total = 0.0;

    for (std::size_t b = 0; b < geometry.atoms.size(); ++b)
    {
        if (b == a)
        {
            continue;
        }

        const double radiusB =
            d4tables::kCnElementTable[geometry.atoms[b].atomicNumber - 1].covalentRadiusD3;
        const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
        const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
        const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);

        if (r <= 0.0)
        {
            continue;
        }

        total += 0.5 * (1.0 + std::erf(-kCnSteepness * (r / (radiusA + radiusB) - 1.0)));
    }

    return total;
}

// The charge model's soft coordination-number cap, as the reference program
// applies it: cn' = log(1 + exp(8)) - log(1 + exp(8 - cn)).  It leaves an
// ordinary CN almost unchanged (CN 2 maps to 1.988041) while bounding large
// ones; the uncapped value misses the reference charges by about 2e-4 on
// water.  The cap's slope is the logistic 1 / (1 + exp(cn - 8)) and its
// curvature -slope (1 - slope); the derivative chains below carry both.
constexpr double kChargeCnMax = 8.0;

double ChargeCoordinationCut(double coordination) {
    return d4internal::kLegacyCap ? coordination
                                  : std::log1p(std::exp(kChargeCnMax)) -
                                        std::log1p(std::exp(kChargeCnMax - coordination));
}

double ChargeCoordinationCutSlope(double coordination) {
    return d4internal::kLegacyCap ? 1.0 : 1.0 / (1.0 + std::exp(coordination - kChargeCnMax));
}

double ChargeCoordinationCutCurvature(double coordination) {
    const double slope = ChargeCoordinationCutSlope(coordination);
    return -slope * (1.0 - slope);
}

// The kept state of the charge model: the factorisation, the constraint
// vector and the intermediates the derivative chain reuses.
struct EeqState {
    std::size_t size = 0;
    bool cholesky = true; ///< False when the factorisation fell back to elimination.
    std::vector<double> factor; ///< The Cholesky factor (row-major lower), size * size.
    std::vector<double> kernel; ///< The kernel A, size * size.
    std::vector<double> rhs; ///< The right-hand side b.
    std::vector<double> ones; ///< y = A^-1 1.
    double onesNorm = 0.0; ///< 1^T y.
    std::vector<double> charges; ///< q.
    std::vector<double> coordination; ///< The EEQ coordination numbers, n_a.
};

// The Cholesky factor of a symmetric matrix (row-major, the lower triangle is
// read); false when a pivot is not positive, which is the fallback trigger.
bool CholeskyFactor(const std::vector<double>& matrix,
                    std::vector<double>& lower,
                    std::size_t n,
                    internal::DispersionOperationCounts* operations = nullptr) {
    if (operations != nullptr)
    {
        operations->choleskyOrders.push_back(n);
    }

    lower.assign(n * n, 0.0);

    for (std::size_t i = 0; i < n; ++i)
    {
        for (std::size_t j = 0; j <= i; ++j)
        {
            double sum = matrix[i * n + j];

            for (std::size_t k = 0; k < j; ++k)
            {
                sum -= lower[i * n + k] * lower[j * n + k];
            }

            if (i == j)
            {
                if (!(sum > 0.0))
                {
                    return false;
                }

                lower[i * n + i] = std::sqrt(sum);
            } else
            {
                lower[i * n + j] = sum / lower[j * n + j];
            }
        }
    }

    return true;
}

// Solves L L^T x = b in place.
void CholeskySolve(const std::vector<double>& lower,
                   std::vector<double>& b,
                   std::size_t n,
                   internal::DispersionOperationCounts* operations = nullptr) {
    if (operations != nullptr)
    {
        operations->triangularSolveCalls += 1;
        operations->solveOrders.push_back(n);
    }

    for (std::size_t i = 0; i < n; ++i)
    {
        double sum = b[i];

        for (std::size_t k = 0; k < i; ++k)
        {
            sum -= lower[i * n + k] * b[k];
        }

        b[i] = sum / lower[i * n + i];
    }

    for (std::size_t i = n; i-- > 0;)
    {
        double sum = b[i];

        for (std::size_t k = i + 1; k < n; ++k)
        {
            sum -= lower[k * n + i] * b[k];
        }

        b[i] = sum / lower[i * n + i];
    }
}

// The EEQ system of equation 5: one factorisation of the symmetric positive
// definite kernel, the constraint block eliminated against two solves.  The
// factor and y are kept for the derivative chain.
Result<EeqState> SolveEeq(const Geometry& geometry,
                          double totalCharge,
                          internal::DispersionOperationCounts* operations = nullptr) {
    const std::size_t n = geometry.atoms.size();
    EeqState state;
    state.size = n;

    if (n == 0)
    {
        return state;
    }

    state.kernel.assign(n * n, 0.0);
    state.rhs.assign(n, 0.0);
    state.coordination.assign(n, 0.0);

    for (std::size_t a = 0; a < n; ++a)
    {
        const d4tables::EeqElement& elementA =
            d4tables::kEeqElementTable[geometry.atoms[a].atomicNumber - 1];

        for (std::size_t b = 0; b < n; ++b)
        {
            const d4tables::EeqElement& elementB =
                d4tables::kEeqElementTable[geometry.atoms[b].atomicNumber - 1];

            if (a == b)
            {
                // The zero-separation limit: erf(gamma r)/r -> 2 gamma / sqrt(pi).
                const double width = ChargeWidth(elementA.radius, elementA.radius);
                state.kernel[a * n + a] =
                    elementA.hardness + 2.0 * width / std::sqrt(std::numbers::pi);
                continue;
            }

            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);

            state.kernel[a * n + b] =
                r > 0.0 ? std::erf(ChargeWidth(elementA.radius, elementB.radius) * r) / r : 0.0;
        }

        state.coordination[a] = ChargeCoordinationNumber(geometry, a);
        state.rhs[a] =
            -(elementA.electronegativity -
              elementA.coordinationScale * std::sqrt(ChargeCoordinationCut(state.coordination[a])));
    }

    state.ones.assign(n, 1.0);

    if (CholeskyFactor(state.kernel, state.factor, n, operations))
    {
        std::vector<double> solution = state.rhs;
        std::vector<double> constraint = state.ones;
        CholeskySolve(state.factor, solution, n, operations);
        CholeskySolve(state.factor, constraint, n, operations);

        double norm = 0.0;
        double shift = 0.0;

        for (std::size_t a = 0; a < n; ++a)
        {
            norm += constraint[a];
            shift += solution[a];
        }

        if (norm == 0.0)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        const double multiplier = (shift - totalCharge) / norm;
        state.ones = constraint;
        state.onesNorm = norm;
        state.charges.resize(n);

        for (std::size_t a = 0; a < n; ++a)
        {
            state.charges[a] = solution[a] - multiplier * constraint[a];
        }

        return state;
    }

    // The kernel was not positive definite (a hardness entry negative enough
    // to break definiteness).  The energy path still solves by elimination;
    // the derivative chain refuses rather than inventing a factor.
    state.cholesky = false;
    state.factor.clear();

    std::vector<double> solution = state.rhs;
    std::vector<double> constraint = state.ones;
    std::vector<double> conserved = state.kernel;

    if (!SolveInPlace(conserved, solution, n))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    conserved = state.kernel;

    if (!SolveInPlace(conserved, constraint, n))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    double norm = 0.0;
    double shift = 0.0;

    for (std::size_t a = 0; a < n; ++a)
    {
        norm += constraint[a];
        shift += solution[a];
    }

    if (norm == 0.0)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    const double multiplier = (shift - totalCharge) / norm;
    state.ones = constraint;
    state.onesNorm = norm;
    state.charges.resize(n);

    for (std::size_t a = 0; a < n; ++a)
    {
        state.charges[a] = solution[a] - multiplier * constraint[a];
    }

    return state;
}

// The partial charges alone; the empty vector is the failure signal the older
// entry points use.
std::vector<double> EeqCharges(const Geometry& geometry, double totalCharge) {
    const Result<EeqState> state = SolveEeq(geometry, totalCharge, nullptr);

    if (!state.has_value())
    {
        return {};
    }

    return state->charges;
}

// One element's reference states, in the table's own order.
std::span<const d4tables::ElementReference> ElementReferences(int atomicNumber) {
    const std::size_t index = static_cast<std::size_t>(atomicNumber - 1);

    return {d4tables::kElementReference + d4tables::kReferenceOffset[index],
            static_cast<std::size_t>(d4tables::kReferenceCount[index])};
}

// The Gaussian counts of every reference state: the release rule, or the
// pre-0.26.0 binning a measurement build selects.
constexpr const std::array<int, 261>& GaussianCounts() {
    return d4internal::kLegacyCounts ? d4tables::kLegacyReferenceGaussianCount
                                     : d4tables::kReferenceGaussianCount;
}

// The reference weighting of equation 8 with its coordinate-direction
// derivative.  The exponents are shifted by their minimum over every term
// before the exponential, so the sum cannot underflow; the shift cancels in
// the normalisation and leaves the weights and their derivatives unchanged.
struct ReferenceWeighting {
    std::vector<double> weights; ///< W_k, summing to one.
    std::vector<double> derivatives; ///< dW_k/dCN.
    std::vector<double> secondDerivatives; ///< d^2W_k/dCN^2.
};

Result<ReferenceWeighting> ReferenceWeightsWithDerivatives(
    double coordinationNumber,
    std::span<const double> referenceCoordinationNumbers,
    std::span<const int> gaussianCounts) {
    const std::size_t count = referenceCoordinationNumbers.size();

    if (count == 0 || gaussianCounts.size() != count)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    double minimum = std::numeric_limits<double>::infinity();

    for (std::size_t k = 0; k < count; ++k)
    {
        const int gaussians = gaussianCounts[k];

        if (gaussians < 1)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        const double difference = coordinationNumber - referenceCoordinationNumbers[k];
        const double base = kReferenceWeightingBeta * difference * difference;

        for (int j = 1; j <= gaussians; ++j)
        {
            minimum = std::min(minimum, static_cast<double>(j) * base);
        }
    }

    ReferenceWeighting result;
    result.weights.assign(count, 0.0);
    result.derivatives.assign(count, 0.0);
    result.secondDerivatives.assign(count, 0.0);
    double total = 0.0;
    double totalDerivative = 0.0;
    double totalSecondDerivative = 0.0;

    for (std::size_t k = 0; k < count; ++k)
    {
        const double difference = coordinationNumber - referenceCoordinationNumbers[k];
        const double base = kReferenceWeightingBeta * difference * difference;

        for (int j = 1; j <= gaussianCounts[k]; ++j)
        {
            const double order = static_cast<double>(j);
            const double exponent = order * base;
            const double shifted = std::exp(-(exponent - minimum));
            result.weights[k] += shifted;
            // d/dCN exp(-beta j (CN - CN_k)^2) = -2 beta j (CN - CN_k) exp(...).
            result.derivatives[k] += -2.0 * kReferenceWeightingBeta * order * difference * shifted;
            // d^2/dCN^2 = (4 beta^2 j^2 (CN - CN_k)^2 - 2 beta j) exp(...).
            result.secondDerivatives[k] +=
                (4.0 * kReferenceWeightingBeta * kReferenceWeightingBeta * order * order *
                     difference * difference -
                 2.0 * kReferenceWeightingBeta * order) *
                shifted;
        }

        total += result.weights[k];
        totalDerivative += result.derivatives[k];
        totalSecondDerivative += result.secondDerivatives[k];
    }

    if (!(total > 0.0))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    for (std::size_t k = 0; k < count; ++k)
    {
        // W_k = w_k / S, so dW_k = (w'_k - W_k S') / S, and
        // d^2W_k = (w''_k - 2 W'_k S' - W_k S'') / S.
        const double normalized = result.weights[k] / total;
        const double derivative = (result.derivatives[k] - normalized * totalDerivative) / total;
        result.secondDerivatives[k] =
            (result.secondDerivatives[k] - 2.0 * derivative * totalDerivative -
             normalized * totalSecondDerivative) /
            total;
        result.derivatives[k] = derivative;
        result.weights[k] = normalized;
    }

    return result;
}

// The charge-scaling derivative with respect to the atomic charge at fixed
// reference charge: zeta'(q) = zeta * (-beta exp(u)) * steepness * z_ref / z^2.
Result<double> ChargeScalingDerivative(int atomicNumber,
                                       double effectiveCharge,
                                       double referenceEffectiveCharge) {
    if (atomicNumber < 1 || atomicNumber > kD4MaxParameterAtomicNumber)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    if (!(effectiveCharge > 0.0) || !(referenceEffectiveCharge > 0.0))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    const double hardness = d4tables::kHardnessTable[atomicNumber - 1];
    const double steepness = kChargeScalingSteepness * hardness;
    const double ratio = referenceEffectiveCharge / effectiveCharge;
    const double u = steepness * (1.0 - ratio);
    const double scaling = std::exp(kChargeScalingBeta * (1.0 - std::exp(u)));

    return scaling * (-kChargeScalingBeta * std::exp(u)) * steepness * referenceEffectiveCharge /
           (effectiveCharge * effectiveCharge);
}

// The charge-scaling second derivative with respect to the atomic charge:
// zeta'' = zeta (g^2 + g'), with g = zeta'/zeta and
// g' = -beta steepness z_ref exp(u) [steepness z_ref / z^4 - 2 / z^3].
Result<double> ChargeScalingSecondDerivative(int atomicNumber,
                                             double effectiveCharge,
                                             double referenceEffectiveCharge) {
    if (atomicNumber < 1 || atomicNumber > kD4MaxParameterAtomicNumber)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    if (!(effectiveCharge > 0.0) || !(referenceEffectiveCharge > 0.0))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    const double hardness = d4tables::kHardnessTable[atomicNumber - 1];
    const double steepness = kChargeScalingSteepness * hardness;
    const double ratio = referenceEffectiveCharge / effectiveCharge;
    const double u = steepness * (1.0 - ratio);
    const double exponential = std::exp(u);
    const double scaling = std::exp(kChargeScalingBeta * (1.0 - exponential));
    const double square = effectiveCharge * effectiveCharge;
    const double g =
        -kChargeScalingBeta * exponential * steepness * referenceEffectiveCharge / square;
    const double gDerivative = -kChargeScalingBeta * steepness * referenceEffectiveCharge *
                               exponential *
                               (steepness * referenceEffectiveCharge / (square * square) -
                                2.0 / (square * effectiveCharge));

    return scaling * (g * g + gDerivative);
}

// One atom's dynamic polarizabilities and, when a derivative request asks for
// them, their CN and charge derivatives: its element's reference states,
// charge-scaled and weighted by the coordination-number difference of
// equation 8.  A second-derivative request adds the second derivatives the
// coordinate Hessian's coefficient chain consumes.
struct AtomPolarizabilityState {
    std::vector<double> alpha; ///< One value per frequency.
    std::vector<double> dAlphaDcn; ///< d alpha / d CN, one per frequency.
    std::vector<double> dAlphaDq; ///< d alpha / d q, one per frequency.
    std::vector<double> d2AlphaDcn2; ///< d^2 alpha / d CN^2, one per frequency.
    std::vector<double> d2AlphaDcnDq; ///< d^2 alpha / d CN d q, one per frequency.
    std::vector<double> d2AlphaDq2; ///< d^2 alpha / d q^2, one per frequency.
};

Result<AtomPolarizabilityState> AtomPolarizabilities(const Geometry& geometry,
                                                     std::size_t a,
                                                     double coordinationNumber,
                                                     double partialCharge,
                                                     std::span<const int> counts,
                                                     bool withDerivatives,
                                                     bool withSecondDerivatives) {
    const int atomicNumber = geometry.atoms[a].atomicNumber;
    const std::size_t index = static_cast<std::size_t>(atomicNumber - 1);
    const std::size_t base = static_cast<std::size_t>(d4tables::kReferenceOffset[index]);
    const std::span<const d4tables::ElementReference> references = ElementReferences(atomicNumber);

    std::vector<double> referenceCn(references.size(), 0.0);
    std::vector<int> referenceCounts(references.size(), 0);

    for (std::size_t k = 0; k < references.size(); ++k)
    {
        referenceCn[k] = d4internal::kLegacyPrecision
                             ? d4tables::kLegacyCoordinationNumber[base + k]
                             : references[k].coordinationNumber;
        referenceCounts[k] = counts[base + k];
    }

    auto weighting =
        ReferenceWeightsWithDerivatives(coordinationNumber, referenceCn, referenceCounts);

    if (!weighting.has_value())
    {
        return std::unexpected(weighting.error());
    }

    // The charge scaling works in the effective nuclear charge: Z for the
    // all-electron elements, Z less the ECP core beyond krypton (§1.4). The
    // atom's own state and every reference state (its own and the neighbour
    // share's) are scaled in that charge.
    const auto effectiveCharge = D4EffectiveNuclearCharge(atomicNumber, partialCharge);

    if (!effectiveCharge.has_value())
    {
        return std::unexpected(effectiveCharge.error());
    }

    AtomPolarizabilityState result;
    result.alpha.assign(d4tables::kFrequencies, 0.0);

    if (withDerivatives)
    {
        result.dAlphaDcn.assign(d4tables::kFrequencies, 0.0);
        result.dAlphaDq.assign(d4tables::kFrequencies, 0.0);
    }

    if (withSecondDerivatives)
    {
        result.d2AlphaDcn2.assign(d4tables::kFrequencies, 0.0);
        result.d2AlphaDcnDq.assign(d4tables::kFrequencies, 0.0);
        result.d2AlphaDq2.assign(d4tables::kFrequencies, 0.0);
    }

    for (std::size_t k = 0; k < references.size(); ++k)
    {
        const double weight = weighting->weights[k];
        const double weightDerivative = weighting->derivatives[k];
        const double weightSecondDerivative =
            withSecondDerivatives ? weighting->secondDerivatives[k] : 0.0;

        if (weight == 0.0 && weightDerivative == 0.0 && weightSecondDerivative == 0.0)
        {
            continue;
        }

        const double referenceChargeValue =
            d4internal::kLegacyPrecision ? d4tables::kLegacyCharge[base + k] : references[k].charge;
        const auto referenceCharge = D4EffectiveNuclearCharge(atomicNumber, referenceChargeValue);

        if (!referenceCharge.has_value())
        {
            return std::unexpected(referenceCharge.error());
        }

        auto scaling = D4ChargeScaling(atomicNumber, *effectiveCharge, *referenceCharge);

        if (!scaling.has_value())
        {
            return std::unexpected(scaling.error());
        }

        double scalingDerivative = 0.0;

        if (withDerivatives)
        {
            auto derivative =
                ChargeScalingDerivative(atomicNumber, *effectiveCharge, *referenceCharge);

            if (!derivative.has_value())
            {
                return std::unexpected(derivative.error());
            }

            scalingDerivative = *derivative;
        }

        double scalingSecondDerivative = 0.0;

        if (withSecondDerivatives)
        {
            auto derivative =
                ChargeScalingSecondDerivative(atomicNumber, *effectiveCharge, *referenceCharge);

            if (!derivative.has_value())
            {
                return std::unexpected(derivative.error());
            }

            scalingSecondDerivative = *derivative;
        }

        // The reference carries its whole molecule's polarizability; take back the
        // x-element atoms' share, each in its own reference system.
        double neighbours = 0.0;
        const int xElement = d4internal::kChemicalXElement ? d4tables::kChemicalXElement[base + k]
                                                           : references[k].xElement;

        if (xElement != 0 && references[k].xCount != 0.0 && references[k].xScale != 0.0)
        {
            const double xReferenceChargeValue = d4internal::kLegacyReferenceCharge
                                                     ? d4tables::kLegacyReferenceCharge[base + k]
                                                     : references[k].xReferenceCharge;
            const auto neighbourCharge = D4EffectiveNuclearCharge(xElement, references[k].xCharge);
            const auto neighbourReferenceCharge =
                D4EffectiveNuclearCharge(xElement, xReferenceChargeValue);

            if (!neighbourCharge.has_value())
            {
                return std::unexpected(neighbourCharge.error());
            }

            if (!neighbourReferenceCharge.has_value())
            {
                return std::unexpected(neighbourReferenceCharge.error());
            }

            auto neighbourScaling =
                D4ChargeScaling(xElement, *neighbourCharge, *neighbourReferenceCharge);

            if (!neighbourScaling.has_value())
            {
                return std::unexpected(neighbourScaling.error());
            }

            neighbours = references[k].xCount * references[k].xScale * (*neighbourScaling);
        }

        for (std::size_t j = 0; j < d4tables::kFrequencies; ++j)
        {
            // The reference program clips the reduced reference polarizability
            // at zero after the subtraction.  Every derivative below is
            // proportional to the clipped value, so it is zero on the
            // clipped side exactly as the reference's own derivative is.  A
            // measurement build can drop the clip to isolate it.
            const double reduced = (references[k].alpha[j] - neighbours * references[k].xAlpha[j]) *
                                   references[k].scale;
            const double atomAlpha = d4internal::kLegacyZeroClip ? reduced : std::max(reduced, 0.0);
            result.alpha[j] += atomAlpha * (*scaling) * weight;

            if (withDerivatives)
            {
                result.dAlphaDcn[j] += atomAlpha * (*scaling) * weightDerivative;
                result.dAlphaDq[j] += atomAlpha * scalingDerivative * weight;
            }

            if (withSecondDerivatives)
            {
                result.d2AlphaDcn2[j] += atomAlpha * (*scaling) * weightSecondDerivative;
                result.d2AlphaDcnDq[j] += atomAlpha * scalingDerivative * weightDerivative;
                result.d2AlphaDq2[j] += atomAlpha * scalingSecondDerivative * weight;
            }
        }
    }

    return result;
}

// The state one two-body pass produces: the energy, the pairs the energy sums,
// and the charge-model intermediates a derivative request consumes.
struct TwoBodyEvaluation {
    double energy = 0.0; ///< The two-body energy, Hartree.
    std::vector<D4TwoBodyPair> pairs; ///< The counted pairs, in the energy's order.
    /// The pairs' C6 coefficients as the three-body term consumes them: the
    /// reference weighting evaluated at zero partial charge, n * n, symmetric.
    /// The reference program recomputes the coefficients with q = 0 for the
    /// ATM sum, so the three-body term does not see the charge response.
    std::vector<double> threeBodyC6;
    std::vector<double> coordinationNumbers; ///< The weight CN, one per atom.
    std::vector<double> charges; ///< The EEQ partial charges, one per atom.
    EeqState eeq; ///< The kept charge-model factorisation and its intermediates.
    std::vector<std::vector<double>> alpha; ///< The frequency-grid polarizabilities.
    std::vector<std::vector<double>> dAlphaDcn; ///< Their CN derivatives.
    std::vector<std::vector<double>> dAlphaDq; ///< Their charge derivatives.
    std::vector<std::vector<double>> d2AlphaDcn2; ///< Their second CN derivatives.
    std::vector<std::vector<double>> d2AlphaDcnDq; ///< Their mixed CN-charge derivatives.
    std::vector<std::vector<double>> d2AlphaDq2; ///< Their second charge derivatives.
    /// The same six arrays at zero partial charge: the three-body term's own
    /// coefficients and derivatives.  The reference program takes the ATM
    /// only through the coordination-number chain, so the charge columns of
    /// this set are not part of the model's charge response.
    std::vector<std::vector<double>> zeroChargeAlpha;
    std::vector<std::vector<double>> zeroChargeDAlphaDcn;
    std::vector<std::vector<double>> zeroChargeDAlphaDq;
    std::vector<std::vector<double>> zeroChargeD2AlphaDcn2;
    std::vector<std::vector<double>> zeroChargeD2AlphaDcnDq;
    std::vector<std::vector<double>> zeroChargeD2AlphaDq2;
};

// The two-body dispersion energy: equations 18 to 21 over the unordered pairs, once each.
// The pair list is the energy's own: a consumer of the coefficients and the energy
// cannot disagree about which pairs the energy sums.
Result<TwoBodyEvaluation> EvaluateTwoBody(
    const Geometry& geometry,
    const D4Parameters& parameters,
    std::span<const int> counts,
    double totalCharge,
    bool withDerivatives,
    bool withSecondDerivatives,
    internal::DispersionOperationCounts* operations = nullptr) {
    const std::size_t n = geometry.atoms.size();

    for (const Atom& atom : geometry.atoms)
    {
        if (atom.atomicNumber < 1 || atom.atomicNumber > d4tables::kReferenceMaxElement)
        {
            return std::unexpected(ErrorCode::kUnsupported);
        }
    }

    if (counts.size() != std::size(d4tables::kElementReference))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    TwoBodyEvaluation result;

    if (n == 0)
    {
        return result;
    }

    auto coordination = D4CoordinationNumbers(geometry);

    if (!coordination.has_value())
    {
        return std::unexpected(coordination.error());
    }

    result.coordinationNumbers = std::move(*coordination);
    auto eeq = SolveEeq(geometry, totalCharge, operations);

    if (!eeq.has_value())
    {
        return std::unexpected(eeq.error());
    }

    result.eeq = std::move(*eeq);
    result.charges = result.eeq.charges;

    if (result.charges.empty())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    result.alpha.resize(n);
    result.threeBodyC6.assign(n * n, 0.0);
    result.zeroChargeAlpha.resize(n);

    if (withDerivatives)
    {
        result.dAlphaDcn.resize(n);
        result.dAlphaDq.resize(n);
        result.zeroChargeDAlphaDcn.resize(n);
        result.zeroChargeDAlphaDq.resize(n);
    }

    if (withSecondDerivatives)
    {
        result.d2AlphaDcn2.resize(n);
        result.d2AlphaDcnDq.resize(n);
        result.d2AlphaDq2.resize(n);
        result.zeroChargeD2AlphaDcn2.resize(n);
        result.zeroChargeD2AlphaDcnDq.resize(n);
        result.zeroChargeD2AlphaDq2.resize(n);
    }

    for (std::size_t a = 0; a < n; ++a)
    {
        auto atomAlpha = AtomPolarizabilities(geometry,
                                              a,
                                              result.coordinationNumbers[a],
                                              result.charges[a],
                                              counts,
                                              withDerivatives,
                                              withSecondDerivatives);

        if (!atomAlpha.has_value())
        {
            return std::unexpected(atomAlpha.error());
        }

        result.alpha[a] = std::move(atomAlpha->alpha);

        // The three-body term's own coefficients: the same weighting with the
        // partial charge held at zero, as the reference program evaluates it.
        auto zeroAlpha = AtomPolarizabilities(geometry,
                                              a,
                                              result.coordinationNumbers[a],
                                              0.0,
                                              counts,
                                              withDerivatives,
                                              withSecondDerivatives);

        if (!zeroAlpha.has_value())
        {
            return std::unexpected(zeroAlpha.error());
        }

        result.zeroChargeAlpha[a] = std::move(zeroAlpha->alpha);

        if (withDerivatives)
        {
            result.zeroChargeDAlphaDcn[a] = std::move(zeroAlpha->dAlphaDcn);
            result.zeroChargeDAlphaDq[a] = std::move(zeroAlpha->dAlphaDq);
        }

        if (withSecondDerivatives)
        {
            result.zeroChargeD2AlphaDcn2[a] = std::move(zeroAlpha->d2AlphaDcn2);
            result.zeroChargeD2AlphaDcnDq[a] = std::move(zeroAlpha->d2AlphaDcnDq);
            result.zeroChargeD2AlphaDq2[a] = std::move(zeroAlpha->d2AlphaDq2);
        }

        if (withDerivatives)
        {
            result.dAlphaDcn[a] = std::move(atomAlpha->dAlphaDcn);
            result.dAlphaDq[a] = std::move(atomAlpha->dAlphaDq);
        }

        if (withSecondDerivatives)
        {
            result.d2AlphaDcn2[a] = std::move(atomAlpha->d2AlphaDcn2);
            result.d2AlphaDcnDq[a] = std::move(atomAlpha->d2AlphaDcnDq);
            result.d2AlphaDq2[a] = std::move(atomAlpha->d2AlphaDq2);
        }
    }

    double energy = 0.0;

    for (std::size_t a = 0; a + 1 < n; ++a)
    {
        const int elementA = geometry.atoms[a].atomicNumber;

        for (std::size_t b = a + 1; b < n; ++b)
        {
            if (operations != nullptr)
            {
                operations->pairCandidates += 1;
            }

            const int elementB = geometry.atoms[b].atomicNumber;
            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);

            if (r <= 0.0)
            {
                if (operations != nullptr)
                {
                    operations->pairCutoffRejects += 1;
                }

                continue;
            }

            auto c6 = D4CasimirPolderC6(result.alpha[a], result.alpha[b]);

            if (!c6.has_value())
            {
                return std::unexpected(c6.error());
            }

            auto threeBodyC6 =
                D4CasimirPolderC6(result.zeroChargeAlpha[a], result.zeroChargeAlpha[b]);

            if (!threeBodyC6.has_value())
            {
                return std::unexpected(threeBodyC6.error());
            }

            result.threeBodyC6[a * n + b] = *threeBodyC6;
            result.threeBodyC6[b * n + a] = *threeBodyC6;

            // The D3 scheme's dipole-quadrupole relation, adopted for R0.
            const double c8 = 3.0 * (*c6) * d3tables::kR2R4[elementA] * d3tables::kR2R4[elementB];

            if (!(*c6 > 0.0))
            {
                continue;
            }

            const double r0 = std::sqrt(c8 / (*c6));
            const double damped = parameters.a1 * r0 + parameters.a2;
            const double r6 = std::pow(r, 6.0);
            const double r8 = r6 * r * r;
            const double damped6 = std::pow(damped, 6.0);
            const double damped8 = damped6 * damped * damped;

            result.pairs.push_back(D4TwoBodyPair{a, b, *c6, c8, damped});

            energy += parameters.s6 * (*c6) / (r6 + damped6) + parameters.s8 * c8 / (r8 + damped8);

            if (operations != nullptr)
            {
                operations->pairTermsAccumulated += 1;
                operations->d4TwoBodyPairAccumulations += 1;
            }
        }
    }

    // Equation 18 sums the unordered pairs: this is the whole energy, never doubled.
    result.energy = -energy;
    return result;
}

// The model's three-body cutoff: a triple is summed only when every pair
// distance is below 40 Bohr (the reference program's default, reproduced at
// 39.9 Bohr summed and 40.1 Bohr excluded).
constexpr double kThreeBodyCutoffBohr = 40.0;

// One counted triple and the quantities its energy and derivative consume.
struct TripleContribution {
    double energy = 0.0; ///< s9 C9 f3 A, Hartree.
    double geometric = 0.0; ///< A, length^-9.
    double damping = 0.0; ///< f3.
    double dampingExponent = 0.0; ///< t = (f1 f2 f3 / P)^(alp/3) before the 1/(1+6t).
    double c9 = 0.0; ///< The three-body coefficient.
    double c6ab = 0.0;
    double c6bc = 0.0;
    double c6ca = 0.0;
    double rab = 0.0;
    double rbc = 0.0;
    double rca = 0.0;
};

// One triple's term, or false when the cutoff or a missing pair excludes it.
bool ComputeTriple(double rab,
                   double rbc,
                   double rca,
                   double c6ab,
                   double c6bc,
                   double c6ca,
                   double radiusAb,
                   double radiusBc,
                   double radiusCa,
                   const D4Parameters& parameters,
                   double cutoffBohr,
                   TripleContribution& out) {
    if (!(rab < cutoffBohr) || !(rbc < cutoffBohr) || !(rca < cutoffBohr))
    {
        return false;
    }

    // A pair the two-body energy does not sum has no coefficient to carry into
    // the triple.
    if (!(c6ab > 0.0) || !(c6bc > 0.0) || !(c6ca > 0.0))
    {
        return false;
    }

    const double squaredAB = rab * rab;
    const double squaredBC = rbc * rbc;
    const double squaredCA = rca * rca;
    const double product = rab * rbc * rca;
    const double product5 = std::pow(product, 5.0);
    const double product3 = std::pow(product, 3.0);

    // (3 cos a cos b cos c + 1) / (rab rbc rca)^3, written in the three
    // squared distances.
    const double geometric = 0.375 * (squaredAB + squaredBC - squaredCA) *
                                 (squaredAB - squaredBC + squaredCA) *
                                 (-squaredAB + squaredBC + squaredCA) / product5 +
                             1.0 / product3;

    const double c9 = std::sqrt(c6ab * c6bc * c6ca);
    const double radii = radiusAb * radiusBc * radiusCa;
    const double dampingExponent = std::pow(radii / product, parameters.alp / 3.0);
    const double damping = 1.0 / (1.0 + 6.0 * dampingExponent);

    out.energy = parameters.s9 * c9 * damping * geometric;
    out.geometric = geometric;
    out.damping = damping;
    out.dampingExponent = dampingExponent;
    out.c9 = c9;
    out.c6ab = c6ab;
    out.c6bc = c6bc;
    out.c6ca = c6ca;
    out.rab = rab;
    out.rbc = rbc;
    out.rca = rca;
    return true;
}

// The Axilrod-Teller-Muto three-body term: equation 24 of the model, with the
// geometric factor written in squared distances so no angle is computed. The
// pair coefficients are the two-body pass's own, so the three-body term rides
// the same coordination-number and charge chain.
double ThreeBodyEnergy(const Geometry& geometry,
                       const D4Parameters& parameters,
                       const std::vector<D4TwoBodyPair>& pairs,
                       const std::vector<double>& threeBodyC6,
                       internal::DispersionOperationCounts* operations = nullptr,
                       double cutoffBohr = kThreeBodyCutoffBohr) {
    if (parameters.s9 == 0.0)
    {
        return 0.0;
    }

    const std::size_t n = geometry.atoms.size();

    if (n < 3)
    {
        return 0.0;
    }

    // The triple coefficients are the zero-charge C6; the damping radii are
    // the pair radii, which do not carry a charge.
    const std::vector<double>& c6 = threeBodyC6;
    std::vector<double> dampingRadius(n * n, 0.0);
    std::vector<double> distance(n * n, 0.0);

    for (const D4TwoBodyPair& pair : pairs)
    {
        dampingRadius[pair.first * n + pair.second] = pair.radius;
        dampingRadius[pair.second * n + pair.first] = pair.radius;
    }

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            distance[a * n + b] = r;
            distance[b * n + a] = r;
        }
    }

    double energy = 0.0;

    for (std::size_t a = 0; a + 2 < n; ++a)
    {
        for (std::size_t b = a + 1; b + 1 < n; ++b)
        {
            for (std::size_t c = b + 1; c < n; ++c)
            {
                if (operations != nullptr)
                {
                    operations->tripleCandidates += 1;
                }

                TripleContribution term;

                if (ComputeTriple(distance[a * n + b],
                                  distance[b * n + c],
                                  distance[c * n + a],
                                  c6[a * n + b],
                                  c6[b * n + c],
                                  c6[c * n + a],
                                  dampingRadius[a * n + b],
                                  dampingRadius[b * n + c],
                                  dampingRadius[c * n + a],
                                  parameters,
                                  cutoffBohr,
                                  term))
                {
                    energy += term.energy;

                    if (operations != nullptr)
                    {
                        operations->tripleTermsAccumulated += 1;
                        operations->d4AtmTripletAccumulations += 1;
                    }
                } else if (operations != nullptr)
                { operations->tripleCutoffRejects += 1; }
            }
        }
    }

    return energy;
}

// One triple's energy derivatives with respect to its three pair distances.
struct TripleDistanceDerivatives {
    double rab = 0.0;
    double rbc = 0.0;
    double rca = 0.0;
};

TripleDistanceDerivatives TripleDerivatives(const TripleContribution& term,
                                            const D4Parameters& parameters) {
    const double q1 = term.rab * term.rab;
    const double q2 = term.rbc * term.rbc;
    const double q3 = term.rca * term.rca;
    const double product = term.rab * term.rbc * term.rca;

    const double first = q1 + q2 - q3;
    const double second = q1 - q2 + q3;
    const double third = -q1 + q2 + q3;
    const double numerator = first * second * third;

    const double dNumerator1 = second * third + first * third - first * second;
    const double dNumerator2 = second * third - first * third + first * second;
    const double dNumerator3 = -second * third + first * third + first * second;

    const double product5 = std::pow(product, 5.0);
    const double product3 = std::pow(product, 3.0);
    const double product4 = product3 * product;
    const double product6 = product3 * product3;
    const double dGeometricDProduct = -1.875 * numerator / product6 - 3.0 / product4;

    const auto distanceDerivative = [&](double dNumerator, double distance) {
        const double dGeometricDSquared = 0.375 * dNumerator / product5;
        const double dGeometricDDistance =
            dGeometricDSquared * 2.0 * distance + dGeometricDProduct * (product / distance);

        // t = (radii / P)^(alp/3), f = 1 / (1 + 6 t); d f / d r = 6 t (alp/3) / (r (1+6t)^2).
        // Written from t, not from 1/f: f can be far below unity and 1/f^2 would
        // overflow a derivative that is itself small.
        const double dampingDenominator = 1.0 + 6.0 * term.dampingExponent;
        const double dampingDerivative = 6.0 * term.dampingExponent * (parameters.alp / 3.0) /
                                         (distance * dampingDenominator * dampingDenominator);

        return parameters.s9 * term.c9 *
               (term.damping * dGeometricDDistance + term.geometric * dampingDerivative);
    };

    TripleDistanceDerivatives derivatives;
    derivatives.rab = distanceDerivative(dNumerator1, term.rab);
    derivatives.rbc = distanceDerivative(dNumerator2, term.rbc);
    derivatives.rca = distanceDerivative(dNumerator3, term.rca);
    return derivatives;
}

// The trapezium weights of the Casimir-Polder quadrature, so the C6 derivative
// is the same quadrature's derivative.
std::array<double, kD4FrequencyPointCount> TrapeziumWeights() {
    const std::span<const double> grid = D4FrequencyGrid();
    std::array<double, kD4FrequencyPointCount> weights{};

    for (std::size_t j = 0; j + 1 < grid.size(); ++j)
    {
        const double width = grid[j + 1] - grid[j];
        weights[j] += width;
        weights[j + 1] += width;
    }

    return weights;
}

// d CN_a / d r_ab of the weight counting function (the electronegativity factor
// included).
double WeightCoordinationDerivative(int elementA, int elementB, double distance) {
    const d4tables::CnElement& first = d4tables::kCnElementTable[elementA - 1];
    const d4tables::CnElement& second = d4tables::kCnElementTable[elementB - 1];
    const double radii = first.covalentRadiusD3 + second.covalentRadiusD3;
    const double argument = -kCnSteepness * (distance / radii - 1.0);

    return ElectronegativityFactor(first.paulingElectronegativity,
                                   second.paulingElectronegativity) *
           (-kCnSteepness / radii) / std::sqrt(std::numbers::pi) * std::exp(-argument * argument);
}

// d n_a / d r_ab of the EEQ counting function (without the factor).
double ChargeCoordinationDerivative(int elementA, int elementB, double distance) {
    const d4tables::CnElement& first = d4tables::kCnElementTable[elementA - 1];
    const d4tables::CnElement& second = d4tables::kCnElementTable[elementB - 1];
    const double radii = first.covalentRadiusD3 + second.covalentRadiusD3;
    const double argument = -kCnSteepness * (distance / radii - 1.0);

    return (-kCnSteepness / radii) / std::sqrt(std::numbers::pi) * std::exp(-argument * argument);
}

// d A_ab / d r_ab of the charge kernel's off-diagonal element.
double KernelDistanceDerivative(int elementA, int elementB, double distance) {
    const d4tables::EeqElement& first = d4tables::kEeqElementTable[elementA - 1];
    const d4tables::EeqElement& second = d4tables::kEeqElementTable[elementB - 1];
    const double gamma = ChargeWidth(first.radius, second.radius);

    return (2.0 * gamma / std::sqrt(std::numbers::pi)) *
               std::exp(-gamma * gamma * distance * distance) / distance -
           std::erf(gamma * distance) / (distance * distance);
}

// d^2 CN_a / d r_ab^2 of the weight counting function (the electronegativity
// factor included): -2 F k^2 u exp(-u^2) / (radii^2 sqrt(pi)), u the erf
// argument.
double WeightCoordinationSecondDerivative(int elementA, int elementB, double distance) {
    const d4tables::CnElement& first = d4tables::kCnElementTable[elementA - 1];
    const d4tables::CnElement& second = d4tables::kCnElementTable[elementB - 1];
    const double radii = first.covalentRadiusD3 + second.covalentRadiusD3;
    const double argument = -kCnSteepness * (distance / radii - 1.0);

    return ElectronegativityFactor(first.paulingElectronegativity,
                                   second.paulingElectronegativity) *
           (-2.0 * kCnSteepness * kCnSteepness * argument) /
           (radii * radii * std::sqrt(std::numbers::pi)) * std::exp(-argument * argument);
}

// d^2 n_a / d r_ab^2 of the EEQ counting function (without the factor).
double ChargeCoordinationSecondDerivative(int elementA, int elementB, double distance) {
    const d4tables::CnElement& first = d4tables::kCnElementTable[elementA - 1];
    const d4tables::CnElement& second = d4tables::kCnElementTable[elementB - 1];
    const double radii = first.covalentRadiusD3 + second.covalentRadiusD3;
    const double argument = -kCnSteepness * (distance / radii - 1.0);

    return (-2.0 * kCnSteepness * kCnSteepness * argument) /
           (radii * radii * std::sqrt(std::numbers::pi)) * std::exp(-argument * argument);
}

// d^2 A_ab / d r_ab^2 of the charge kernel's off-diagonal element:
// -4 gamma^3 exp(-gamma^2 r^2) / sqrt(pi) - 4 gamma exp(-gamma^2 r^2) / (sqrt(pi) r^2)
// + 2 erf(gamma r) / r^3.
double KernelDistanceSecondDerivative(int elementA, int elementB, double distance) {
    const d4tables::EeqElement& first = d4tables::kEeqElementTable[elementA - 1];
    const d4tables::EeqElement& second = d4tables::kEeqElementTable[elementB - 1];
    const double gamma = ChargeWidth(first.radius, second.radius);
    const double exponential = std::exp(-gamma * gamma * distance * distance);
    const double root = std::sqrt(std::numbers::pi);

    return -(4.0 * gamma * gamma * gamma / root) * exponential -
           (4.0 * gamma / (root * distance * distance)) * exponential +
           2.0 * std::erf(gamma * distance) / (distance * distance * distance);
}

// One triple's energy second derivatives with respect to its three pair
// distances, in the order (rab, rbc, rca).
struct TripleDistanceSecondDerivatives {
    std::array<std::array<double, 3>, 3> value{}; ///< [i][j] = d^2E3/dr_i dr_j.
};

// The exact second derivatives of s9 C9 f3 A in the three pair distances: the
// geometric factor's numerator and denominator powers are differentiated in
// closed form, the damping through t = (radii / P)^(alp/3) with P the product
// of the distances.
TripleDistanceSecondDerivatives TripleSecondDerivatives(const TripleContribution& term,
                                                        const D4Parameters& parameters) {
    const double distance[3] = {term.rab, term.rbc, term.rca};
    const double squared[3] = {
        distance[0] * distance[0], distance[1] * distance[1], distance[2] * distance[2]};
    const double product = distance[0] * distance[1] * distance[2];
    const double side[3] = {squared[0] + squared[1] - squared[2],
                            squared[0] - squared[1] + squared[2],
                            -squared[0] + squared[1] + squared[2]};
    const double numerator = side[0] * side[1] * side[2];

    // dN/dq_i and d^2N/dq_i dq_j of N = s1 s2 s3, q_i = r_i^2.
    const double gradient[3] = {side[1] * side[2] + side[0] * side[2] - side[0] * side[1],
                                side[1] * side[2] - side[0] * side[2] + side[0] * side[1],
                                -side[1] * side[2] + side[0] * side[2] + side[0] * side[1]};
    const double curvature[3][3] = {
        {2.0 * side[2] - 2.0 * side[1] - 2.0 * side[0], 2.0 * side[0], 2.0 * side[1]},
        {2.0 * side[0], 2.0 * side[1] - 2.0 * side[2] - 2.0 * side[0], 2.0 * side[2]},
        {2.0 * side[1], 2.0 * side[2], 2.0 * side[0] - 2.0 * side[1] - 2.0 * side[2]}};

    const double power3 = 1.0 / std::pow(product, 3.0);
    const double power5 = 1.0 / std::pow(product, 5.0);

    double geometricFirst[3] = {};
    double geometricSecond[3][3] = {};

    for (int i = 0; i < 3; ++i)
    {
        const double numeratorFirst = 2.0 * distance[i] * gradient[i];
        geometricFirst[i] =
            0.375 * (numeratorFirst * power5 - 5.0 * numerator * power5 / distance[i]) -
            3.0 * power3 / distance[i];
    }

    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            const double numeratorSecond = 2.0 * (i == j ? gradient[i] : 0.0) +
                                           4.0 * distance[i] * distance[j] * curvature[i][j];
            const double power5Second = 25.0 * power5 / (distance[i] * distance[j]) +
                                        (i == j ? 5.0 * power5 / (distance[i] * distance[i]) : 0.0);
            const double power3Second = 9.0 * power3 / (distance[i] * distance[j]) +
                                        (i == j ? 3.0 * power3 / (distance[i] * distance[i]) : 0.0);

            geometricSecond[i][j] =
                0.375 * (numeratorSecond * power5 -
                         5.0 * power5 * (2.0 * distance[i] * gradient[i]) / distance[j] -
                         5.0 * power5 * (2.0 * distance[j] * gradient[j]) / distance[i] +
                         numerator * power5Second) +
                power3Second;
        }
    }

    const double exponent = parameters.alp / 3.0;
    const double dampingScalar =
        6.0 * exponent * term.dampingExponent * term.damping * term.damping;
    double dampingFirst[3] = {};
    double dampingSecond[3][3] = {};

    for (int i = 0; i < 3; ++i)
    {
        dampingFirst[i] = dampingScalar / distance[i];
    }

    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            dampingSecond[i][j] =
                dampingScalar * (12.0 * exponent * term.dampingExponent * term.damping - exponent) /
                (distance[i] * distance[j]);

            if (i == j)
            {
                dampingSecond[i][j] -= dampingScalar / (distance[i] * distance[i]);
            }
        }
    }

    TripleDistanceSecondDerivatives result;
    const double scale = parameters.s9 * term.c9;

    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            result.value[i][j] =
                scale *
                (dampingSecond[i][j] * term.geometric + dampingFirst[i] * geometricFirst[j] +
                 dampingFirst[j] * geometricFirst[i] + term.damping * geometricSecond[i][j]);
        }
    }

    return result;
}

// One counted pair's C6 derivatives with respect to the four internal
// variables that carry its geometry dependence: the two atoms' weight CN and
// charge.  A second-derivative request adds the second derivatives.
struct PairVariableDerivatives {
    double cnA = 0.0; ///< dC6/dCN_a.
    double cnB = 0.0; ///< dC6/dCN_b.
    double qA = 0.0; ///< dC6/dq_a.
    double qB = 0.0; ///< dC6/dq_b.
    double cnAA = 0.0; ///< d^2C6/dCN_a^2.
    double cnAqA = 0.0; ///< d^2C6/dCN_a dq_a.
    double qAqA = 0.0; ///< d^2C6/dq_a^2.
    double cnBB = 0.0; ///< d^2C6/dCN_b^2.
    double cnBqB = 0.0; ///< d^2C6/dCN_b dq_b.
    double qBqB = 0.0; ///< d^2C6/dq_b^2.
    double cnAB = 0.0; ///< d^2C6/dCN_a dCN_b.
    double cnAqB = 0.0; ///< d^2C6/dCN_a dq_b.
    double qAcnB = 0.0; ///< d^2C6/dq_a dCN_b.
    double qAqB = 0.0; ///< d^2C6/dq_a dq_b.
};

PairVariableDerivatives PairC6Derivatives(
    const TwoBodyEvaluation& evaluation,
    const D4TwoBodyPair& pair,
    const std::array<double, kD4FrequencyPointCount>& trapezium,
    bool withSecondDerivatives,
    bool zeroCharge = false) {
    PairVariableDerivatives result;
    const auto& alpha = zeroCharge ? evaluation.zeroChargeAlpha : evaluation.alpha;
    const auto& dAlphaDcn = zeroCharge ? evaluation.zeroChargeDAlphaDcn : evaluation.dAlphaDcn;
    const auto& dAlphaDq = zeroCharge ? evaluation.zeroChargeDAlphaDq : evaluation.dAlphaDq;
    const auto& d2AlphaDcn2 =
        zeroCharge ? evaluation.zeroChargeD2AlphaDcn2 : evaluation.d2AlphaDcn2;
    const auto& d2AlphaDcnDq =
        zeroCharge ? evaluation.zeroChargeD2AlphaDcnDq : evaluation.d2AlphaDcnDq;
    const auto& d2AlphaDq2 = zeroCharge ? evaluation.zeroChargeD2AlphaDq2 : evaluation.d2AlphaDq2;

    for (std::size_t j = 0; j < d4tables::kFrequencies; ++j)
    {
        const double omega = (3.0 / (2.0 * std::numbers::pi)) * trapezium[j];
        const double alphaA = alpha[pair.first][j];
        const double alphaB = alpha[pair.second][j];
        const double dCnA = dAlphaDcn[pair.first][j];
        const double dCnB = dAlphaDcn[pair.second][j];
        const double dQa = dAlphaDq[pair.first][j];
        const double dQb = dAlphaDq[pair.second][j];

        result.cnA += omega * alphaB * dCnA;
        result.cnB += omega * alphaA * dCnB;
        result.qA += omega * alphaB * dQa;
        result.qB += omega * alphaA * dQb;

        if (withSecondDerivatives)
        {
            result.cnAA += omega * alphaB * d2AlphaDcn2[pair.first][j];
            result.cnAqA += omega * alphaB * d2AlphaDcnDq[pair.first][j];
            result.qAqA += omega * alphaB * d2AlphaDq2[pair.first][j];
            result.cnBB += omega * alphaA * d2AlphaDcn2[pair.second][j];
            result.cnBqB += omega * alphaA * d2AlphaDcnDq[pair.second][j];
            result.qBqB += omega * alphaA * d2AlphaDq2[pair.second][j];
            result.cnAB += omega * dCnA * dCnB;
            result.cnAqB += omega * dCnA * dQb;
            result.qAcnB += omega * dQa * dCnB;
            result.qAqB += omega * dQa * dQb;
        }
    }

    return result;
}

// One counted triple, its energy term and its distance derivatives.
struct D4Triple {
    std::size_t first = 0; ///< The lowest atom index.
    std::size_t second = 0; ///< The middle atom index.
    std::size_t third = 0; ///< The highest atom index.
    TripleContribution term; ///< The energy term the triple contributes.
    TripleDistanceDerivatives firstDerivatives; ///< dE3/dr in the three distances.
};

// The pair data the gradient and the Hessian share: the counted pairs'
// coefficients and distance derivatives.  One assembly serves both orders, so
// the two cannot disagree about which pairs the energy sums.
struct D4Core {
    std::vector<double> distance; ///< r_ab, n * n.
    std::vector<std::array<double, 3>> unit; ///< (R_a - R_b) / r_ab, n * n.
    std::vector<double> coefficient; ///< dE/dC6_ab, n * n.
    std::vector<double> pairFirst; ///< dE2/dr_ab, n * n.
    std::vector<double> pairSecond; ///< d^2E2/dr_ab^2, n * n.
    std::vector<double> pairMixed; ///< d^2E/dr_ab dC6_ab, n * n.
    std::vector<std::size_t> pairIndex; ///< The pairs-list index of (a, b), or kNoPair.
    std::vector<PairVariableDerivatives> pairDerivatives; ///< The pairs' dC6/dv.
    /// The triples' dE3/dC6_ab at zero partial charge, n * n, and the pairs'
    /// C6 variable derivatives at zero charge.  The three-body model takes no
    /// charge response, so only the coordination-number columns of the
    /// derivative set enter the derivative chains.
    std::vector<double> threeBodyCoefficient;
    std::vector<PairVariableDerivatives> pairDerivativesThreeBody;
    double twoBodyEnergy = 0.0; ///< The two-body energy, Hartree.
    /// The triple stream's observed accounting: passes and the peak number of
    /// live records.  The loop materialises one record per pass, so the peak is
    /// one for any geometry.
    std::size_t triplePasses = 0;
    std::size_t triplePeakLive = 0;
};

constexpr std::size_t kNoPair = std::numeric_limits<std::size_t>::max();

D4Core BuildD4Core(const Geometry& geometry,
                   const D4Parameters& parameters,
                   const TwoBodyEvaluation& evaluation) {
    const std::size_t n = geometry.atoms.size();
    const std::array<double, kD4FrequencyPointCount> trapezium = TrapeziumWeights();

    D4Core core;
    core.distance.assign(n * n, 0.0);
    core.unit.assign(n * n, {0.0, 0.0, 0.0});
    core.coefficient.assign(n * n, 0.0);
    core.threeBodyCoefficient.assign(n * n, 0.0);
    core.pairFirst.assign(n * n, 0.0);
    core.pairSecond.assign(n * n, 0.0);
    core.pairMixed.assign(n * n, 0.0);
    core.pairIndex.assign(n * n, kNoPair);
    core.twoBodyEnergy = evaluation.energy;
    const bool withSecondDerivatives = !evaluation.d2AlphaDcn2.empty();

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            core.distance[a * n + b] = r;
            core.distance[b * n + a] = r;

            if (r > 0.0)
            {
                const std::array<double, 3> unit{dx / r, dy / r, dz / r};
                core.unit[a * n + b] = unit;
                core.unit[b * n + a] = {-unit[0], -unit[1], -unit[2]};
            }
        }
    }

    core.pairDerivatives.resize(evaluation.pairs.size());

    for (std::size_t index = 0; index < evaluation.pairs.size(); ++index)
    {
        const D4TwoBodyPair& pair = evaluation.pairs[index];
        const std::size_t first = pair.first;
        const std::size_t second = pair.second;
        const double r = core.distance[first * n + second];
        const double r2 = r * r;
        const double r6 = r2 * r2 * r2;
        const double r8 = r6 * r2;
        const double radius6 = std::pow(pair.radius, 6.0);
        const double radius8 = radius6 * pair.radius * pair.radius;
        const double denominator6 = r6 + radius6;
        const double denominator8 = r8 + radius8;

        const double h = parameters.s6 / denominator6 +
                         parameters.s8 * 3.0 * d3tables::kR2R4[geometry.atoms[first].atomicNumber] *
                             d3tables::kR2R4[geometry.atoms[second].atomicNumber] / denominator8;
        core.coefficient[first * n + second] = -h;
        core.coefficient[second * n + first] = -h;
        core.pairIndex[first * n + second] = index;
        core.pairIndex[second * n + first] = index;

        // dE2/dr of the pair term: 6 s6 C6 r^5 / (r^6 + f^6)^2
        //                       + 8 s8 C8 r^7 / (r^8 + f^8)^2.
        core.pairFirst[first * n + second] =
            6.0 * parameters.s6 * pair.c6 * (r6 / r) / (denominator6 * denominator6) +
            8.0 * parameters.s8 * pair.c8 * (r6 * r) / (denominator8 * denominator8);

        // d^2E2/dr^2: 6 s6 C6 (5 r^4 / d6^2 - 12 r^10 / d6^3)
        //           + 8 s8 C8 (7 r^6 / d8^2 - 16 r^14 / d8^3).
        core.pairSecond[first * n + second] =
            6.0 * parameters.s6 * pair.c6 *
                (5.0 * r2 * r2 / (denominator6 * denominator6) -
                 12.0 * r6 * r2 * r2 / (denominator6 * denominator6 * denominator6)) +
            8.0 * parameters.s8 * pair.c8 *
                (7.0 * r6 / (denominator8 * denominator8) -
                 16.0 * r6 * r6 * r2 / (denominator8 * denominator8 * denominator8));

        // d^2E2/dr dC6: 6 s6 r^5 / d6^2 + 24 s8 R2R4_a R2R4_b r^7 / d8^2.
        core.pairMixed[first * n + second] =
            6.0 * parameters.s6 * (r6 / r) / (denominator6 * denominator6) +
            24.0 * parameters.s8 * d3tables::kR2R4[geometry.atoms[first].atomicNumber] *
                d3tables::kR2R4[geometry.atoms[second].atomicNumber] * (r6 * r) /
                (denominator8 * denominator8);

        core.pairDerivatives[index] = PairC6Derivatives(evaluation, pair, trapezium, false);
    }

    core.pairDerivativesThreeBody.resize(evaluation.pairs.size());

    for (std::size_t index = 0; index < evaluation.pairs.size(); ++index)
    {
        core.pairDerivativesThreeBody[index] = PairC6Derivatives(
            evaluation, evaluation.pairs[index], trapezium, withSecondDerivatives, true);
    }

    return core;
}

// Calls the consumer once per counted triple: its three atoms, its energy term
// and its distance derivatives.  Nothing per-triple is stored, so a large
// geometry pays O(n^2) memory rather than one record per counted triple; the
// core's stream counters observe a peak of one live record and one pass per
// counted triple.
template <typename Consumer>
void ForEachCountedTriple(const Geometry& geometry,
                          const D4Parameters& parameters,
                          const TwoBodyEvaluation& evaluation,
                          D4Core& core,
                          bool threeBody,
                          Consumer&& consumer,
                          internal::DispersionOperationCounts* operations = nullptr,
                          double cutoffBohr = kThreeBodyCutoffBohr) {
    const std::size_t n = geometry.atoms.size();

    if (!threeBody || parameters.s9 == 0.0 || n < 3)
    {
        return;
    }

    // The triple coefficients are the zero-charge C6; the damping radii are
    // the pair radii, which do not carry a charge.
    std::vector<double> c6 = evaluation.threeBodyC6;
    std::vector<double> dampingRadius(n * n, 0.0);
    std::size_t liveRecords = 0;

    for (const D4TwoBodyPair& pair : evaluation.pairs)
    {
        dampingRadius[pair.first * n + pair.second] = pair.radius;
        dampingRadius[pair.second * n + pair.first] = pair.radius;
    }

    for (std::size_t a = 0; a + 2 < n; ++a)
    {
        for (std::size_t b = a + 1; b + 1 < n; ++b)
        {
            for (std::size_t c = b + 1; c < n; ++c)
            {
                if (operations != nullptr)
                {
                    operations->tripleCandidates += 1;
                }

                TripleContribution term;

                if (!ComputeTriple(core.distance[a * n + b],
                                   core.distance[b * n + c],
                                   core.distance[c * n + a],
                                   c6[a * n + b],
                                   c6[b * n + c],
                                   c6[c * n + a],
                                   dampingRadius[a * n + b],
                                   dampingRadius[b * n + c],
                                   dampingRadius[c * n + a],
                                   parameters,
                                   cutoffBohr,
                                   term))
                {
                    if (operations != nullptr)
                    {
                        operations->tripleCutoffRejects += 1;
                    }

                    continue;
                }

                if (operations != nullptr)
                {
                    operations->tripleTermsAccumulated += 1;
                    operations->d4AtmTripletAccumulations += 1;
                }

                D4Triple triple;
                triple.first = a;
                triple.second = b;
                triple.third = c;
                triple.term = term;
                triple.firstDerivatives = TripleDerivatives(term, parameters);
                ++core.triplePasses;
                ++liveRecords;

                if (liveRecords > core.triplePeakLive)
                {
                    core.triplePeakLive = liveRecords;
                }

                consumer(triple);
                --liveRecords;
            }
        }
    }
}

// The triple contributions both orders share: the energy and the C6
// coefficient adjoints, dE3/dC6_ab = E3_abc / (2 C6_ab) over the third atom.
void AccumulateTriple(const D4Triple& triple,
                      std::size_t n,
                      D4Core& core,
                      double& threeBodyEnergy) {
    threeBodyEnergy += triple.term.energy;

    core.threeBodyCoefficient[triple.first * n + triple.second] +=
        triple.term.energy / (2.0 * triple.term.c6ab);
    core.threeBodyCoefficient[triple.second * n + triple.first] =
        core.threeBodyCoefficient[triple.first * n + triple.second];
    core.threeBodyCoefficient[triple.second * n + triple.third] +=
        triple.term.energy / (2.0 * triple.term.c6bc);
    core.threeBodyCoefficient[triple.third * n + triple.second] =
        core.threeBodyCoefficient[triple.second * n + triple.third];
    core.threeBodyCoefficient[triple.third * n + triple.first] +=
        triple.term.energy / (2.0 * triple.term.c6ca);
    core.threeBodyCoefficient[triple.first * n + triple.third] =
        core.threeBodyCoefficient[triple.third * n + triple.first];
}

// One pair's gradient contribution from its radial derivative.
void AddPairGradient(std::vector<std::array<double, 3>>& gradient,
                     const D4Core& core,
                     std::size_t n,
                     std::size_t first,
                     std::size_t second,
                     double derivative) {
    const double r = core.distance[first * n + second];

    if (!(r > 0.0))
    {
        return;
    }

    const std::array<double, 3>& unit = core.unit[first * n + second];

    for (std::size_t direction = 0; direction < 3; ++direction)
    {
        gradient[first][direction] += derivative * unit[direction];
        gradient[second][direction] -= derivative * unit[direction];
    }
}

// The energy's first derivatives with respect to the internal variables, and
// the charge chain's projected adjoint.
struct D4Adjoints {
    std::vector<double> coordination; ///< dE/dCN_a.
    std::vector<double> charge; ///< dE/dq_a before the constraint projection.
    std::vector<double> projected; ///< The projected charge adjoint lambda.
};

D4Adjoints BuildD4Adjoints(const TwoBodyEvaluation& evaluation,
                           const D4Core& core,
                           internal::DispersionOperationCounts* operations = nullptr) {
    const std::size_t n = evaluation.eeq.size;
    D4Adjoints adjoints;
    adjoints.coordination.assign(n, 0.0);
    adjoints.charge.assign(n, 0.0);

    for (std::size_t index = 0; index < evaluation.pairs.size(); ++index)
    {
        const D4TwoBodyPair& pair = evaluation.pairs[index];
        const double value = core.coefficient[pair.first * n + pair.second];
        const PairVariableDerivatives& derivatives = core.pairDerivatives[index];

        adjoints.coordination[pair.first] += value * derivatives.cnA;
        adjoints.coordination[pair.second] += value * derivatives.cnB;
        adjoints.charge[pair.first] += value * derivatives.qA;
        adjoints.charge[pair.second] += value * derivatives.qB;

        // The three-body coefficients carry their own, zero-charge CN
        // derivatives into the coordination adjoint; the reference model takes
        // no charge response from the three-body term, so its charge columns
        // do not enter adjoints.charge.
        const double threeBodyValue = core.threeBodyCoefficient[pair.first * n + pair.second];
        const PairVariableDerivatives& threeBodyDerivatives = core.pairDerivativesThreeBody[index];
        adjoints.coordination[pair.first] += threeBodyValue * threeBodyDerivatives.cnA;
        adjoints.coordination[pair.second] += threeBodyValue * threeBodyDerivatives.cnB;
    }

    adjoints.projected = adjoints.charge;

    if (n == 0)
    {
        return adjoints;
    }

    CholeskySolve(evaluation.eeq.factor, adjoints.projected, n, operations);
    double projection = 0.0;

    for (double value : adjoints.projected)
    {
        projection += value;
    }

    projection /= evaluation.eeq.onesNorm;

    for (std::size_t a = 0; a < n; ++a)
    {
        adjoints.projected[a] -= projection * evaluation.eeq.ones[a];
    }

    return adjoints;
}

// The adjoint chains' gradient contributions: the weight-CN chain and the
// charge chain, added to the pairs' and triples' fixed-coefficient gradients.
void AddAdjointGradient(std::vector<std::array<double, 3>>& gradient,
                        const Geometry& geometry,
                        const TwoBodyEvaluation& evaluation,
                        const D4Core& core,
                        const D4Adjoints& adjoints) {
    const std::size_t n = geometry.atoms.size();

    // The weight-CN chain: every atom's adjoint rides every pair direction.
    for (std::size_t a = 0; a < n; ++a)
    {
        if (adjoints.coordination[a] == 0.0)
        {
            continue;
        }

        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a)
            {
                continue;
            }

            AddPairGradient(gradient,
                            core,
                            n,
                            a,
                            b,
                            adjoints.coordination[a] *
                                WeightCoordinationDerivative(geometry.atoms[a].atomicNumber,
                                                             geometry.atoms[b].atomicNumber,
                                                             core.distance[a * n + b]));
        }
    }

    // The charge chain: the projected adjoint's right-hand side and kernel
    // derivatives.
    for (std::size_t a = 0; a < n; ++a)
    {
        if (adjoints.projected[a] == 0.0)
        {
            continue;
        }

        const d4tables::EeqElement& element =
            d4tables::kEeqElementTable[geometry.atoms[a].atomicNumber - 1];

        if (!(evaluation.eeq.coordination[a] > 1e-300))
        {
            continue;
        }

        const double coordinationCut = ChargeCoordinationCut(evaluation.eeq.coordination[a]);
        const double coefficientValue = adjoints.projected[a] * element.coordinationScale *
                                        ChargeCoordinationCutSlope(evaluation.eeq.coordination[a]) /
                                        (2.0 * std::sqrt(coordinationCut));

        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a)
            {
                continue;
            }

            AddPairGradient(gradient,
                            core,
                            n,
                            a,
                            b,
                            coefficientValue *
                                ChargeCoordinationDerivative(geometry.atoms[a].atomicNumber,
                                                             geometry.atoms[b].atomicNumber,
                                                             core.distance[a * n + b]));
        }
    }

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            const double weight = adjoints.projected[a] * evaluation.charges[b] +
                                  adjoints.projected[b] * evaluation.charges[a];

            if (weight == 0.0)
            {
                continue;
            }

            AddPairGradient(gradient,
                            core,
                            n,
                            a,
                            b,
                            -weight * KernelDistanceDerivative(geometry.atoms[a].atomicNumber,
                                                               geometry.atoms[b].atomicNumber,
                                                               core.distance[a * n + b]));
        }
    }
}

// The D4 energy and its analytic coordinate gradient, charge-relaxed: every
// geometry dependence of the two-body coefficients and the three-body
// coefficients is differentiated, through the weight CN, the EEQ CN and the
// charges, with the charge response taken by one adjoint solve on the energy
// pass's kept factor.
Result<D4Result> EvaluateD4Gradient(const Geometry& geometry,
                                    const D4Parameters& parameters,
                                    std::span<const int> counts,
                                    const D4Request& request,
                                    internal::DispersionOperationCounts* operations = nullptr) {
    auto evaluation =
        EvaluateTwoBody(geometry, parameters, counts, request.totalCharge, true, false, operations);

    if (!evaluation.has_value())
    {
        return std::unexpected(evaluation.error());
    }

    if (!evaluation->eeq.cholesky)
    {
        // The kernel was not positive definite and the energy path fell back to
        // elimination; the adjoint has no factor to work on.
        return std::unexpected(ErrorCode::kUnsupported);
    }

    const std::size_t n = geometry.atoms.size();
    D4Core core = BuildD4Core(geometry, parameters, *evaluation);
    double threeBodyEnergy = 0.0;
    std::vector<std::array<double, 3>> gradient(n, {0.0, 0.0, 0.0});

    for (const D4TwoBodyPair& pair : evaluation->pairs)
    {
        AddPairGradient(gradient,
                        core,
                        n,
                        pair.first,
                        pair.second,
                        core.pairFirst[pair.first * n + pair.second]);
    }

    ForEachCountedTriple(
        geometry,
        parameters,
        *evaluation,
        core,
        request.threeBody,
        [&](const D4Triple& triple) {
            AccumulateTriple(triple, n, core, threeBodyEnergy);
            AddPairGradient(
                gradient, core, n, triple.first, triple.second, triple.firstDerivatives.rab);
            AddPairGradient(
                gradient, core, n, triple.second, triple.third, triple.firstDerivatives.rbc);
            AddPairGradient(
                gradient, core, n, triple.third, triple.first, triple.firstDerivatives.rca);
        },
        operations,
        request.threeBodyCutoffBohr);

    const D4Adjoints adjoints = BuildD4Adjoints(*evaluation, core, operations);
    AddAdjointGradient(gradient, geometry, *evaluation, core, adjoints);

    D4Result result;
    result.twoBodyEnergy = core.twoBodyEnergy;
    result.threeBodyEnergy = threeBodyEnergy;
    result.energy = result.twoBodyEnergy + result.threeBodyEnergy;
    result.charges = evaluation->charges;
    result.coordinationNumbers = evaluation->coordinationNumbers;
    result.gradient = std::move(gradient);
    return result;
}

// One triple's mixed-derivative columns for the E_Rv matrix: each of the
// triple's three pair directions carries the derivative of C9 in every one
// of its three C6 coefficients, d^2E3/dr_k dC6_p = (dE3/dr_k) / (2 C6_p).
void AddTripleMixed(const D4Triple& triple,
                    std::size_t n,
                    std::size_t variables,
                    const D4Core& core,
                    std::vector<double>& mixed) {
    const std::size_t atoms[3][2] = {
        {triple.first, triple.second}, {triple.second, triple.third}, {triple.third, triple.first}};
    const double c6[3] = {triple.term.c6ab, triple.term.c6bc, triple.term.c6ca};
    const double first[3] = {
        triple.firstDerivatives.rab, triple.firstDerivatives.rbc, triple.firstDerivatives.rca};
    const PairVariableDerivatives* derivatives[3] = {};
    bool complete = true;

    for (std::size_t p = 0; p < 3; ++p)
    {
        // The pair table stores each pair in increasing atom order, so the
        // variable derivatives ride that order, not the traversal's.
        const std::size_t storedFirst = std::min(atoms[p][0], atoms[p][1]);
        const std::size_t storedSecond = std::max(atoms[p][0], atoms[p][1]);
        const std::size_t pairIndex = core.pairIndex[storedFirst * n + storedSecond];
        derivatives[p] = pairIndex == kNoPair ? nullptr : &core.pairDerivativesThreeBody[pairIndex];
        complete = complete && derivatives[p] != nullptr;
    }

    if (!complete)
    {
        return;
    }

    for (std::size_t k = 0; k < 3; ++k)
    {
        const std::array<double, 3>& unit = core.unit[atoms[k][0] * n + atoms[k][1]];

        for (std::size_t p = 0; p < 3; ++p)
        {
            // The three-body model takes the coordination-number chain only;
            // its charge columns carry no charge response.
            const double mixedDerivative = first[k] / (2.0 * c6[p]);
            const double scales[4] = {derivatives[p]->cnA, 0.0, derivatives[p]->cnB, 0.0};
            const std::size_t storedFirst = std::min(atoms[p][0], atoms[p][1]);
            const std::size_t storedSecond = std::max(atoms[p][0], atoms[p][1]);
            const std::size_t columns[4] = {
                storedFirst, n + storedFirst, storedSecond, n + storedSecond};

            for (std::size_t variable = 0; variable < 4; ++variable)
            {
                if (scales[variable] == 0.0)
                {
                    continue;
                }

                for (std::size_t direction = 0; direction < 3; ++direction)
                {
                    const double value = mixedDerivative * scales[variable] * unit[direction];
                    mixed[(3 * atoms[k][0] + direction) * variables + columns[variable]] += value;
                    mixed[(3 * atoms[k][1] + direction) * variables + columns[variable]] -= value;
                }
            }
        }
    }
}

// One triple's C9 cross derivatives for the E_vv matrix: c_pp = -E3/(4 C6_p^2)
// and c_pq = E3/(4 C6_p C6_q), each contracted with its pair's C6 variable
// derivatives.
void AddTripleVariableSecond(const D4Triple& triple,
                             std::size_t n,
                             std::size_t variables,
                             const D4Core& core,
                             std::vector<double>& vv) {
    const std::size_t atoms[3][2] = {
        {triple.first, triple.second}, {triple.second, triple.third}, {triple.third, triple.first}};
    const double c6[3] = {triple.term.c6ab, triple.term.c6bc, triple.term.c6ca};
    std::size_t positions[3][4] = {};
    const PairVariableDerivatives* derivatives[3] = {};

    for (std::size_t p = 0; p < 3; ++p)
    {
        // The pair table stores each pair in increasing atom order, so the
        // variable derivatives ride that order, not the traversal's.
        const std::size_t storedFirst = std::min(atoms[p][0], atoms[p][1]);
        const std::size_t storedSecond = std::max(atoms[p][0], atoms[p][1]);
        positions[p][0] = storedFirst;
        positions[p][1] = n + storedFirst;
        positions[p][2] = storedSecond;
        positions[p][3] = n + storedSecond;
        const std::size_t pairIndex = core.pairIndex[storedFirst * n + storedSecond];
        derivatives[p] = pairIndex == kNoPair ? nullptr : &core.pairDerivativesThreeBody[pairIndex];
    }

    for (std::size_t p = 0; p < 3; ++p)
    {
        if (derivatives[p] == nullptr)
        {
            continue;
        }

        // The three-body model takes the coordination-number chain only; the
        // charge columns carry no charge response and stay zero.
        const double left[4] = {derivatives[p]->cnA, 0.0, derivatives[p]->cnB, 0.0};

        for (std::size_t q = 0; q < 3; ++q)
        {
            if (derivatives[q] == nullptr)
            {
                continue;
            }

            const double scale = p == q ? -triple.term.energy / (4.0 * c6[p] * c6[p])
                                        : triple.term.energy / (4.0 * c6[p] * c6[q]);
            const double right[4] = {derivatives[q]->cnA, 0.0, derivatives[q]->cnB, 0.0};

            for (std::size_t i = 0; i < 4; ++i)
            {
                for (std::size_t j = 0; j < 4; ++j)
                {
                    vv[positions[p][i] * variables + positions[q][j]] += scale * left[i] * right[j];
                }
            }
        }
    }
}

// The D4 analytic coordinate Hessian, charge-relaxed: the chain-rule
// decomposition over the internal variables v = (CN, q),
//
//   H = E_RR + E_Rv J + J^T E_vR + J^T E_vv J + sum_v (dE/dv) grad^2 v,
//
// with E_RR the second derivatives at fixed coefficients (two-body pairs and
// three-body triples), J = dv/dR the weight-CN and charge Jacobians, and the
// charge second-derivative sum taken through the saddle-point adjoint
// identities of the constrained charge solve.
Result<D4Result> EvaluateD4Hessian(const Geometry& geometry,
                                   const D4Parameters& parameters,
                                   std::span<const int> counts,
                                   const D4Request& request,
                                   const internal::D4HessianTerms& terms,
                                   internal::DispersionOperationCounts* operations = nullptr) {
    const std::size_t n = geometry.atoms.size();
    auto evaluation =
        EvaluateTwoBody(geometry, parameters, counts, request.totalCharge, true, true, operations);

    if (!evaluation.has_value())
    {
        return std::unexpected(evaluation.error());
    }

    if (!evaluation->eeq.cholesky)
    {
        // The kernel was not positive definite and the energy path fell back to
        // elimination; the second-order chain has no factor to work on.
        return std::unexpected(ErrorCode::kUnsupported);
    }

    D4Core core = BuildD4Core(geometry, parameters, *evaluation);
    double threeBodyEnergy = 0.0;
    std::vector<std::array<double, 3>> gradient(n, {0.0, 0.0, 0.0});

    const std::size_t dimension = 3 * n;
    std::vector<double> hessian(dimension * dimension, 0.0);

    if (n == 0)
    {
        D4Result result;
        result.charges = evaluation->charges;
        result.coordinationNumbers = evaluation->coordinationNumbers;
        result.hessian = std::move(hessian);
        return result;
    }

    for (const D4TwoBodyPair& pair : evaluation->pairs)
    {
        AddPairGradient(gradient,
                        core,
                        n,
                        pair.first,
                        pair.second,
                        core.pairFirst[pair.first * n + pair.second]);
    }

    ForEachCountedTriple(
        geometry,
        parameters,
        *evaluation,
        core,
        request.threeBody,
        [&](const D4Triple& triple) {
            AccumulateTriple(triple, n, core, threeBodyEnergy);
            AddPairGradient(
                gradient, core, n, triple.first, triple.second, triple.firstDerivatives.rab);
            AddPairGradient(
                gradient, core, n, triple.second, triple.third, triple.firstDerivatives.rbc);
            AddPairGradient(
                gradient, core, n, triple.third, triple.first, triple.firstDerivatives.rca);
        },
        operations,
        request.threeBodyCutoffBohr);

    const D4Adjoints adjoints = BuildD4Adjoints(*evaluation, core, operations);
    AddAdjointGradient(gradient, geometry, *evaluation, core, adjoints);

    const std::size_t variables = 2 * n;
    const std::array<double, kD4FrequencyPointCount> trapezium = TrapeziumWeights();
    const double chargeSecond = terms.chargeSecondDerivative ? 1.0 : 0.0;
    const double coordinationSecond = terms.coordinationCurvature ? 1.0 : 0.0;

    // A radial block: f'' u u^T + (f'/r) (I - u u^T), the second derivative of
    // a function of one distance in its two Cartesian triples.
    const auto radialBlock = [](double radial, double tangent, const std::array<double, 3>& unit) {
        std::array<std::array<double, 3>, 3> block{};

        for (std::size_t i = 0; i < 3; ++i)
        {
            for (std::size_t j = 0; j < 3; ++j)
            {
                block[i][j] = (radial - tangent) * unit[i] * unit[j] + (i == j ? tangent : 0.0);
            }
        }

        return block;
    };

    const auto addPairBlock = [&](std::size_t first,
                                  std::size_t second,
                                  const std::array<std::array<double, 3>, 3>& block) {
        for (std::size_t i = 0; i < 3; ++i)
        {
            for (std::size_t j = 0; j < 3; ++j)
            {
                const double value = block[i][j];
                hessian[(3 * first + i) * dimension + 3 * first + j] += value;
                hessian[(3 * second + i) * dimension + 3 * second + j] += value;
                hessian[(3 * first + i) * dimension + 3 * second + j] -= value;
                hessian[(3 * second + i) * dimension + 3 * first + j] -= value;
            }
        }
    };

    const auto chargeCoordinationScale = [&](std::size_t atom) {
        const double coordination = evaluation->eeq.coordination[atom];

        if (!(coordination > 1e-300))
        {
            return 0.0;
        }

        return d4tables::kEeqElementTable[geometry.atoms[atom].atomicNumber - 1].coordinationScale *
               ChargeCoordinationCutSlope(coordination) /
               (2.0 * std::sqrt(ChargeCoordinationCut(coordination)));
    };

    // E_RR: the two-body pairs at fixed C6.
    for (const D4TwoBodyPair& pair : evaluation->pairs)
    {
        const double r = core.distance[pair.first * n + pair.second];
        addPairBlock(pair.first,
                     pair.second,
                     radialBlock(core.pairSecond[pair.first * n + pair.second],
                                 core.pairFirst[pair.first * n + pair.second] / r,
                                 core.unit[pair.first * n + pair.second]));
    }

    // E_RR: the three-body triples at fixed C9.  Each triple's 3 x 3 distance
    // second-derivative matrix is mapped onto its three atoms' blocks with the
    // distance gradients and the radii's tangent projectors.
    ForEachCountedTriple(
        geometry,
        parameters,
        *evaluation,
        core,
        request.threeBody,
        [&](const D4Triple& triple) {
            const TripleDistanceSecondDerivatives second =
                TripleSecondDerivatives(triple.term, parameters);
            const double e[3] = {triple.firstDerivatives.rab,
                                 triple.firstDerivatives.rbc,
                                 triple.firstDerivatives.rca};
            const std::array<double, 3>& u1 = core.unit[triple.first * n + triple.second];
            const std::array<double, 3>& u2 = core.unit[triple.second * n + triple.third];
            const std::array<double, 3>& u3 = core.unit[triple.third * n + triple.first];
            const double r1 = core.distance[triple.first * n + triple.second];
            const double r2 = core.distance[triple.second * n + triple.third];
            const double r3 = core.distance[triple.third * n + triple.first];

            const auto accumulate = [](std::array<std::array<double, 3>, 3>& target,
                                       const std::array<double, 3>& left,
                                       const std::array<double, 3>& right,
                                       double scale) {
                for (std::size_t i = 0; i < 3; ++i)
                {
                    for (std::size_t j = 0; j < 3; ++j)
                    {
                        target[i][j] += scale * left[i] * right[j];
                    }
                }
            };

            const auto accumulateTangent = [](std::array<std::array<double, 3>, 3>& target,
                                              const std::array<double, 3>& unit,
                                              double r,
                                              double scale) {
                for (std::size_t i = 0; i < 3; ++i)
                {
                    for (std::size_t j = 0; j < 3; ++j)
                    {
                        target[i][j] += scale * ((i == j ? 1.0 / r : 0.0) - unit[i] * unit[j] / r);
                    }
                }
            };

            std::array<std::array<double, 3>, 3> blockAA{};
            std::array<std::array<double, 3>, 3> blockBB{};
            std::array<std::array<double, 3>, 3> blockCC{};
            std::array<std::array<double, 3>, 3> blockAB{};
            std::array<std::array<double, 3>, 3> blockAC{};
            std::array<std::array<double, 3>, 3> blockBC{};

            accumulate(blockAA, u1, u1, second.value[0][0]);
            accumulate(blockAA, u3, u3, second.value[2][2]);
            accumulate(blockAA, u1, u3, -second.value[0][2]);
            accumulate(blockAA, u3, u1, -second.value[0][2]);
            accumulateTangent(blockAA, u1, r1, e[0]);
            accumulateTangent(blockAA, u3, r3, e[2]);

            accumulate(blockBB, u1, u1, second.value[0][0]);
            accumulate(blockBB, u2, u2, second.value[1][1]);
            accumulate(blockBB, u1, u2, -second.value[0][1]);
            accumulate(blockBB, u2, u1, -second.value[0][1]);
            accumulateTangent(blockBB, u1, r1, e[0]);
            accumulateTangent(blockBB, u2, r2, e[1]);

            accumulate(blockCC, u2, u2, second.value[1][1]);
            accumulate(blockCC, u3, u3, second.value[2][2]);
            accumulate(blockCC, u2, u3, -second.value[1][2]);
            accumulate(blockCC, u3, u2, -second.value[1][2]);
            accumulateTangent(blockCC, u2, r2, e[1]);
            accumulateTangent(blockCC, u3, r3, e[2]);

            accumulate(blockAB, u1, u1, -second.value[0][0]);
            accumulate(blockAB, u1, u2, second.value[0][1]);
            accumulate(blockAB, u3, u2, -second.value[1][2]);
            accumulate(blockAB, u3, u1, second.value[0][2]);
            accumulateTangent(blockAB, u1, r1, -e[0]);

            accumulate(blockAC, u1, u2, -second.value[0][1]);
            accumulate(blockAC, u1, u3, second.value[0][2]);
            accumulate(blockAC, u3, u2, second.value[1][2]);
            accumulate(blockAC, u3, u3, -second.value[2][2]);
            accumulateTangent(blockAC, u3, r3, -e[2]);

            accumulate(blockBC, u1, u2, second.value[0][1]);
            accumulate(blockBC, u1, u3, -second.value[0][2]);
            accumulate(blockBC, u2, u2, -second.value[1][1]);
            accumulate(blockBC, u2, u3, second.value[1][2]);
            accumulateTangent(blockBC, u2, r2, -e[1]);

            const auto addBlock = [&](std::size_t row,
                                      std::size_t column,
                                      const std::array<std::array<double, 3>, 3>& block) {
                for (std::size_t i = 0; i < 3; ++i)
                {
                    for (std::size_t j = 0; j < 3; ++j)
                    {
                        hessian[(3 * row + i) * dimension + 3 * column + j] += block[i][j];
                    }
                }
            };

            const auto addTransposedBlock = [&](std::size_t row,
                                                std::size_t column,
                                                const std::array<std::array<double, 3>, 3>& block) {
                for (std::size_t i = 0; i < 3; ++i)
                {
                    for (std::size_t j = 0; j < 3; ++j)
                    {
                        hessian[(3 * row + i) * dimension + 3 * column + j] += block[j][i];
                    }
                }
            };

            addBlock(triple.first, triple.first, blockAA);
            addBlock(triple.second, triple.second, blockBB);
            addBlock(triple.third, triple.third, blockCC);
            addBlock(triple.first, triple.second, blockAB);
            addTransposedBlock(triple.second, triple.first, blockAB);
            addBlock(triple.first, triple.third, blockAC);
            addTransposedBlock(triple.third, triple.first, blockAC);
            addBlock(triple.second, triple.third, blockBC);
            addTransposedBlock(triple.third, triple.second, blockBC);
        },
        operations,
        request.threeBodyCutoffBohr);

    // E_Rv: d^2E/dR dv at fixed coordinates, from the pairs' mixed derivative
    // d^2E/dr dC6 and their C6 variable derivatives.
    std::vector<double> mixed(dimension * variables, 0.0);

    for (std::size_t index = 0; index < evaluation->pairs.size(); ++index)
    {
        const D4TwoBodyPair& pair = evaluation->pairs[index];
        const double mixedDerivative = core.pairMixed[pair.first * n + pair.second];

        if (mixedDerivative == 0.0)
        {
            continue;
        }

        const PairVariableDerivatives& derivatives = core.pairDerivatives[index];
        const std::array<double, 3>& unit = core.unit[pair.first * n + pair.second];
        const double scales[4] = {derivatives.cnA, derivatives.qA, derivatives.cnB, derivatives.qB};
        const std::size_t columns[4] = {pair.first, n + pair.first, pair.second, n + pair.second};

        for (std::size_t variable = 0; variable < 4; ++variable)
        {
            if (scales[variable] == 0.0)
            {
                continue;
            }

            for (std::size_t direction = 0; direction < 3; ++direction)
            {
                const double value = mixedDerivative * scales[variable] * unit[direction];
                mixed[(3 * pair.first + direction) * variables + columns[variable]] += value;
                mixed[(3 * pair.second + direction) * variables + columns[variable]] -= value;
            }
        }
    }

    // The triples' mixed derivatives: each of the triple's three pair
    // directions carries the derivative of C9 in every one of its three C6
    // coefficients, d^2E3/dr_k dC6_p = (dE3/dr_k) / (2 C6_p).
    ForEachCountedTriple(
        geometry,
        parameters,
        *evaluation,
        core,
        request.threeBody,
        [&](const D4Triple& triple) { AddTripleMixed(triple, n, variables, core, mixed); },
        operations,
        request.threeBodyCutoffBohr);

    // J: the internal variables' coordinate Jacobian.  The weight-CN rows are
    // the counting function's pair derivatives; the charge rows are the
    // constrained charge response, one solve per coordinate direction on the
    // kept factor.
    std::vector<double> jump(variables * dimension, 0.0);

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a || !(core.distance[a * n + b] > 0.0))
            {
                continue;
            }

            const double slope = WeightCoordinationDerivative(geometry.atoms[a].atomicNumber,
                                                              geometry.atoms[b].atomicNumber,
                                                              core.distance[a * n + b]);

            if (slope == 0.0)
            {
                continue;
            }

            const std::array<double, 3>& unit = core.unit[a * n + b];

            for (std::size_t direction = 0; direction < 3; ++direction)
            {
                const double value = slope * unit[direction];
                jump[a * dimension + 3 * a + direction] += value;
                jump[a * dimension + 3 * b + direction] -= value;
            }
        }
    }

    for (std::size_t c = 0; c < n; ++c)
    {
        const int elementC = geometry.atoms[c].atomicNumber;

        for (std::size_t direction = 0; direction < 3; ++direction)
        {
            std::vector<double> rhs(n, 0.0);

            for (std::size_t b = 0; b < n; ++b)
            {
                if (b == c || !(core.distance[c * n + b] > 0.0))
                {
                    continue;
                }

                const double along = core.unit[c * n + b][direction];
                const double chargeSlope = ChargeCoordinationDerivative(
                    elementC, geometry.atoms[b].atomicNumber, core.distance[c * n + b]);
                const double kernelSlope = KernelDistanceDerivative(
                    elementC, geometry.atoms[b].atomicNumber, core.distance[c * n + b]);

                rhs[c] += chargeCoordinationScale(c) * chargeSlope * along;
                rhs[b] += chargeCoordinationScale(b) * chargeSlope * along;
                rhs[c] -= kernelSlope * evaluation->charges[b] * along;
                rhs[b] -= kernelSlope * evaluation->charges[c] * along;
            }

            CholeskySolve(evaluation->eeq.factor, rhs, n, operations);

            double projection = 0.0;

            for (double value : rhs)
            {
                projection += value;
            }

            projection /= evaluation->eeq.onesNorm;

            const std::size_t column = 3 * c + direction;

            for (std::size_t a = 0; a < n; ++a)
            {
                jump[(n + a) * dimension + column] = rhs[a] - projection * evaluation->eeq.ones[a];
            }
        }
    }

    // E_vv: the internal variables' second derivatives at fixed coordinates.
    // Every pair contributes its C6 second derivatives with the energy's own
    // coefficient; every triple adds C9's cross derivatives in its three C6
    // coefficients.
    std::vector<double> vv(variables * variables, 0.0);

    for (std::size_t index = 0; index < evaluation->pairs.size(); ++index)
    {
        const D4TwoBodyPair& pair = evaluation->pairs[index];
        const double coefficient = core.coefficient[pair.first * n + pair.second];
        const PairVariableDerivatives derivatives =
            PairC6Derivatives(*evaluation, pair, trapezium, true);
        const std::size_t positions[4] = {pair.first, n + pair.first, pair.second, n + pair.second};
        const double second[4][4] = {
            {derivatives.cnAA, derivatives.cnAqA, derivatives.cnAB, derivatives.cnAqB},
            {derivatives.cnAqA, derivatives.qAqA, derivatives.qAcnB, derivatives.qAqB},
            {derivatives.cnAB, derivatives.qAcnB, derivatives.cnBB, derivatives.cnBqB},
            {derivatives.cnAqB, derivatives.qAqB, derivatives.cnBqB, derivatives.qBqB}};

        for (std::size_t i = 0; i < 4; ++i)
        {
            for (std::size_t j = 0; j < 4; ++j)
            {
                vv[positions[i] * variables + positions[j]] += coefficient * second[i][j];
            }
        }
    }

    // The three-body coefficients are the zero-charge C6: their own CN-CN
    // second derivatives enter with the triples' dE3/dC6 (no charge columns,
    // since the three-body term takes no charge response).
    for (std::size_t index = 0; index < evaluation->pairs.size(); ++index)
    {
        const D4TwoBodyPair& pair = evaluation->pairs[index];
        const double coefficient = core.threeBodyCoefficient[pair.first * n + pair.second];

        if (coefficient == 0.0)
        {
            continue;
        }

        const PairVariableDerivatives& derivatives = core.pairDerivativesThreeBody[index];
        vv[pair.first * variables + pair.first] += coefficient * derivatives.cnAA;
        vv[pair.second * variables + pair.second] += coefficient * derivatives.cnBB;
        vv[pair.first * variables + pair.second] += coefficient * derivatives.cnAB;
        vv[pair.second * variables + pair.first] += coefficient * derivatives.cnAB;
    }

    if (terms.threeBodyCoefficientCurvature)
    {
        ForEachCountedTriple(
            geometry,
            parameters,
            *evaluation,
            core,
            request.threeBody,
            [&](const D4Triple& triple) {
                AddTripleVariableSecond(triple, n, variables, core, vv);
            },
            operations,
            request.threeBodyCutoffBohr);
    }

    // E_Rv J + (E_Rv J)^T.
    std::vector<double> mixedProduct(dimension * dimension, 0.0);

    for (std::size_t i = 0; i < dimension; ++i)
    {
        for (std::size_t variable = 0; variable < variables; ++variable)
        {
            const double value = mixed[i * variables + variable];

            if (value == 0.0)
            {
                continue;
            }

            for (std::size_t j = 0; j < dimension; ++j)
            {
                mixedProduct[i * dimension + j] += value * jump[variable * dimension + j];
            }
        }
    }

    if (terms.variableCoupling)
    {
        for (std::size_t i = 0; i < dimension; ++i)
        {
            for (std::size_t j = 0; j < dimension; ++j)
            {
                hessian[i * dimension + j] +=
                    mixedProduct[i * dimension + j] + mixedProduct[j * dimension + i];
            }
        }
    }

    // J^T E_vv J.
    std::vector<double> variableProduct(variables * dimension, 0.0);

    for (std::size_t a = 0; a < variables; ++a)
    {
        for (std::size_t b = 0; b < variables; ++b)
        {
            const double value = vv[a * variables + b];

            if (value == 0.0)
            {
                continue;
            }

            for (std::size_t j = 0; j < dimension; ++j)
            {
                variableProduct[a * dimension + j] += value * jump[b * dimension + j];
            }
        }
    }

    if (terms.variableCoupling)
    {
        for (std::size_t a = 0; a < variables; ++a)
        {
            for (std::size_t i = 0; i < dimension; ++i)
            {
                const double value = jump[a * dimension + i];

                if (value == 0.0)
                {
                    continue;
                }

                for (std::size_t j = 0; j < dimension; ++j)
                {
                    hessian[i * dimension + j] += value * variableProduct[a * dimension + j];
                }
            }
        }
    }

    // The weight-CN second-derivative sum: each pair's counting-function
    // curvature, weighted by its two atoms' adjoints.
    for (std::size_t a = 0; a + 1 < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            const double weight =
                (adjoints.coordination[a] + adjoints.coordination[b]) * coordinationSecond;

            if (weight == 0.0 || !(core.distance[a * n + b] > 0.0))
            {
                continue;
            }

            const double r = core.distance[a * n + b];
            addPairBlock(
                a,
                b,
                radialBlock(
                    weight * WeightCoordinationSecondDerivative(
                                 geometry.atoms[a].atomicNumber, geometry.atoms[b].atomicNumber, r),
                    weight *
                        WeightCoordinationDerivative(
                            geometry.atoms[a].atomicNumber, geometry.atoms[b].atomicNumber, r) /
                        r,
                    core.unit[a * n + b]));
        }
    }

    // The charge right-hand side's CN curvature, weighted by
    // lambda_a kappa_a / (2 sqrt(n_a)).
    for (std::size_t a = 0; a + 1 < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            const double weight = (adjoints.projected[a] * chargeCoordinationScale(a) +
                                   adjoints.projected[b] * chargeCoordinationScale(b)) *
                                  chargeSecond;

            if (weight == 0.0 || !(core.distance[a * n + b] > 0.0))
            {
                continue;
            }

            const double r = core.distance[a * n + b];
            addPairBlock(
                a,
                b,
                radialBlock(
                    weight * ChargeCoordinationSecondDerivative(
                                 geometry.atoms[a].atomicNumber, geometry.atoms[b].atomicNumber, r),
                    weight *
                        ChargeCoordinationDerivative(
                            geometry.atoms[a].atomicNumber, geometry.atoms[b].atomicNumber, r) /
                        r,
                    core.unit[a * n + b]));
        }
    }

    // The charge right-hand side's CN gradient squared, weighted by
    // lambda_a kappa_a'' with kappa'' = -kappa / (4 n^(3/2)).
    std::vector<double> chargeCnGradient(n * dimension, 0.0);

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a || !(core.distance[a * n + b] > 0.0))
            {
                continue;
            }

            const double slope = ChargeCoordinationDerivative(geometry.atoms[a].atomicNumber,
                                                              geometry.atoms[b].atomicNumber,
                                                              core.distance[a * n + b]);

            if (slope == 0.0)
            {
                continue;
            }

            const std::array<double, 3>& unit = core.unit[a * n + b];

            for (std::size_t direction = 0; direction < 3; ++direction)
            {
                const double value = slope * unit[direction];
                chargeCnGradient[a * dimension + 3 * a + direction] += value;
                chargeCnGradient[a * dimension + 3 * b + direction] -= value;
            }
        }
    }

    for (std::size_t a = 0; a < n; ++a)
    {
        const double coordination = evaluation->eeq.coordination[a];

        if (!(coordination > 1e-300) || adjoints.projected[a] == 0.0)
        {
            continue;
        }

        const double coordinationCut = ChargeCoordinationCut(coordination);
        const double cutSlope = ChargeCoordinationCutSlope(coordination);
        const double cutCurvature = ChargeCoordinationCutCurvature(coordination);
        const double curvature =
            d4tables::kEeqElementTable[geometry.atoms[a].atomicNumber - 1].coordinationScale *
            (cutCurvature / (2.0 * std::sqrt(coordinationCut)) -
             cutSlope * cutSlope / (4.0 * coordinationCut * std::sqrt(coordinationCut)));
        const double weight = adjoints.projected[a] * curvature * chargeSecond;

        for (std::size_t i = 0; i < dimension; ++i)
        {
            const double left = chargeCnGradient[a * dimension + i];

            if (left == 0.0)
            {
                continue;
            }

            for (std::size_t j = 0; j < dimension; ++j)
            {
                hessian[i * dimension + j] += weight * left * chargeCnGradient[a * dimension + j];
            }
        }
    }

    // The kernel's second distance derivative, weighted by
    // lambda_a q_b + lambda_b q_a, enters negatively.
    for (std::size_t a = 0; a + 1 < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            const double weight = (adjoints.projected[a] * evaluation->charges[b] +
                                   adjoints.projected[b] * evaluation->charges[a]) *
                                  chargeSecond;

            if (weight == 0.0 || !(core.distance[a * n + b] > 0.0))
            {
                continue;
            }

            const double r = core.distance[a * n + b];
            addPairBlock(
                a,
                b,
                radialBlock(-weight * KernelDistanceSecondDerivative(geometry.atoms[a].atomicNumber,
                                                                     geometry.atoms[b].atomicNumber,
                                                                     r),
                            -weight *
                                KernelDistanceDerivative(geometry.atoms[a].atomicNumber,
                                                         geometry.atoms[b].atomicNumber,
                                                         r) /
                                r,
                            core.unit[a * n + b]));
        }
    }

    // The kernel derivative's own response: -(A_x lambda) q_y - (A_y lambda) q_x.
    std::vector<double> kernelAdjoint(dimension * n, 0.0);

    for (std::size_t a = 0; a + 1 < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            if (!(core.distance[a * n + b] > 0.0))
            {
                continue;
            }

            const double slope = KernelDistanceDerivative(geometry.atoms[a].atomicNumber,
                                                          geometry.atoms[b].atomicNumber,
                                                          core.distance[a * n + b]);

            if (slope == 0.0)
            {
                continue;
            }

            const std::array<double, 3>& unit = core.unit[a * n + b];

            for (std::size_t direction = 0; direction < 3; ++direction)
            {
                const double value = slope * unit[direction];
                kernelAdjoint[(3 * a + direction) * n + a] += value * adjoints.projected[b];
                kernelAdjoint[(3 * a + direction) * n + b] += value * adjoints.projected[a];
                kernelAdjoint[(3 * b + direction) * n + a] -= value * adjoints.projected[b];
                kernelAdjoint[(3 * b + direction) * n + b] -= value * adjoints.projected[a];
            }
        }
    }

    std::vector<double> kernelProduct(dimension * dimension, 0.0);

    for (std::size_t i = 0; i < dimension; ++i)
    {
        for (std::size_t p = 0; p < n; ++p)
        {
            const double value = kernelAdjoint[i * n + p];

            if (value == 0.0)
            {
                continue;
            }

            for (std::size_t j = 0; j < dimension; ++j)
            {
                kernelProduct[i * dimension + j] += value * jump[(n + p) * dimension + j];
            }
        }
    }

    for (std::size_t i = 0; i < dimension; ++i)
    {
        for (std::size_t j = 0; j < dimension; ++j)
        {
            hessian[i * dimension + j] -= chargeSecond * (kernelProduct[i * dimension + j] +
                                                          kernelProduct[j * dimension + i]);
        }
    }

    D4Result result;
    result.twoBodyEnergy = core.twoBodyEnergy;
    result.threeBodyEnergy = threeBodyEnergy;
    result.energy = result.twoBodyEnergy + result.threeBodyEnergy;
    result.charges = evaluation->charges;
    result.coordinationNumbers = evaluation->coordinationNumbers;
    result.gradient = std::move(gradient);
    result.hessian = std::move(hessian);
    return result;
}

} // namespace

namespace internal {

D4CountedScale CountD4Scale(const Geometry& geometry, int derivativeOrder) {
    const std::size_t n = geometry.atoms.size();
    D4CountedScale scale;
    scale.atoms = n;

    if (n == 0)
    {
        return scale;
    }

    std::vector<double> distance(n * n, 0.0);

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            distance[a * n + b] = r;
            distance[b * n + a] = r;
        }
    }

    scale.pairs = n * (n - 1) / 2;

    for (std::size_t a = 0; a + 2 < n; ++a)
    {
        for (std::size_t b = a + 1; b + 1 < n; ++b)
        {
            for (std::size_t c = b + 1; c < n; ++c)
            {
                if (distance[a * n + b] < kThreeBodyCutoffBohr &&
                    distance[b * n + c] < kThreeBodyCutoffBohr &&
                    distance[c * n + a] < kThreeBodyCutoffBohr)
                {
                    ++scale.countedTriples;
                }
            }
        }
    }

    scale.chargeSystemRows = n + 1;
    scale.factorisations = 1;
    scale.triangularSolves = derivativeOrder >= 2 ? 1 + 3 * n : 1;
    scale.factorMultiplies = (n + 1) * (n + 1) * (n + 1) / 3;
    scale.coreBytes = 9 * n * n * sizeof(double) + scale.pairs * sizeof(PairVariableDerivatives);
    scale.tripleScratchBytes = 2 * n * n * sizeof(double);
    scale.resultBytes = (derivativeOrder >= 2 ? 9 * n * n : 3 * n) * sizeof(double);
    scale.peakBytes = scale.coreBytes + scale.tripleScratchBytes + scale.resultBytes;

    return scale;
}

D4TripleStream CountD4TripleStream(const Geometry& geometry,
                                   const D4Parameters& parameters,
                                   double totalCharge) {
    D4TripleStream stream;

    if (geometry.atoms.size() < 3)
    {
        return stream;
    }

    // The same two-body evaluation and core the Hessian path builds; the
    // consumer ignores the records, so the counters observe the stream alone.
    const auto evaluation =
        EvaluateTwoBody(geometry, parameters, GaussianCounts(), totalCharge, true, true);

    if (!evaluation.has_value())
    {
        return stream;
    }

    D4Core core = BuildD4Core(geometry, parameters, *evaluation);
    ForEachCountedTriple(geometry, parameters, *evaluation, core, true, [](const D4Triple&) {});
    stream.passes = core.triplePasses;
    stream.peakLiveRecords = core.triplePeakLive;

    return stream;
}

Result<D4Result> D4HessianWithTerms(const Geometry& geometry,
                                    const D4Parameters& parameters,
                                    const D4Request& request,
                                    const D4HessianTerms& terms) {
    if (request.derivativeOrder != 2)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    return EvaluateD4Hessian(geometry, parameters, GaussianCounts(), request, terms);
}

} // namespace internal

Result<D4Parameters> D4Preset(std::string_view name) {
    for (const Preset& preset : kPresets)
    {
        if (name == preset.name)
        {
            return preset.parameters;
        }
    }

    return std::unexpected(ErrorCode::kInvalidArgument);
}

bool D4CoversElement(int atomicNumber) {
    return atomicNumber >= 1 && atomicNumber <= kD4MaxAtomicNumber;
}

Result<D4EeqElement> D4EeqParameters(int atomicNumber) {
    if (atomicNumber < 1 || atomicNumber > kD4MaxParameterAtomicNumber)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    const d4tables::EeqElement& element = d4tables::kEeqElementTable[atomicNumber - 1];
    return D4EeqElement{
        element.electronegativity, element.hardness, element.coordinationScale, element.radius};
}

Result<double> D4CovalentRadius(int atomicNumber) {
    if (atomicNumber < 1 || atomicNumber > kD4MaxParameterAtomicNumber)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    return d4tables::kCnElementTable[atomicNumber - 1].covalentRadiusD3;
}

Result<double> D4PaulingElectronegativity(int atomicNumber) {
    if (atomicNumber < 1 || atomicNumber > kD4MaxParameterAtomicNumber)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    return d4tables::kCnElementTable[atomicNumber - 1].paulingElectronegativity;
}

Result<std::vector<double>> D4CoordinationNumbers(const Geometry& geometry) {
    for (const Atom& atom : geometry.atoms)
    {
        if (atom.atomicNumber < 1 || atom.atomicNumber > kD4MaxParameterAtomicNumber)
        {
            return std::unexpected(ErrorCode::kUnsupported);
        }
    }

    const std::size_t n = geometry.atoms.size();
    std::vector<double> cn(n, 0.0);

    for (std::size_t a = 0; a < n; ++a)
    {
        const d4tables::CnElement& elementA = ElementOf(geometry, a);

        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a)
            {
                continue;
            }

            const Atom& atomB = geometry.atoms[b];
            const d4tables::CnElement& elementB = ElementOf(geometry, b);

            const double dx = geometry.atoms[a].position[0] - atomB.position[0];
            const double dy = geometry.atoms[a].position[1] - atomB.position[1];
            const double dz = geometry.atoms[a].position[2] - atomB.position[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);

            if (r <= 0.0)
            {
                continue;
            }

            const double radii = elementA.covalentRadiusD3 + elementB.covalentRadiusD3;
            const double pair = ElectronegativityFactor(elementA.paulingElectronegativity,
                                                        elementB.paulingElectronegativity);

            cn[a] += 0.5 * pair * (1.0 + std::erf(-kCnSteepness * (r / radii - 1.0)));
        }
    }

    return cn;
}

Result<std::vector<double>> D4PartialCharges(const Geometry& geometry, double totalCharge) {
    for (const Atom& atom : geometry.atoms)
    {
        if (atom.atomicNumber < 1 || atom.atomicNumber > kD4MaxParameterAtomicNumber)
        {
            return std::unexpected(ErrorCode::kUnsupported);
        }
    }

    if (geometry.atoms.empty())
    {
        return std::vector<double>{};
    }

    std::vector<double> charges = EeqCharges(geometry, totalCharge);

    if (charges.empty())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    return charges;
}

Result<double> D4ChemicalHardness(int atomicNumber) {
    if (atomicNumber < 1 || atomicNumber > kD4MaxParameterAtomicNumber)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    return d4tables::kHardnessTable[atomicNumber - 1];
}

Result<double> D4ChargeScaling(int atomicNumber,
                               double effectiveNuclearCharge,
                               double referenceEffectiveNuclearCharge) {
    if (atomicNumber < 1 || atomicNumber > kD4MaxParameterAtomicNumber)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    if (!(effectiveNuclearCharge > 0.0) || !(referenceEffectiveNuclearCharge > 0.0))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    const double hardness = d4tables::kHardnessTable[atomicNumber - 1];
    const double steepness = kChargeScalingSteepness * hardness;
    const double ratio = referenceEffectiveNuclearCharge / effectiveNuclearCharge;

    return std::exp(kChargeScalingBeta * (1.0 - std::exp(steepness * (1.0 - ratio))));
}

Result<double> D4EffectiveNuclearCharge(int atomicNumber, double partialCharge) {
    if (atomicNumber < 1 || atomicNumber > kD4MaxParameterAtomicNumber)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    return atomicNumber - CoreElectronsOf(atomicNumber) + partialCharge;
}

std::span<const double> D4FrequencyGrid() {
    return d4tables::kFrequencyGrid;
}

Result<double> D4CasimirPolderC6(std::span<const double> alphaA, std::span<const double> alphaB) {
    if (alphaA.size() != d4tables::kFrequencies || alphaB.size() != d4tables::kFrequencies)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    // Trapezium rule over the model's frequency grid.
    double integral = 0.0;

    for (std::size_t j = 0; j + 1 < d4tables::kFrequencies; ++j)
    {
        const double width = d4tables::kFrequencyGrid[j + 1] - d4tables::kFrequencyGrid[j];
        integral += width * (alphaA[j + 1] * alphaB[j + 1] + alphaA[j] * alphaB[j]);
    }

    return (3.0 / (2.0 * std::numbers::pi)) * integral;
}

Result<std::vector<double>> D4ReferenceWeights(double coordinationNumber,
                                               std::span<const double> referenceCoordinationNumbers,
                                               std::span<const int> gaussianCounts) {
    const auto weighting = ReferenceWeightsWithDerivatives(
        coordinationNumber, referenceCoordinationNumbers, gaussianCounts);

    if (!weighting.has_value())
    {
        return std::unexpected(weighting.error());
    }

    return weighting->weights;
}

static_assert(kD4ReferenceStateCount == std::size(d4tables::kElementReference),
              "the published reference count and the table disagree");

Result<double> D4TwoBodyEnergy(const Geometry& geometry, const D4Parameters& parameters) {
    auto evaluation = EvaluateTwoBody(geometry, parameters, GaussianCounts(), 0.0, false, false);

    if (!evaluation.has_value())
    {
        return std::unexpected(evaluation.error());
    }

    return evaluation->energy;
}

Result<double> D4TwoBodyEnergy(const Geometry& geometry,
                               const D4Parameters& parameters,
                               std::span<const int> gaussianCounts) {
    auto evaluation = EvaluateTwoBody(geometry, parameters, gaussianCounts, 0.0, false, false);

    if (!evaluation.has_value())
    {
        return std::unexpected(evaluation.error());
    }

    return evaluation->energy;
}

Result<std::vector<D4TwoBodyPair>> D4TwoBodyPairs(const Geometry& geometry,
                                                  const D4Parameters& parameters) {
    return D4TwoBodyPairs(geometry, parameters, GaussianCounts());
}

Result<std::vector<D4TwoBodyPair>> D4TwoBodyPairs(const Geometry& geometry,
                                                  const D4Parameters& parameters,
                                                  std::span<const int> gaussianCounts) {
    auto evaluation = EvaluateTwoBody(geometry, parameters, gaussianCounts, 0.0, false, false);

    if (!evaluation.has_value())
    {
        return std::unexpected(evaluation.error());
    }

    return std::move(evaluation->pairs);
}

Result<D4Result> D4EvaluateWithCounts(const Geometry& geometry,
                                      const D4Parameters& parameters,
                                      const D4Request& request,
                                      internal::DispersionOperationCounts* operations) {
    if (request.derivativeOrder < 0 || request.derivativeOrder > 2)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    if (request.threeBody && !(request.threeBodyCutoffBohr > 0.0))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    if (const Result<void> positions = internal::ValidatePositions(geometry); !positions)
    {
        return std::unexpected(positions.error());
    }

    if (request.derivativeOrder == 1)
    {
        return EvaluateD4Gradient(geometry, parameters, GaussianCounts(), request, operations);
    }

    if (request.derivativeOrder == 2)
    {
        return EvaluateD4Hessian(geometry,
                                 parameters,
                                 GaussianCounts(),
                                 request,
                                 internal::D4HessianTerms{},
                                 operations);
    }

    auto evaluation = EvaluateTwoBody(
        geometry, parameters, GaussianCounts(), request.totalCharge, false, false, operations);

    if (!evaluation.has_value())
    {
        return std::unexpected(evaluation.error());
    }

    D4Result result;
    result.twoBodyEnergy = evaluation->energy;
    result.threeBodyEnergy = request.threeBody ? ThreeBodyEnergy(geometry,
                                                                 parameters,
                                                                 evaluation->pairs,
                                                                 evaluation->threeBodyC6,
                                                                 operations,
                                                                 request.threeBodyCutoffBohr)
                                               : 0.0;
    result.energy = result.twoBodyEnergy + result.threeBodyEnergy;
    result.charges = std::move(evaluation->charges);
    result.coordinationNumbers = std::move(evaluation->coordinationNumbers);
    return result;
}

Result<D4Result> D4Evaluate(const Geometry& geometry,
                            const D4Parameters& parameters,
                            const D4Request& request) {
    return D4EvaluateWithCounts(geometry, parameters, request, nullptr);
}

Result<D4Result> internal::D4EvaluateCounted(const Geometry& geometry,
                                             const D4Parameters& parameters,
                                             const D4Request& request,
                                             internal::DispersionOperationCounts& counts) {
    return D4EvaluateWithCounts(geometry, parameters, request, &counts);
}

Result<DispersionModel> DispersionModelFromKey(
    std::string_view key) { // The two corrections this library ships.  D3 is the zero-damping
    // scheme of GrimmeD3; D4 is the default model of D4Preset.  They are
    // named rather than numbered so that a caller's configuration file
    // reads the way the literature reads.
    if (key == "d3")
    {
        return DispersionModel::kD3;
    }

    if (key == "d4")
    {
        return DispersionModel::kD4;
    }

    return std::unexpected(ErrorCode::kInvalidArgument);
}

} // namespace excgrid
