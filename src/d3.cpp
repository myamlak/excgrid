#include "d3_tables.inc"
#include "excgrid/dispersion.hpp"
#include "excgrid/internal/dispersion_counts.hpp"
#include "geometry_validation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string_view>
#include <type_traits>
#include <variant>

namespace excgrid {

namespace {

constexpr double k1 = 16.0; // The counting-function steepness.
constexpr double k3 = -4.0; // The C6-interpolation exponent (k3 = 4, with
                            // the paper's negative sign folded in).
constexpr double kDistanceThreshold = 2000.0; // Pair R^2 cutoff, Bohr^2.

// The pair cut-off radius r0(ab), Bohr: kR0Angstrom is flat-indexed
// j(j-1)/2 + i-1 with i <= j and no padding entry; it is Angstrom, so divide.
double R0Pair(std::size_t a, std::size_t b) {
    const std::size_t i = a <= b ? a : b;
    const std::size_t j = a <= b ? b : a;
    const std::size_t index = j * (j - 1) / 2 + (i - 1);

    return d3tables::kR0Angstrom[index] / d3tables::kAngstromPerBohr;
}

// The CN-interpolated C6 of one element pair and its first and second
// derivatives with respect to the two coordination numbers:
// L_ij = exp(k3 [(cn_i - CN_a)^2 + (cn_j - CN_b)^2]) over the pair's reference
// states. The exponents are shifted by the largest one, so the largest term is
// 1 and neither the sum nor its square can underflow or overflow. The shift
// cancels in the ratio and in every derivative.
struct C6Pair {
    double c6 = 0.0;
    double dC6dCnA = 0.0;
    double dC6dCnB = 0.0;
    double d2C6dCnAA = 0.0;
    double d2C6dCnBB = 0.0;
    double d2C6dCnAB = 0.0;
};

C6Pair C6Of(std::size_t a, std::size_t b, double cnA, double cnB) {
    const int countA = d3tables::kRefCount[a];
    const int countB = d3tables::kRefCount[b];
    const int base = d3tables::kC6OffsetFlat[a * (d3tables::kMaxElement + 1) + b];

    C6Pair result;

    if (countA == 1 && countB == 1 && d3tables::kC6[base] > 0.0)
    {
        result.c6 = d3tables::kC6[base];
        return result;
    }

    double largest = -std::numeric_limits<double>::infinity();

    for (int i = 0; i < countA; ++i)
    {
        for (int j = 0; j < countB; ++j)
        {
            if (!(d3tables::kC6[base + i * countB + j] > 0.0))
            {
                continue;
            }

            const double da = d3tables::kRefCnFlat[a * d3tables::kMaxRef + i] - cnA;
            const double db = d3tables::kRefCnFlat[b * d3tables::kMaxRef + j] - cnB;
            largest = std::max(largest, k3 * (da * da + db * db));
        }
    }

    if (!std::isfinite(largest))
    {
        return result;
    }

    double sum = 0.0;
    double cSum = 0.0;
    double dSumA = 0.0;
    double dSumB = 0.0;
    double cDSumA = 0.0;
    double cDSumB = 0.0;
    double d2SumAA = 0.0;
    double d2SumBB = 0.0;
    double d2SumAB = 0.0;
    double cD2SumAA = 0.0;
    double cD2SumBB = 0.0;
    double cD2SumAB = 0.0;

    for (int i = 0; i < countA; ++i)
    {
        for (int j = 0; j < countB; ++j)
        {
            const double c6 = d3tables::kC6[base + i * countB + j];

            if (c6 <= 0.0)
            {
                continue;
            }

            const double cnI = d3tables::kRefCnFlat[a * d3tables::kMaxRef + i];
            const double cnJ = d3tables::kRefCnFlat[b * d3tables::kMaxRef + j];
            const double da = cnI - cnA;
            const double db = cnJ - cnB;
            const double dist = da * da + db * db;
            const double l = std::exp(k3 * dist - largest);
            // dL/dCN_a = L * (-2 k3 (cn_i - CN_a)); likewise for b.
            const double dlDa = l * (-2.0 * k3 * da);
            const double dlDb = l * (-2.0 * k3 * db);
            // d2L/dCN_a^2 = L (4 k3^2 da^2 + 2 k3); d2L/dCN_a dCN_b = L 4 k3^2 da db.
            const double d2lAA = l * (4.0 * k3 * k3 * da * da + 2.0 * k3);
            const double d2lBB = l * (4.0 * k3 * k3 * db * db + 2.0 * k3);
            const double d2lAB = l * (4.0 * k3 * k3 * da * db);

            sum += l;
            cSum += l * c6;
            dSumA += dlDa;
            dSumB += dlDb;
            cDSumA += dlDa * c6;
            cDSumB += dlDb * c6;
            d2SumAA += d2lAA;
            d2SumBB += d2lBB;
            d2SumAB += d2lAB;
            cD2SumAA += d2lAA * c6;
            cD2SumBB += d2lBB * c6;
            cD2SumAB += d2lAB * c6;
        }
    }

    if (!(sum > 0.0))
    {
        return result;
    }

    const double sumSquared = sum * sum;
    result.c6 = cSum / sum;
    result.dC6dCnA = (cDSumA * sum - cSum * dSumA) / sumSquared;
    result.dC6dCnB = (cDSumB * sum - cSum * dSumB) / sumSquared;
    result.d2C6dCnAA =
        (cD2SumAA * sum - cSum * d2SumAA) / sumSquared - 2.0 * result.dC6dCnA * dSumA / sum;
    result.d2C6dCnBB =
        (cD2SumBB * sum - cSum * d2SumBB) / sumSquared - 2.0 * result.dC6dCnB * dSumB / sum;
    result.d2C6dCnAB =
        (cD2SumAB * sum + cDSumA * dSumB - cDSumB * dSumA - cSum * d2SumAB) / sumSquared -
        2.0 * result.dC6dCnA * dSumB / sum;
    return result;
}

// CN_a = sum_b 1 / (1 + exp(-k1 (R_cov(ab) / r_ab - 1))), with its pair derivatives.
struct Coordination {
    std::vector<double> cn; // Per atom.
    std::vector<std::vector<double>> dCnDr; // [a][b] = dCN_a / d r_ab.
    std::vector<std::vector<double>> d2CnDr2; // [a][b] = d^2 CN_a / d r_ab^2.
};

Coordination CoordinationNumbers(const Geometry& geometry, double r2Cutoff = kDistanceThreshold) {
    const std::size_t n = geometry.atoms.size();

    Coordination result;
    result.cn.assign(n, 0.0);
    result.dCnDr.assign(n, std::vector<double>(n, 0.0));
    result.d2CnDr2.assign(n, std::vector<double>(n, 0.0));

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a)
            {
                continue;
            }

            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r2 = dx * dx + dy * dy + dz * dz;

            if (r2 > r2Cutoff)
            {
                continue;
            }

            const double r = std::sqrt(r2);
            // The covalent distance is rcov(i) + rcov(j), not half of it; both radii
            // are k2-scaled and already in Bohr.
            const double cov = d3tables::kRcov[geometry.atoms[a].atomicNumber] +
                               d3tables::kRcov[geometry.atoms[b].atomicNumber];
            const double h = std::exp(-k1 * (cov / r - 1.0));
            const double g = 1.0 / (1.0 + h);
            const double s = k1 * cov;

            result.cn[a] += g;
            // dg/dr = -s g^2 h / r^2.
            result.dCnDr[a][b] = -s * g * g * h / r2;
            // d^2 g/dr^2 = (s g^2 h / r^3) [2 - (s/r)(1 - 2 g h)].
            result.d2CnDr2[a][b] =
                (s * g * g * h / (r2 * r)) * (2.0 - (s / r) * (1.0 - 2.0 * g * h));
        }
    }

    return result;
}

Result<D3Result> Evaluate(const Geometry& geometry,
                          const LegacyD3Parameters& p,
                          D3Damping damping,
                          internal::DispersionOperationCounts* operations = nullptr,
                          double r2Cutoff = kDistanceThreshold) {
    if (!D3DampingMatches(p, damping))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    if (!(r2Cutoff > 0.0))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    if (const Result<void> positions = internal::ValidatePositions(geometry); !positions)
    {
        return std::unexpected(positions.error());
    }

    const std::size_t n = geometry.atoms.size();

    for (const Atom& atom : geometry.atoms)
    {
        if (atom.atomicNumber < 1 ||
            static_cast<std::size_t>(atom.atomicNumber) > d3tables::kMaxElement)
        {
            return std::unexpected(ErrorCode::kUnsupported);
        }
    }

    const Coordination coord = CoordinationNumbers(geometry, r2Cutoff);

    D3Result result;
    result.gradient.assign(n, {0.0, 0.0, 0.0});

    std::vector<double> dEdCn(n, 0.0);

    double energy = 0.0;

    for (std::size_t a = 0; a + 1 < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            if (operations != nullptr)
            {
                operations->pairCandidates += 1;
            }

            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r2 = dx * dx + dy * dy + dz * dz;

            if (r2 > r2Cutoff)
            {
                if (operations != nullptr)
                {
                    operations->pairCutoffRejects += 1;
                }

                continue;
            }

            const std::size_t za = geometry.atoms[a].atomicNumber;
            const std::size_t zb = geometry.atoms[b].atomicNumber;
            const double r = std::sqrt(r2);
            const double r6 = r2 * r2 * r2;
            const double r8 = r6 * r2;

            // The damping function of the selected form, as dampN = r^N times
            // the damping factor over r^N, and its distance derivative:
            //   zero: dampN = 1 / (1 + 6 (rsN r0 / r)^alphaN);
            //   Becke-Johnson: dampN = r^N / (r^N + f^N), f = a1 R0 + a2, and
            //   R0 = sqrt(C8/C6) = sqrt(3 Q_a Q_b) is geometry-free.
            double damp6 = 0.0;
            double damp8 = 0.0;
            double dDamp6dr = 0.0;
            double dDamp8dr = 0.0;

            if (damping == D3Damping::kZero)
            {
                const double r0 = R0Pair(za, zb);
                const double u6 = p.rs6 * r0 / r;
                const double u8 = p.rs8 * r0 / r;
                damp6 = 1.0 / (1.0 + 6.0 * std::pow(u6, p.alpha6));
                damp8 = 1.0 / (1.0 + 6.0 * std::pow(u8, p.alpha8));
                dDamp6dr =
                    6.0 * p.alpha6 * std::pow(u6, p.alpha6 - 1.0) * p.rs6 * r0 * damp6 * damp6 / r2;
                dDamp8dr =
                    6.0 * p.alpha8 * std::pow(u8, p.alpha8 - 1.0) * p.rs8 * r0 * damp8 * damp8 / r2;
            } else
            {
                const double f =
                    p.a1 * std::sqrt(3.0 * d3tables::kR2R4[za] * d3tables::kR2R4[zb]) + p.a2;
                const double f6 = std::pow(f, 6.0);
                const double f8 = f6 * f * f;
                const double denominator6 = r6 + f6;
                const double denominator8 = r8 + f8;
                damp6 = r6 / denominator6;
                damp8 = r8 / denominator8;
                dDamp6dr = 6.0 * f6 * (r6 / r) / (denominator6 * denominator6);
                dDamp8dr = 8.0 * f8 * (r8 / r) / (denominator8 * denominator8);
            }

            const C6Pair c6 = C6Of(za, zb, coord.cn[a], coord.cn[b]);
            const double c8 = 3.0 * c6.c6 * d3tables::kR2R4[za] * d3tables::kR2R4[zb];

            // The positive pair terms; the energy is their negative sum.
            const double energy6 = p.s6 * c6.c6 * damp6 / r6;
            const double energy8 = p.s8 * c8 * damp8 / r8;

            energy -= energy6 + energy8;

            if (operations != nullptr)
            {
                operations->pairTermsAccumulated += 1;
                operations->d3C6PairAccumulations += 1;
                operations->d3C8PairAccumulations += 1;
            }

            // d energyN / dr = sN cN (dampN' r^-N - N dampN r^-(N+1)).
            const double dE6dr = p.s6 * c6.c6 * (dDamp6dr / r6 - 6.0 * damp6 / (r6 * r));
            const double dE8dr = p.s8 * c8 * (dDamp8dr / r8 - 8.0 * damp8 / (r8 * r));

            // dE/dR_a -= dE/dr * u_ab along the a-b axis; dE/dr > 0 here.
            const double gScalar = dE6dr + dE8dr;

            for (int k = 0; k < 3; ++k)
            {
                const double unit =
                    (geometry.atoms[a].position[k] - geometry.atoms[b].position[k]) / r;
                result.gradient[a][k] -= gScalar * unit;
                result.gradient[b][k] += gScalar * unit;
            }

            // The CN chain: d energyN / d CN = sN dampN r^-N * (d cN / d CN).
            const double r2r4 = d3tables::kR2R4[za] * d3tables::kR2R4[zb];
            const double dE6dCnA = p.s6 * c6.dC6dCnA * damp6 / r6;
            const double dE6dCnB = p.s6 * c6.dC6dCnB * damp6 / r6;
            const double dE8dCnA = p.s8 * 3.0 * r2r4 * c6.dC6dCnA * damp8 / r8;
            const double dE8dCnB = p.s8 * 3.0 * r2r4 * c6.dC6dCnB * damp8 / r8;

            // dE/dCN = -(d energy6/dCN + d energy8/dCN).
            dEdCn[a] -= dE6dCnA + dE8dCnA;
            dEdCn[b] -= dE6dCnB + dE8dCnB;
        }
    }

    // dE/dR picks up dE/dCN_a * dCN_a/dr_ab along every a-b direction.
    for (std::size_t a = 0; a < n; ++a)
    {
        if (dEdCn[a] == 0.0)
        {
            continue;
        }

        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a)
            {
                continue;
            }

            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double slope = coord.dCnDr[a][b]; // dCN_a / d r_ab.

            if (slope == 0.0)
            {
                continue;
            }

            for (int k = 0; k < 3; ++k)
            {
                const double unit =
                    (geometry.atoms[a].position[k] - geometry.atoms[b].position[k]) / r;
                result.gradient[a][k] += dEdCn[a] * slope * unit;
                result.gradient[b][k] -= dEdCn[a] * slope * unit;
            }
        }
    }

    result.energy = energy;
    return result;
}

// The D3 Hessian: the exact second derivative of the energy above, with the
// internal variables v = CN.  The blocks are
//   E_RR  the pair second derivative at fixed C6,
//   E_Rv  d^2E/dR dCN,  E_vv  d^2E/dCN dCN,
//   the CN gradient J = dCN/dR, the CN second derivative sum, and the two
//   matrix products.
Result<D3Result> EvaluateHessian(const Geometry& geometry,
                                 const LegacyD3Parameters& p,
                                 D3Damping damping,
                                 internal::DispersionOperationCounts* operations = nullptr,
                                 double r2Cutoff = kDistanceThreshold) {
    Result<D3Result> base = Evaluate(geometry, p, damping, operations, r2Cutoff);

    if (!base)
    {
        return base;
    }

    const std::size_t n = geometry.atoms.size();
    const std::size_t dim = 3 * n;
    std::vector<double> hessian(dim * dim, 0.0);

    if (n == 0)
    {
        base->hessian = std::move(hessian);
        return base;
    }

    const Coordination coord = CoordinationNumbers(geometry, r2Cutoff);

    std::vector<double> jump(n * dim, 0.0); // J[a][3b+k] = dCN_a/dR_bk
    std::vector<double> mixed(dim * n, 0.0); // E_Rv
    std::vector<double> cnCn(n * n, 0.0); // E_vv
    std::vector<double> dEdCn(n, 0.0);

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a)
            {
                continue;
            }

            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r2 = dx * dx + dy * dy + dz * dz;

            if (r2 > r2Cutoff)
            {
                continue;
            }

            const double r = std::sqrt(r2);
            const double slope = coord.dCnDr[a][b];

            if (slope == 0.0)
            {
                continue;
            }

            for (int k = 0; k < 3; ++k)
            {
                const double unit =
                    (geometry.atoms[a].position[k] - geometry.atoms[b].position[k]) / r;
                jump[a * dim + 3 * b + k] -= slope * unit;
                jump[a * dim + 3 * a + k] += slope * unit;
            }
        }
    }

    for (std::size_t a = 0; a + 1 < n; ++a)
    {
        for (std::size_t b = a + 1; b < n; ++b)
        {
            if (operations != nullptr)
            {
                operations->pairCandidates += 1;
            }

            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r2 = dx * dx + dy * dy + dz * dz;

            if (r2 > r2Cutoff)
            {
                if (operations != nullptr)
                {
                    operations->pairCutoffRejects += 1;
                }

                continue;
            }

            if (operations != nullptr)
            {
                // The Hessian's pair pass accumulates its own second-derivative
                // terms for every admitted pair, so the staged passes count as
                // accumulated terms exactly as D4's staged triple passes do.
                operations->pairTermsAccumulated += 1;
            }

            const std::size_t za = geometry.atoms[a].atomicNumber;
            const std::size_t zb = geometry.atoms[b].atomicNumber;
            const double r = std::sqrt(r2);
            const double r6 = r2 * r2 * r2;
            const double r8 = r6 * r2;

            double damp6 = 0.0;
            double damp8 = 0.0;
            double dDamp6dr = 0.0;
            double dDamp8dr = 0.0;
            double d2Damp6dr2 = 0.0;
            double d2Damp8dr2 = 0.0;

            if (damping == D3Damping::kZero)
            {
                const double r0 = R0Pair(za, zb);
                const double u6 = p.rs6 * r0 / r;
                const double u8 = p.rs8 * r0 / r;
                damp6 = 1.0 / (1.0 + 6.0 * std::pow(u6, p.alpha6));
                damp8 = 1.0 / (1.0 + 6.0 * std::pow(u8, p.alpha8));
                dDamp6dr =
                    6.0 * p.alpha6 * std::pow(u6, p.alpha6 - 1.0) * p.rs6 * r0 * damp6 * damp6 / r2;
                dDamp8dr =
                    6.0 * p.alpha8 * std::pow(u8, p.alpha8 - 1.0) * p.rs8 * r0 * damp8 * damp8 / r2;

                const double power6 = std::pow(u6, p.alpha6);
                const double power8 = std::pow(u8, p.alpha8);
                d2Damp6dr2 = 6.0 * p.alpha6 * power6 * damp6 * damp6 / r2 *
                             (12.0 * p.alpha6 * power6 * damp6 - p.alpha6 - 1.0);
                d2Damp8dr2 = 6.0 * p.alpha8 * power8 * damp8 * damp8 / r2 *
                             (12.0 * p.alpha8 * power8 * damp8 - p.alpha8 - 1.0);
            } else
            {
                const double f =
                    p.a1 * std::sqrt(3.0 * d3tables::kR2R4[za] * d3tables::kR2R4[zb]) + p.a2;
                const double f6 = std::pow(f, 6.0);
                const double f8 = f6 * f * f;
                const double denominator6 = r6 + f6;
                const double denominator8 = r8 + f8;
                damp6 = r6 / denominator6;
                damp8 = r8 / denominator8;
                dDamp6dr = 6.0 * f6 * (r6 / r) / (denominator6 * denominator6);
                dDamp8dr = 8.0 * f8 * (r8 / r) / (denominator8 * denominator8);
                d2Damp6dr2 = 6.0 * f6 * (r6 / r2) * (5.0 * f6 - 7.0 * r6) /
                             (denominator6 * denominator6 * denominator6);
                d2Damp8dr2 = 8.0 * f8 * (r8 / r2) * (7.0 * f8 - 9.0 * r8) /
                             (denominator8 * denominator8 * denominator8);
            }

            const C6Pair c6 = C6Of(za, zb, coord.cn[a], coord.cn[b]);
            const double r2r4 = d3tables::kR2R4[za] * d3tables::kR2R4[zb];
            const double c8 = 3.0 * c6.c6 * r2r4;

            // The pair's f' = dE/dr and f'' = d^2E/dr^2 at fixed C6.
            const double gScalar = p.s6 * c6.c6 * (dDamp6dr / r6 - 6.0 * damp6 / (r6 * r)) +
                                   p.s8 * c8 * (dDamp8dr / r8 - 8.0 * damp8 / (r8 * r));
            const double dGScalar =
                p.s6 * c6.c6 *
                    (d2Damp6dr2 / r6 - 12.0 * dDamp6dr / (r6 * r) + 42.0 * damp6 / (r6 * r2)) +
                p.s8 * c8 *
                    (d2Damp8dr2 / r8 - 16.0 * dDamp8dr / (r8 * r) + 72.0 * damp8 / (r8 * r2));
            const double derivative = -gScalar;
            const double secondDerivative = -dGScalar;

            const std::array<double, 3> unitRow{
                (geometry.atoms[a].position[0] - geometry.atoms[b].position[0]) / r,
                (geometry.atoms[a].position[1] - geometry.atoms[b].position[1]) / r,
                (geometry.atoms[a].position[2] - geometry.atoms[b].position[2]) / r};
            std::array<std::array<double, 3>, 3> block{};

            for (int i = 0; i < 3; ++i)
            {
                for (int j = 0; j < 3; ++j)
                {
                    block[i][j] = secondDerivative * unitRow[i] * unitRow[j] +
                                  (i == j ? derivative / r : 0.0) -
                                  (derivative / r) * unitRow[i] * unitRow[j];
                }
            }

            const auto addBlock = [&hessian, dim](std::size_t row,
                                                  std::size_t column,
                                                  const std::array<std::array<double, 3>, 3>& value,
                                                  double sign) {
                for (int i = 0; i < 3; ++i)
                {
                    for (int j = 0; j < 3; ++j)
                    {
                        hessian[(3 * row + static_cast<std::size_t>(i)) * dim + 3 * column +
                                static_cast<std::size_t>(j)] += sign * value[i][j];
                    }
                }
            };

            addBlock(a, a, block, 1.0);
            addBlock(b, b, block, 1.0);
            addBlock(a, b, block, -1.0);
            addBlock(b, a, block, -1.0);

            // E_Rv: d^2E/dR dCN.
            const double gCoefficient =
                p.s6 * (dDamp6dr / r6 - 6.0 * damp6 / (r6 * r)) +
                p.s8 * 3.0 * r2r4 * (dDamp8dr / r8 - 8.0 * damp8 / (r8 * r));
            const double dGa = c6.dC6dCnA * gCoefficient;
            const double dGb = c6.dC6dCnB * gCoefficient;

            for (int k = 0; k < 3; ++k)
            {
                const double direction = unitRow[k];
                mixed[(3 * a + k) * n + a] += -dGa * direction;
                mixed[(3 * b + k) * n + a] += dGa * direction;
                mixed[(3 * a + k) * n + b] += -dGb * direction;
                mixed[(3 * b + k) * n + b] += dGb * direction;
            }

            // E_vv: d^2E/dCN dCN (the energy is linear in C6).
            const double kCoefficient = p.s6 * damp6 / r6 + p.s8 * 3.0 * r2r4 * damp8 / r8;
            cnCn[a * n + a] += -kCoefficient * c6.d2C6dCnAA;
            cnCn[b * n + b] += -kCoefficient * c6.d2C6dCnBB;
            cnCn[a * n + b] += -kCoefficient * c6.d2C6dCnAB;
            cnCn[b * n + a] += -kCoefficient * c6.d2C6dCnAB;

            // The CN chain's gradient adjoint, for the CN second-derivative sum.
            dEdCn[a] -=
                p.s6 * c6.dC6dCnA * damp6 / r6 + p.s8 * 3.0 * r2r4 * c6.dC6dCnA * damp8 / r8;
            dEdCn[b] -=
                p.s6 * c6.dC6dCnB * damp6 / r6 + p.s8 * 3.0 * r2r4 * c6.dC6dCnB * damp8 / r8;
        }
    }

    // The CN second-derivative sum: each pair contributes E_v * g'' and the
    // (g'/r) transverse part to its two atoms' blocks.
    for (std::size_t a = 0; a < n; ++a)
    {
        if (dEdCn[a] == 0.0)
        {
            continue;
        }

        for (std::size_t b = 0; b < n; ++b)
        {
            if (b == a)
            {
                continue;
            }

            const double dx = geometry.atoms[a].position[0] - geometry.atoms[b].position[0];
            const double dy = geometry.atoms[a].position[1] - geometry.atoms[b].position[1];
            const double dz = geometry.atoms[a].position[2] - geometry.atoms[b].position[2];
            const double r2 = dx * dx + dy * dy + dz * dz;

            if (r2 > r2Cutoff)
            {
                continue;
            }

            const double r = std::sqrt(r2);
            const double first = coord.dCnDr[a][b];
            const double second = coord.d2CnDr2[a][b];
            const std::array<double, 3> unitRow{dx / r, dy / r, dz / r};
            std::array<std::array<double, 3>, 3> block{};

            for (int i = 0; i < 3; ++i)
            {
                for (int j = 0; j < 3; ++j)
                {
                    block[i][j] =
                        dEdCn[a] * (second * unitRow[i] * unitRow[j] + (i == j ? first / r : 0.0) -
                                    (first / r) * unitRow[i] * unitRow[j]);
                }
            }

            for (int i = 0; i < 3; ++i)
            {
                for (int j = 0; j < 3; ++j)
                {
                    hessian[(3 * a + static_cast<std::size_t>(i)) * dim + 3 * a +
                            static_cast<std::size_t>(j)] += block[i][j];
                    hessian[(3 * b + static_cast<std::size_t>(i)) * dim + 3 * b +
                            static_cast<std::size_t>(j)] += block[i][j];
                    hessian[(3 * a + static_cast<std::size_t>(i)) * dim + 3 * b +
                            static_cast<std::size_t>(j)] -= block[i][j];
                    hessian[(3 * b + static_cast<std::size_t>(i)) * dim + 3 * a +
                            static_cast<std::size_t>(j)] -= block[i][j];
                }
            }
        }
    }

    // J^T E_vv J: T = E_vv J (n x dim), then J^T T.
    std::vector<double> product(n * dim, 0.0);

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t b = 0; b < n; ++b)
        {
            if (cnCn[a * n + b] == 0.0)
            {
                continue;
            }

            for (std::size_t j = 0; j < dim; ++j)
            {
                product[a * dim + j] += cnCn[a * n + b] * jump[b * dim + j];
            }
        }
    }

    for (std::size_t a = 0; a < n; ++a)
    {
        for (std::size_t i = 0; i < dim; ++i)
        {
            if (jump[a * dim + i] == 0.0)
            {
                continue;
            }

            for (std::size_t j = 0; j < dim; ++j)
            {
                hessian[i * dim + j] += jump[a * dim + i] * product[a * dim + j];
            }
        }
    }

    // E_Rv J + (E_Rv J)^T.
    for (std::size_t i = 0; i < dim; ++i)
    {
        for (std::size_t a = 0; a < n; ++a)
        {
            if (mixed[i * n + a] == 0.0)
            {
                continue;
            }

            for (std::size_t j = 0; j < dim; ++j)
            {
                const double value = mixed[i * n + a] * jump[a * dim + j];
                hessian[i * dim + j] += value;
                hessian[j * dim + i] += value;
            }
        }
    }

    base->hessian = std::move(hessian);
    return base;
}

} // namespace

bool D3DampingMatches(const LegacyD3Parameters& parameters, D3Damping damping) noexcept {
    switch (damping)
    {
    case D3Damping::kZero:
        return parameters.a1 == 0.0 && parameters.a2 == 0.0;
    case D3Damping::kBeckeJohnson:
        return parameters.rs6 == 1.0 && parameters.alpha6 == 14.0 && parameters.rs8 == 1.0 &&
               parameters.alpha8 == 16.0;
    }

    return false;
}

Result<double> GrimmeD3Energy(const Geometry& geometry, const LegacyD3Parameters& parameters) {
    Result<D3Result> full = Evaluate(geometry, parameters, D3Damping::kZero);

    if (!full)
    {
        return std::unexpected(full.error());
    }

    return full->energy;
}

Result<D3Result> GrimmeD3(const Geometry& geometry, const LegacyD3Parameters& parameters) {
    return Evaluate(geometry, parameters, D3Damping::kZero);
}

Result<D3ParameterSet> D3Preset(std::string_view name, D3Damping damping) {
    struct ZeroPreset {
        std::string_view name;
        D3ZeroDampingParameters parameters;
    };

    // The published zero-damping sets (s6 = 1, sr8 = 1, alpha6 = 14, alpha8 = 16).
    constexpr ZeroPreset zeroPresets[] = {
        {"b3lyp", {1.0, 1.703, 1.261, 14.0, 1.0, 16.0}},
        {"pbe", {1.0, 0.722, 1.217, 14.0, 1.0, 16.0}},
        {"pbe0", {1.0, 0.928, 1.287, 14.0, 1.0, 16.0}},
        {"bp86", {1.0, 1.683, 1.139, 14.0, 1.0, 16.0}},
        {"blyp", {1.0, 1.682, 1.094, 14.0, 1.0, 16.0}},
        {"revpbe", {1.0, 1.010, 0.923, 14.0, 1.0, 16.0}},
        {"pbesol", {1.0, 0.612, 1.345, 14.0, 1.0, 16.0}},
        {"b97d", {1.0, 0.909, 0.892, 14.0, 1.0, 16.0}},
        {"tpss", {1.0, 1.105, 1.166, 14.0, 1.0, 16.0}},
        {"bpbe", {1.0, 2.033, 1.087, 14.0, 1.0, 16.0}},
        {"bhandhlyp", {1.0, 1.442, 1.370, 14.0, 1.0, 16.0}},
        {"b3pw91", {1.0, 1.775, 1.176, 14.0, 1.0, 16.0}},
        {"hf", {1.0, 1.746, 1.158, 14.0, 1.0, 16.0}},
    };

    // The published Becke-Johnson sets.  The per-row DOI is the publication
    // the reference data records for the row: 10.1002/jcc.21759 is Grimme,
    // Ehrlich, Goerigk, J. Comput. Chem. 32 (2011) 1456; 10.1039/c0cp02984j is
    // the PBEsol dispersion paper.  s6 is unity throughout; each row is
    // reproduced by the reference energy check.
    struct BeckeJohnsonPreset {
        std::string_view name;
        D3BeckeJohnsonParameters parameters;
    };

    constexpr BeckeJohnsonPreset beckeJohnsonPresets[] = {
        {"b3lyp", {.s8 = 1.9889, .a1 = 0.3981, .a2 = 4.4211}}, // 10.1002/jcc.21759
        {"pbe", {.s8 = 0.7875, .a1 = 0.4289, .a2 = 4.4407}}, // 10.1002/jcc.21759
        {"pbe0", {.s8 = 1.2177, .a1 = 0.4145, .a2 = 4.8593}}, // 10.1002/jcc.21759
        {"bp86", {.s8 = 3.2822, .a1 = 0.3946, .a2 = 4.8516}}, // 10.1002/jcc.21759
        {"blyp", {.s8 = 2.6996, .a1 = 0.4298, .a2 = 4.2359}}, // 10.1002/jcc.21759
        {"revpbe", {.s8 = 2.3550, .a1 = 0.5238, .a2 = 3.5016}}, // 10.1002/jcc.21759
        {"pbesol", {.s8 = 2.9491, .a1 = 0.4466, .a2 = 6.1742}}, // 10.1039/c0cp02984j
        {"b97d", {.s8 = 2.2609, .a1 = 0.5545, .a2 = 3.2297}}, // 10.1002/jcc.21759
        {"tpss", {.s8 = 1.9435, .a1 = 0.4535, .a2 = 4.4752}}, // 10.1002/jcc.21759
        {"bpbe", {.s8 = 4.0728, .a1 = 0.4567, .a2 = 4.3908}}, // 10.1039/c0cp02984j
        {"bhandhlyp", {.s8 = 1.0354, .a1 = 0.2793, .a2 = 4.9615}}, // 10.1039/c0cp02984j
        {"b3pw91", {.s8 = 2.8524, .a1 = 0.4312, .a2 = 4.4693}}, // 10.1039/c0cp02984j
        {"hf", {.s8 = 0.9171, .a1 = 0.3385, .a2 = 2.8830}}, // 10.1002/jcc.21759
    };

    if (damping == D3Damping::kZero)
    {
        for (const ZeroPreset& preset : zeroPresets)
        {
            if (name == preset.name)
            {
                return preset.parameters;
            }
        }

        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    for (const BeckeJohnsonPreset& preset : beckeJohnsonPresets)
    {
        if (name == preset.name)
        {
            return preset.parameters;
        }
    }

    return std::unexpected(ErrorCode::kInvalidArgument);
}

LegacyD3Parameters AsLegacyD3Parameters(const D3ParameterSet& parameters) noexcept {
    LegacyD3Parameters legacy;

    std::visit(
        [&legacy](const auto& typed) {
            using Typed = std::decay_t<decltype(typed)>;

            if constexpr (std::is_same_v<Typed, D3ZeroDampingParameters>)
            {
                legacy.s6 = typed.s6;
                legacy.s8 = typed.s8;
                legacy.rs6 = typed.rs6;
                legacy.alpha6 = typed.alpha6;
                legacy.rs8 = typed.rs8;
                legacy.alpha8 = typed.alpha8;
            } else
            {
                legacy.s6 = typed.s6;
                legacy.s8 = typed.s8;
                legacy.a1 = typed.a1;
                legacy.a2 = typed.a2;
            }
        },
        parameters);

    return legacy;
}

Result<D3ParameterSet> MakeD3ParameterSet(const LegacyD3Parameters& parameters,
                                          D3Damping requestedDamping) {
    switch (requestedDamping)
    {
    case D3Damping::kZero:
        if (parameters.a1 != 0.0 || parameters.a2 != 0.0)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        return D3ZeroDampingParameters{parameters.s6,
                                       parameters.s8,
                                       parameters.rs6,
                                       parameters.alpha6,
                                       parameters.rs8,
                                       parameters.alpha8};

    case D3Damping::kBeckeJohnson:
        if (parameters.rs6 != 1.0 || parameters.alpha6 != 14.0 || parameters.rs8 != 1.0 ||
            parameters.alpha8 != 16.0)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        return D3BeckeJohnsonParameters{parameters.s6, parameters.s8, parameters.a1, parameters.a2};
    }

    return std::unexpected(ErrorCode::kInvalidArgument);
}

Result<D3Result> D3EvaluateWithCounts(const Geometry& geometry,
                                      const LegacyD3Parameters& parameters,
                                      D3Damping damping,
                                      const D3Request& request,
                                      internal::DispersionOperationCounts* operations);

Result<D3Result> D3Evaluate(const Geometry& geometry,
                            const D3ParameterSet& parameters,
                            const D3Request& request) {
    const bool zero = std::holds_alternative<D3ZeroDampingParameters>(parameters);
    return D3Evaluate(geometry,
                      AsLegacyD3Parameters(parameters),
                      zero ? D3Damping::kZero : D3Damping::kBeckeJohnson,
                      request);
}

Result<D3Result> internal::D3EvaluateCounted(const Geometry& geometry,
                                             const D3ParameterSet& parameters,
                                             const D3Request& request,
                                             internal::DispersionOperationCounts& counts) {
    const bool zero = std::holds_alternative<D3ZeroDampingParameters>(parameters);
    return D3EvaluateWithCounts(geometry,
                                AsLegacyD3Parameters(parameters),
                                zero ? D3Damping::kZero : D3Damping::kBeckeJohnson,
                                request,
                                &counts);
}

Result<D3Result> D3EvaluateWithCounts(const Geometry& geometry,
                                      const LegacyD3Parameters& parameters,
                                      D3Damping damping,
                                      const D3Request& request,
                                      internal::DispersionOperationCounts* operations) {
    if (request.derivativeOrder < 0 || request.derivativeOrder > 2)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    if (request.derivativeOrder == 2)
    {
        return EvaluateHessian(
            geometry, parameters, damping, operations, request.pairCutoffSquaredBohr);
    }

    return Evaluate(geometry, parameters, damping, operations, request.pairCutoffSquaredBohr);
}

Result<D3Result> D3Evaluate(const Geometry& geometry,
                            const LegacyD3Parameters& parameters,
                            D3Damping damping,
                            const D3Request& request) {
    return D3EvaluateWithCounts(geometry, parameters, damping, request, nullptr);
}

} // namespace excgrid
