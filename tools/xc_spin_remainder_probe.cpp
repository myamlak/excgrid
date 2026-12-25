// CLI probe for the spin-polarised interval-tier point and remainder API.
//
// Remainder mode (default):
//   xc-spin-remainder-probe <functional> [topOrder densityFloor pieces rungs method segments
//   maxSegments]
// reads lines
//   rhoA rhoB gamma0 aAminus aAplus aBminus aBplus bA bB gradNormTotal
//   [rankA rankB perturbationScale psiNormA psiNormB]
// on stdin and prints "<lower> <route> <reason> <segments> <reasonName>" per line.
//
// Point mode:
//   xc-spin-remainder-probe point <functional>
// reads lines
//   rhoA rhoB sigmaAA sigmaAB sigmaBB [rankA rankB perturbationScale psiNormA psiNormB]
// and prints "<branch> <lo> <hi>" for energy, vRhoA, vRhoB, vGamma, fRhoARhoA,
// fRhoARhoB, fRhoBRhoB, fRhoAGamma, fRhoBGamma, fGammaGamma.
//
// Version mode:
//   xc-spin-remainder-probe version

#include "excgrid/xc_remainder.hpp"
#include "excgrid/xc_spin_remainder.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace {

void PrintInterval(const excgrid::numeric::Interval& value) {
    std::printf("%.17g %.17g", value.lo, value.hi);
}

int RunRemainderMode(const char* functional, int argc, char** argv) {
    excgrid::RemainderBoundOptions options;
    if (argc >= 3)
    {
        options.topOrder = std::atoi(argv[2]);
    }
    if (argc >= 4)
    {
        options.densityFloor = std::atof(argv[3]);
    }
    if (argc >= 5)
    {
        options.fallbackPathPieces = std::atoi(argv[4]);
    }
    if (argc >= 6)
    {
        options.fallbackLadderRungs = std::atoi(argv[5]);
    }
    if (argc >= 7)
    {
        options.method = static_cast<std::uint8_t>(std::atoi(argv[6]));
    }
    if (argc >= 8)
    {
        options.pathSegments = std::atoi(argv[7]);
    }
    if (argc >= 9)
    {
        options.maxPathSegments = std::atoi(argv[8]);
    }
    double rhoA = 0.0;
    double rhoB = 0.0;
    double gamma = 0.0;
    double aAminus = 0.0;
    double aAplus = 0.0;
    double aBminus = 0.0;
    double aBplus = 0.0;
    double bA = 0.0;
    double bB = 0.0;
    double gradNorm = 0.0;
    int rankA = 1;
    int rankB = 1;
    double scale = 0.0;
    double psiA = 0.0;
    double psiB = 0.0;
    while (std::scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
                      &rhoA,
                      &rhoB,
                      &gamma,
                      &aAminus,
                      &aAplus,
                      &aBminus,
                      &aBplus,
                      &bA,
                      &bB,
                      &gradNorm) == 10)
    {
        const int extra = std::scanf("%d %d %lf %lf %lf", &rankA, &rankB, &scale, &psiA, &psiB);
        if (extra != 0 && extra != 5 && extra != EOF)
        {
            std::fprintf(stderr, "spin probe: guard needs five fields\n");
            return 2;
        }
        if (extra == 0)
        {
            rankA = 1;
            rankB = 1;
            scale = 0.0;
            psiA = 0.0;
            psiB = 0.0;
        }
        const excgrid::SpinRemainderDirection direction{
            aAminus, aAplus, aBminus, aBplus, bA, bB, gradNorm};
        const excgrid::SpinEdgeGuard guard{rankA, rankB, scale, psiA, psiB};
        const auto bound = excgrid::XcSpinRemainderLowerBound(
            functional, rhoA, rhoB, gamma, direction, guard, options);
        if (!bound)
        {
            std::printf("ERROR %d\n", static_cast<int>(bound.error()));
            continue;
        }
        std::printf("%.17g %u %u %d %.*s\n",
                    bound->lower,
                    static_cast<unsigned>(bound->route),
                    static_cast<unsigned>(bound->reason),
                    bound->segments,
                    static_cast<int>(excgrid::XcSpinRemainderReasonName(bound->reason).size()),
                    excgrid::XcSpinRemainderReasonName(bound->reason).data());
    }
    return 0;
}

int RunPointMode(const char* functional) {
    double rhoA = 0.0;
    double rhoB = 0.0;
    double sigmaAA = 0.0;
    double sigmaAB = 0.0;
    double sigmaBB = 0.0;
    int rankA = 1;
    int rankB = 1;
    double scale = 0.0;
    double psiA = 0.0;
    double psiB = 0.0;
    while (std::scanf("%lf %lf %lf %lf %lf", &rhoA, &rhoB, &sigmaAA, &sigmaAB, &sigmaBB) == 5)
    {
        const int extra = std::scanf("%d %d %lf %lf %lf", &rankA, &rankB, &scale, &psiA, &psiB);
        if (extra != 0 && extra != 5 && extra != EOF)
        {
            std::fprintf(stderr, "spin probe: guard needs five fields\n");
            return 2;
        }
        if (extra == 0)
        {
            rankA = 1;
            rankB = 1;
            scale = 0.0;
            psiA = 0.0;
            psiB = 0.0;
        }
        const excgrid::SpinEdgeGuard guard{rankA, rankB, scale, psiA, psiB};
        const auto bounds = excgrid::XcSpinPointEvaluationBounds(
            functional, rhoA, rhoB, sigmaAA, sigmaAB, sigmaBB, guard);
        if (!bounds)
        {
            const auto name = excgrid::XcSpinEdgeRefusalName(bounds.error());
            std::printf("ERROR %d %.*s\n",
                        static_cast<int>(bounds.error()),
                        static_cast<int>(name.size()),
                        name.data());
            continue;
        }
        std::printf("%u", static_cast<unsigned>(bounds->spinBranch));
        const excgrid::numeric::Interval values[] = {bounds->energyDensity,
                                                     bounds->vRhoA,
                                                     bounds->vRhoB,
                                                     bounds->vGamma,
                                                     bounds->fRhoARhoA,
                                                     bounds->fRhoARhoB,
                                                     bounds->fRhoBRhoB,
                                                     bounds->fRhoAGamma,
                                                     bounds->fRhoBGamma,
                                                     bounds->fGammaGamma};
        for (const auto& value : values)
        {
            std::printf(" ");
            PrintInterval(value);
        }
        std::printf("\n");
    }
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2)
    {
        std::fprintf(stderr,
                     "usage: xc-spin-remainder-probe <functional> [topOrder densityFloor pieces "
                     "rungs method segments maxSegments]\n"
                     "       xc-spin-remainder-probe point <functional>\n"
                     "       xc-spin-remainder-probe version\n");
        return 2;
    }
    if (std::strcmp(argv[1], "version") == 0)
    {
        std::printf("%.*s\n",
                    static_cast<int>(excgrid::XcIntervalTierVersion().size()),
                    excgrid::XcIntervalTierVersion().data());
        return 0;
    }
    if (std::strcmp(argv[1], "point") == 0)
    {
        if (argc < 3)
        {
            std::fprintf(stderr, "point mode needs a functional name\n");
            return 2;
        }
        return RunPointMode(argv[2]);
    }
    return RunRemainderMode(argv[1], argc, argv);
}
