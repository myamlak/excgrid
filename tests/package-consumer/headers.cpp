// The functionals as templates: nothing to link.

#include <cmath>
#include <cstdio>
#include <excgrid/vector.hpp>

int main() {
    namespace xc = excgrid::vector;
    const auto pbe0 = 0.75 * xc::PbeExchange{} + xc::PbeCorrelation{};
    const double density[] = {0.6, 0.2, 0.02};
    const double gamma[] = {0.2, 0.04, 4e-4};
    const double* const inputs[] = {density, gamma};
    double energy[3];
    double byDensity[3];
    double byGamma[3];
    double* const columns[] = {energy, byDensity, byGamma};
    xc::EvaluateClosedShell<1>(pbe0, inputs, xc::Columns{columns}, 3);

    for (int i = 0; i < 3; ++i)
    {
        if (!(energy[i] < 0.0) || !std::isfinite(byDensity[i]) || !std::isfinite(byGamma[i]))
        {
            return 1;
        }
    }

    std::printf("headers ok: %.17g\n", energy[0]);
    return 0;
}
