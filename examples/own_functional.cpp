// A functional of your own: write the energy density, and get the derivatives, vector code
// and GPU code from the same few lines. Nothing has to be linked.
//
// The example is the exchange functional of Becke, J. Chem. Phys. 84, 4524 (1986).
#include <cstdio>
#include <excgrid/vector.hpp>

namespace xc = excgrid::vector;

struct Becke86Exchange {
    static constexpr xc::Form kForm = xc::Form::kExchange; // written for one spin
    static constexpr xc::Level kLevel = xc::Level::kGradient; // reads rho and sigma
    double beta = 0.0036;
    double gamma = 0.004;

    template <class Rho, class Sigma, class Tau>
    EXCGRID_VECTOR_INLINE auto Channel(const Rho& rho, const Sigma& sigma, const Tau&) const {
        const auto power = rho * Cbrt(rho); // rho^(4/3)
        const auto x2 = sigma / Square(power); // reduced gradient, squared
        return -power * (0.9305257363491 + beta * (x2 / (1.0 + gamma * x2)));
    }
};

int main() {
    // The new exchange with a library correlation functional, for a closed shell.
    const auto functional = Becke86Exchange{} + xc::LypCorrelation{};

    const double density[] = {0.60, 0.20, 0.02, 0.60, 0.20};
    const double gamma[] = {0.200, 0.040, 4e-4, 0.0, 1.0}; // |grad n|^2
    const double* const inputs[] = {density, gamma};
    constexpr std::size_t kPoints = 5;

    double energy[kPoints], byDensity[kPoints], byGamma[kPoints];
    double* const columns[] = {energy, byDensity, byGamma};

    xc::EvaluateClosedShell<1>(functional, inputs, xc::Columns{columns}, kPoints);

    for (std::size_t i = 0; i < kPoints; ++i)
    {
        std::printf("%12.8f %12.8f %12.8f\n", energy[i], byDensity[i], byGamma[i]);
    }
}
