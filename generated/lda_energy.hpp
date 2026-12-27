// excgrid interval-tier source: closed-shell LDA energy-density programs.
// Emitted by the TierInterval pass as generated/lda_energy.hpp.

// Auto-generated file, do not modify
// Templated closed-shell energy-density programs for the interval tier,
// emitted by the TierInterval pass from the monomialized energy expressions.
#pragma once

#include "excgrid/interval/taylor2.hpp"

namespace excgrid::generated {

/// SlaterExchangeEnergy energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num SlaterExchangeEnergy(const Num& rho) noexcept {
    return -0.7385587663820224 * rho * numeric::powr(Num(rho), 1, 3);
}

/// Vwn5CorrelationEnergy energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num Vwn5CorrelationEnergy(const Num& rho) noexcept {
    const Num C55 = numeric::powr(Num(rho), 1, 6);
    const Num C56 = numeric::sqrt(Num(0.378469910464e2));
    const Num C57 = 3.72744 * C55;
    const Num C58 = C56 * C55;
    const Num C59 = C55 / 0.7876233178997433;
    const Num C60 = C57 / 0.7876233178997433;
    const Num C61 = numeric::powr(Num(C59), 2, 1);
    const Num C62 = 12.9352 * C61;
    const Num C63 = C60 + 2.;
    const Num C64 = 0.7876233178997433 * C63;
    const Num C65 = C60 + C62;
    const Num C66 = C58 / C64;
    const Num C67 = numeric::log1p(Num(C65));
    const Num C68 = numeric::atan(Num(C66));
    return rho * 0.0310907 *
           ((7.45488 * C68 / C56 - C67) -
            -0.3913066512 *
                ((2. * numeric::log1p(Num(0.10498 * C55 / 0.7876233178997433)) - C67) +
                 7.03496 * C68 / C56) /
                12.5549141492);
}

/// Vwn3CorrelationEnergy energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num Vwn3CorrelationEnergy(const Num& rho) noexcept {
    const Num C70 = numeric::powr(Num(rho), 1, 6);
    const Num C71 = numeric::sqrt(Num(0.00002016e2));
    const Num C72 = 13.072 * C70;
    const Num C73 = C71 * C70;
    const Num C74 = C70 / 0.7876233178997433;
    const Num C75 = C72 / 0.7876233178997433;
    const Num C76 = numeric::powr(Num(C74), 2, 1);
    const Num C77 = 42.7198 * C76;
    const Num C78 = C75 + 2.;
    const Num C79 = 0.7876233178997433 * C78;
    const Num C80 = C75 + C77;
    const Num C81 = C73 / C79;
    const Num C82 = numeric::log1p(Num(C80));
    const Num C83 = numeric::atan(Num(C81));
    return rho * 0.0310907 *
           ((0.26144e2 * C83 / C71 - C82) -
            -0.5350186592e1 *
                ((2. * numeric::log1p(Num(0.409286 * C70 / 0.7876233178997433)) - C82) +
                 0.24506856e2 * C83 / C71) /
                37.537128437796);
}

/// Pw92CorrelationEnergy energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num Pw92CorrelationEnergy(const Num& rho) noexcept {
    const Num C85 = numeric::powr(Num(rho), 1, 6);
    const Num C86 = 1.6382 * C85;
    const Num C87 = C85 / 0.7876233178997433;
    const Num C88 = C86 / 0.7876233178997433;
    const Num C89 = numeric::powr(Num(C87), 2, 1);
    const Num C90 = numeric::powr(Num(C87), 3, 1);
    const Num C91 = numeric::powr(Num(C87), 4, 1);
    const Num C92 = 3.5876 * C89;
    const Num C93 = 7.5957 * C90;
    const Num C94 = C93 + C92;
    const Num C95 = C94 + C88;
    const Num C96 = C95 + 0.49294;
    const Num C97 = 0.062182 * C96;
    return (-rho * (C89 + 0.2137) * C89 * numeric::log1p(Num(C91 / C97)) * C97 / (C91 * C96));
}

/// SvwnEnergy energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num SvwnEnergy(const Num& rho) noexcept {
    const Num C99 = numeric::powr(Num(rho), 1, 6);
    const Num C100 = numeric::sqrt(Num(0.378469910464e2));
    const Num C101 = 3.72744 * C99;
    const Num C102 = C100 * C99;
    const Num C103 = C99 / 0.7876233178997433;
    const Num C104 = C101 / 0.7876233178997433;
    const Num C105 = numeric::powr(Num(C103), 2, 1);
    const Num C106 = 12.9352 * C105;
    const Num C107 = C104 + 2.;
    const Num C108 = 0.7876233178997433 * C107;
    const Num C109 = C104 + C106;
    const Num C110 = C102 / C108;
    const Num C111 = numeric::log1p(Num(C109));
    const Num C112 = numeric::atan(Num(C110));
    return -0.7385587663820224 * rho * numeric::powr(Num(rho), 1, 3) +
           rho * 0.0310907 *
               ((7.45488 * C112 / C100 - C111) -
                -0.3913066512 *
                    ((2. * numeric::log1p(Num(0.10498 * C99 / 0.7876233178997433)) - C111) +
                     7.03496 * C112 / C100) /
                    12.5549141492);
}

/// Spw92Energy energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num Spw92Energy(const Num& rho) noexcept {
    const Num C114 = numeric::powr(Num(rho), 1, 6);
    const Num C115 = 1.6382 * C114;
    const Num C116 = C114 / 0.7876233178997433;
    const Num C117 = C115 / 0.7876233178997433;
    const Num C118 = numeric::powr(Num(C116), 2, 1);
    const Num C119 = numeric::powr(Num(C116), 3, 1);
    const Num C120 = numeric::powr(Num(C116), 4, 1);
    const Num C121 = 3.5876 * C118;
    const Num C122 = 7.5957 * C119;
    const Num C123 = C122 + C121;
    const Num C124 = C123 + C117;
    const Num C125 = C124 + 0.49294;
    const Num C126 = 0.062182 * C125;
    return -0.7385587663820224 * rho * numeric::powr(Num(rho), 1, 3) -
           rho * (C118 + 0.2137) * C118 * numeric::log1p(Num(C120 / C126)) * C126 / (C120 * C125);
}

} // namespace excgrid::generated
