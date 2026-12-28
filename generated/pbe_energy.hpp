// excgrid interval-tier source: closed-shell PBE energy-density programs.
// Emitted by the TierInterval pass as generated/pbe_energy.hpp.

// Auto-generated file, do not modify
// Templated closed-shell energy-density programs for the interval tier,
// emitted by the TierInterval pass from the monomialized energy expressions.
#pragma once

#include "excgrid/interval/taylor2.hpp"

namespace excgrid::generated {

/// PbeExchangeEnergy energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num PbeExchangeEnergy(const Num& rho, const Num& sigma) noexcept {
    return rho * -0.7385587663820224 * numeric::powr(Num(rho), 1, 3) *
           (1.804 -
            0.804 / (0.0548787431911292 * sigma /
                         (0.804 *
                          numeric::powr(
                              Num((3.0936677262801361 * numeric::powr(Num(rho), 4, 3))), 2, 1)) +
                     1.));
}

/// PbeCorrelationEnergy energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num PbeCorrelationEnergy(const Num& rho, const Num& sigma) noexcept {
    const Num C55 = 0.0166811376507873 * sigma;
    const Num C56 = numeric::powr(Num(rho), -1, 3);
    const Num C57 = numeric::powr(Num(rho), 7, 6);
    const Num C58 = 0.1325688999052017 * C56;
    const Num C59 = 0.6203504908994 * C56;
    const Num C60 = 1.9846863952198559 * C57;
    const Num C61 = 2.2255694211506875 * C56;
    const Num C62 = numeric::powr(Num(C56), 2, 1);
    const Num C63 = 0.1897004325747558 * C62;
    const Num C64 = C58 + 1.;
    const Num C65 = numeric::sqrt(Num(C59));
    const Num C66 = numeric::powr(Num(C60), 2, 1);
    const Num C67 = 7.5957 * C65;
    const Num C68 = C56 * C65;
    const Num C69 = 1.0162581741913971 * C68;
    const Num C70 = C67 + C61;
    const Num C71 = C70 + C69;
    const Num C72 = C71 + C63;
    const Num C73 = 0.0621814 * C72;
    const Num C74 = 1. / C73;
    const Num C75 = numeric::log1p(Num(C74));
    const Num C76 = C64 * C75;
    const Num C77 = 0.0621814 * C76;
    const Num C78 = C77 / 0.3109069086965489e-1;
    const Num C79 = numeric::expm1(Num(C78));
    const Num C80 = C66 * C79;
    const Num C81 = 0.3109069086965489e-1 * C80;
    const Num C82 = C55 / C81;
    return 0.3109069086965489e-1 * rho *
           numeric::log1p(
               Num(numeric::expm1(Num((-C78))) / ((C82 + numeric::powr(Num(C82), 2, 1)) + 1.)));
}

/// PbeEnergy energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num PbeEnergy(const Num& rho, const Num& sigma) noexcept {
    const Num C84 = 0.0166811376507873 * sigma;
    const Num C85 = numeric::powr(Num(rho), -1, 3);
    const Num C86 = numeric::powr(Num(rho), 7, 6);
    const Num C87 = 0.1325688999052017 * C85;
    const Num C88 = 0.6203504908994 * C85;
    const Num C89 = 1.9846863952198559 * C86;
    const Num C90 = 2.2255694211506875 * C85;
    const Num C91 = numeric::powr(Num(C85), 2, 1);
    const Num C92 = 0.1897004325747558 * C91;
    const Num C93 = C87 + 1.;
    const Num C94 = numeric::sqrt(Num(C88));
    const Num C95 = numeric::powr(Num(C89), 2, 1);
    const Num C96 = 7.5957 * C94;
    const Num C97 = C85 * C94;
    const Num C98 = 1.0162581741913971 * C97;
    const Num C99 = C96 + C90;
    const Num C100 = C99 + C98;
    const Num C101 = C100 + C92;
    const Num C102 = 0.0621814 * C101;
    const Num C103 = 1. / C102;
    const Num C104 = numeric::log1p(Num(C103));
    const Num C105 = C93 * C104;
    const Num C106 = 0.0621814 * C105;
    const Num C107 = C106 / 0.3109069086965489e-1;
    const Num C108 = numeric::expm1(Num(C107));
    const Num C109 = C95 * C108;
    const Num C110 = 0.3109069086965489e-1 * C109;
    const Num C111 = C84 / C110;
    return rho * -0.7385587663820224 * numeric::powr(Num(rho), 1, 3) *
               (1.804 -
                0.804 /
                    (0.0548787431911292 * sigma /
                         (0.804 *
                          numeric::powr(
                              Num((3.0936677262801361 * numeric::powr(Num(rho), 4, 3))), 2, 1)) +
                     1.)) +
           0.3109069086965489e-1 * rho *
               numeric::log1p(Num(numeric::expm1(Num((-C107))) /
                                  ((C111 + numeric::powr(Num(C111), 2, 1)) + 1.)));
}

} // namespace excgrid::generated
