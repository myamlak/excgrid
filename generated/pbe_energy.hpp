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
            0.804 /
                (0.0548787431911292 * sigma /
                     (0.804 * numeric::powr(
                                  Num((3.0936677262801361 * numeric::powr(Num(rho), 4, 3) + 1e-16)),
                                  2,
                                  1)) +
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
    const Num C65 = C60 + 1e-16;
    const Num C66 = numeric::sqrt(Num(C59));
    const Num C67 = 7.5957 * C66;
    const Num C68 = C56 * C66;
    const Num C69 = numeric::powr(Num(C65), 2, 1);
    const Num C70 = 0.3109069086965489e-1 * C69;
    const Num C71 = 1.0162581741913971 * C68;
    const Num C72 = C67 + C61;
    const Num C73 = C72 + C71;
    const Num C74 = C73 + C63;
    const Num C75 = 0.0621814 * C74;
    const Num C76 = 1. / C75;
    const Num C77 = C76 + 1.;
    const Num C78 = numeric::log(Num(C77));
    const Num C79 = C64 * C78;
    const Num C80 = 0.0621814 * C79;
    const Num C81 = C80 / 0.3109069086965489e-1;
    const Num C82 = numeric::exp(Num(C81));
    const Num C83 = C82 - 1.;
    return 0.3109069086965489e-1 * rho *
           numeric::log1p(
               Num((-numeric::powr(Num(C83), 3, 1) /
                    (((C55 / C70 + C83) * C55 / C70 + numeric::powr(Num(C83), 2, 1)) * C82))));
}

/// PbeEnergy energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num PbeEnergy(const Num& rho, const Num& sigma) noexcept {
    const Num C85 = 0.0166811376507873 * sigma;
    const Num C86 = numeric::powr(Num(rho), -1, 3);
    const Num C87 = numeric::powr(Num(rho), 7, 6);
    const Num C88 = 0.1325688999052017 * C86;
    const Num C89 = 0.6203504908994 * C86;
    const Num C90 = 1.9846863952198559 * C87;
    const Num C91 = 2.2255694211506875 * C86;
    const Num C92 = numeric::powr(Num(C86), 2, 1);
    const Num C93 = 0.1897004325747558 * C92;
    const Num C94 = C88 + 1.;
    const Num C95 = C90 + 1e-16;
    const Num C96 = numeric::sqrt(Num(C89));
    const Num C97 = 7.5957 * C96;
    const Num C98 = C86 * C96;
    const Num C99 = numeric::powr(Num(C95), 2, 1);
    const Num C100 = 0.3109069086965489e-1 * C99;
    const Num C101 = 1.0162581741913971 * C98;
    const Num C102 = C97 + C91;
    const Num C103 = C102 + C101;
    const Num C104 = C103 + C93;
    const Num C105 = 0.0621814 * C104;
    const Num C106 = 1. / C105;
    const Num C107 = C106 + 1.;
    const Num C108 = numeric::log(Num(C107));
    const Num C109 = C94 * C108;
    const Num C110 = 0.0621814 * C109;
    const Num C111 = C110 / 0.3109069086965489e-1;
    const Num C112 = numeric::exp(Num(C111));
    const Num C113 = C112 - 1.;
    return rho * -0.7385587663820224 * numeric::powr(Num(rho), 1, 3) *
               (1.804 -
                0.804 / (0.0548787431911292 * sigma /
                             (0.804 *
                              numeric::powr(
                                  Num((3.0936677262801361 * numeric::powr(Num(rho), 4, 3) + 1e-16)),
                                  2,
                                  1)) +
                         1.)) +
           0.3109069086965489e-1 * rho *
               numeric::log1p(Num(
                   (-numeric::powr(Num(C113), 3, 1) /
                    (((C85 / C100 + C113) * C85 / C100 + numeric::powr(Num(C113), 2, 1)) * C112))));
}

} // namespace excgrid::generated
