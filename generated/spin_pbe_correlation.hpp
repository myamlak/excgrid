// excgrid interval-tier source: spin-polarised PBE correlation energy-density programs.
// Emitted by the TierInterval pass as generated/spin_pbe_correlation.hpp.

// Auto-generated file, do not modify
// Templated spin-polarised energy-density programs for the interval tier,
// emitted by the TierInterval pass from the monomialized energy expressions.
#pragma once

#include "excgrid/interval/taylor1.hpp"
#include "excgrid/interval/taylor2.hpp"

namespace excgrid::generated {

/// PbeCorrelationEnergySpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num PbeCorrelationEnergySpin(const Num& rhoA,
                                                  const Num& rhoB,
                                                  const Num& gammaGrad) noexcept {
    const Num C53 = 0.016681137650787305 * gammaGrad;
    const Num C54 = 2. * rhoB;
    const Num C55 = rhoA + rhoB;
    const Num C56 = rhoB / rhoA;
    const Num C57 = numeric::spin_guard<Num>();
    const Num C58 = 0.88888888888888888888 * C55;
    const Num C59 = 2. * C57;
    const Num C60 = C57 * C54;
    const Num C61 = C56 + 1.;
    const Num C62 = 1. - C56;
    const Num C63 = 1. - C57;
    const Num C64 = numeric::powr(Num(C55), 1, 6);
    const Num C65 = numeric::powr(Num(C55), 7, 6);
    const Num C66 = 0.88026 * C64;
    const Num C67 = 1.6382 * C64;
    const Num C68 = 3.3662 * C64;
    const Num C69 = C59 / C61;
    const Num C70 = C60 / C55;
    const Num C71 = C62 / C61;
    const Num C72 = C64 / 0.7876233178997432505284;
    const Num C73 = numeric::powr(Num(C61), 2, 1);
    const Num C74 = numeric::powr(Num(C61), 4, 1);
    const Num C75 = numeric::powr(Num(C62), 2, 1);
    const Num C76 = numeric::powr(Num(C62), 4, 1);
    const Num C77 = 0.51984209978974632953 * C74;
    const Num C78 = C63 + C69;
    const Num C79 = C63 + C70;
    const Num C80 = C71 + 1.;
    const Num C81 = C66 / 0.7876233178997432505284;
    const Num C82 = C67 / 0.7876233178997432505284;
    const Num C83 = C68 / 0.7876233178997432505284;
    const Num C84 = C75 / C73;
    const Num C85 = numeric::powr(Num(C72), 2, 1);
    const Num C86 = numeric::powr(Num(C72), 3, 1);
    const Num C87 = numeric::powr(Num(C72), 4, 1);
    const Num C88 = 3.5876 * C85;
    const Num C89 = 3.6231 * C85;
    const Num C90 = 6.1977 * C85;
    const Num C91 = 7.5957 * C86;
    const Num C92 = 10.357 * C86;
    const Num C93 = 14.1189 * C86;
    const Num C94 = C80 * C54;
    const Num C95 = C84 + 1.;
    const Num C96 = C85 + 0.11125;
    const Num C97 = C85 + 0.20548;
    const Num C98 = C85 + 0.2137;
    const Num C99 = numeric::powr(Num(C78), 2, 3);
    const Num C100 = numeric::powr(Num(C78), 4, 3);
    const Num C101 = numeric::powr(Num(C79), 2, 3);
    const Num C102 = numeric::powr(Num(C79), 4, 3);
    const Num C103 = C95 * C94;
    const Num C104 = C96 * C85;
    const Num C105 = C97 * C85;
    const Num C106 = C98 * C85;
    const Num C107 = C100 + C102;
    const Num C108 = C91 + C88;
    const Num C109 = C92 + C89;
    const Num C110 = C93 + C90;
    const Num C111 = C99 + C101;
    const Num C112 = 0.5 * C111;
    const Num C113 = C111 * C65;
    const Num C114 = C108 + C82;
    const Num C115 = C109 + C81;
    const Num C116 = C110 + C83;
    const Num C117 = C107 - 2.;
    const Num C118 = numeric::powr(Num(C111), 2, 1);
    const Num C119 = C118 * C112;
    const Num C120 = C114 + 0.49294;
    const Num C121 = C115 + 0.49671;
    const Num C122 = C116 + 0.62517;
    const Num C123 = numeric::powr(Num(C113), 2, 1);
    const Num C124 = 0.77726727174137237586e-2 * C119;
    const Num C125 = 0.0310907 * C122;
    const Num C126 = 0.0337738 * C121;
    const Num C127 = 0.0621814 * C120;
    const Num C128 = C87 * C120;
    const Num C129 = C87 * C121;
    const Num C130 = C87 * C122;
    const Num C131 = C129 * C58;
    const Num C132 = C87 / C125;
    const Num C133 = C87 / C126;
    const Num C134 = C87 / C127;
    const Num C135 = numeric::log1p(Num(C132));
    const Num C136 = numeric::log1p(Num(C133));
    const Num C137 = numeric::log1p(Num(C134));
    const Num C138 = C135 * C125;
    const Num C139 = C136 * C126;
    const Num C140 = C137 * C127;
    const Num C141 = C104 * C139;
    const Num C142 = C105 * C138;
    const Num C143 = C106 * C140;
    const Num C144 = C117 * C141;
    const Num C145 = C142 / C130;
    const Num C146 = C143 / C128;
    const Num C147 = C103 * C144;
    const Num C148 = C146 - C145;
    const Num C149 = C148 * C117;
    const Num C150 = C147 / C131;
    const Num C151 = C149 * C76;
    const Num C152 = C150 - C146;
    const Num C153 = C151 / C77;
    const Num C154 = C152 + C153;
    const Num C155 = C154 / C124;
    const Num C156 = (-C155);
    const Num C157 = numeric::expm1(Num(C156));
    const Num C158 = C123 * C157;
    const Num C159 = 0.30616403059542835531e-1 * C158;
    const Num C160 = C53 / C159;
    return 0.31090690869654895034e-1 * C55 * 0.25 * C119 *
           numeric::log1p(
               Num(numeric::expm1(Num(C155)) / ((C160 + numeric::powr(Num(C160), 2, 1)) + 1.)));
}

/// PbeCorrelationOneSpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num PbeCorrelationOneSpin(const Num& rho, const Num& gammaGrad) noexcept {
    const Num C165 = 0.016681137650787305 * gammaGrad;
    const Num C166 = numeric::powr(Num(rho), 1, 6);
    const Num C167 = numeric::powr(Num(rho), 7, 6);
    const Num C168 = 3.3662 * C166;
    const Num C169 = C166 / 0.7876233178997432505284;
    const Num C170 = numeric::powr(Num(C167), 2, 1);
    const Num C171 = C168 / 0.7876233178997432505284;
    const Num C172 = numeric::powr(Num(C169), 2, 1);
    const Num C173 = numeric::powr(Num(C169), 3, 1);
    const Num C174 = numeric::powr(Num(C169), 4, 1);
    const Num C175 = 6.1977 * C172;
    const Num C176 = 14.1189 * C173;
    const Num C177 = C172 + 0.20548;
    const Num C178 = C177 * C172;
    const Num C179 = C176 + C175;
    const Num C180 = C179 + C171;
    const Num C181 = C180 + 0.62517;
    const Num C182 = 0.0310907 * C181;
    const Num C183 = C174 * C181;
    const Num C184 = 0.15545345434827447517e-1 * C183;
    const Num C185 = C174 / C182;
    const Num C186 = numeric::log1p(Num(C185));
    const Num C187 = C186 * C182;
    const Num C188 = C178 * C187;
    const Num C189 = C188 / C184;
    const Num C190 = numeric::expm1(Num(C189));
    const Num C191 = C170 * C190;
    const Num C192 = 0.77148501373567632605e-1 * C191;
    const Num C193 = C165 / C192;
    return 0.15545345434827447517e-1 * rho *
           numeric::log1p(
               Num(numeric::expm1(Num((-C189))) / ((C193 + numeric::powr(Num(C193), 2, 1)) + 1.)));
}

} // namespace excgrid::generated
