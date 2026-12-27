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
    const Num C58 = numeric::spin_tiny<Num>();
    const Num C59 = numeric::powr(Num(gammaGrad), 2, 1);
    const Num C60 = 0.0002782603533245138 * C59;
    const Num C61 = 0.88888888888888888888 * C55;
    const Num C62 = 2. * C57;
    const Num C63 = C57 * C54;
    const Num C64 = C56 + 1.;
    const Num C65 = 1. - C56;
    const Num C66 = 1. - C57;
    const Num C67 = numeric::powr(Num(C55), 1, 6);
    const Num C68 = numeric::powr(Num(C55), 7, 6);
    const Num C69 = 0.88026 * C67;
    const Num C70 = 1.6382 * C67;
    const Num C71 = 3.3662 * C67;
    const Num C72 = C62 / C64;
    const Num C73 = C63 / C55;
    const Num C74 = C65 / C64;
    const Num C75 = C67 / 0.7876233178997432505284;
    const Num C76 = numeric::powr(Num(C64), 2, 1);
    const Num C77 = numeric::powr(Num(C64), 4, 1);
    const Num C78 = numeric::powr(Num(C65), 2, 1);
    const Num C79 = numeric::powr(Num(C65), 4, 1);
    const Num C80 = 0.51984209978974632953 * C77;
    const Num C81 = C66 + C72;
    const Num C82 = C66 + C73;
    const Num C83 = C74 + 1.;
    const Num C84 = C69 / 0.7876233178997432505284;
    const Num C85 = C70 / 0.7876233178997432505284;
    const Num C86 = C71 / 0.7876233178997432505284;
    const Num C87 = C78 / C76;
    const Num C88 = numeric::powr(Num(C75), 2, 1);
    const Num C89 = numeric::powr(Num(C75), 3, 1);
    const Num C90 = numeric::powr(Num(C75), 4, 1);
    const Num C91 = 3.5876 * C88;
    const Num C92 = 3.6231 * C88;
    const Num C93 = 6.1977 * C88;
    const Num C94 = 7.5957 * C89;
    const Num C95 = 10.357 * C89;
    const Num C96 = 14.1189 * C89;
    const Num C97 = C83 * C54;
    const Num C98 = C87 + 1.;
    const Num C99 = C88 + 0.11125;
    const Num C100 = C88 + 0.20548;
    const Num C101 = C88 + 0.2137;
    const Num C102 = numeric::powr(Num(C81), 2, 3);
    const Num C103 = numeric::powr(Num(C81), 4, 3);
    const Num C104 = numeric::powr(Num(C82), 2, 3);
    const Num C105 = numeric::powr(Num(C82), 4, 3);
    const Num C106 = C100 * C88;
    const Num C107 = C101 * C88;
    const Num C108 = C98 * C97;
    const Num C109 = C99 * C88;
    const Num C110 = C102 + C104;
    const Num C111 = C103 + C105;
    const Num C112 = C94 + C91;
    const Num C113 = C95 + C92;
    const Num C114 = C96 + C93;
    const Num C115 = 0.5 * C110;
    const Num C116 = C110 * C68;
    const Num C117 = C112 + C85;
    const Num C118 = C113 + C84;
    const Num C119 = C114 + C86;
    const Num C120 = C111 - 2.;
    const Num C121 = numeric::powr(Num(C110), 2, 1);
    const Num C122 = 0.99234319760992796415 * C116;
    const Num C123 = C121 * C115;
    const Num C124 = C117 + 0.49294;
    const Num C125 = C118 + 0.49671;
    const Num C126 = C119 + 0.62517;
    const Num C127 = 0.77726727174137237586e-2 * C123;
    const Num C128 = 0.0310907 * C126;
    const Num C129 = 0.0337738 * C125;
    const Num C130 = 0.0621814 * C124;
    const Num C131 = C90 * C124;
    const Num C132 = C90 * C125;
    const Num C133 = C90 * C126;
    const Num C134 = C122 + C58;
    const Num C135 = C132 * C61;
    const Num C136 = C90 / C128;
    const Num C137 = C90 / C129;
    const Num C138 = C90 / C130;
    const Num C139 = numeric::powr(Num(C134), 2, 1);
    const Num C140 = numeric::log1p(Num(C136));
    const Num C141 = numeric::log1p(Num(C137));
    const Num C142 = numeric::log1p(Num(C138));
    const Num C143 = C140 * C128;
    const Num C144 = C141 * C129;
    const Num C145 = C142 * C130;
    const Num C146 = C106 * C143;
    const Num C147 = C107 * C145;
    const Num C148 = C109 * C144;
    const Num C149 = C120 * C148;
    const Num C150 = C146 / C133;
    const Num C151 = C147 / C131;
    const Num C152 = C108 * C149;
    const Num C153 = C151 - C150;
    const Num C154 = C153 * C120;
    const Num C155 = C152 / C135;
    const Num C156 = C154 * C79;
    const Num C157 = C155 - C151;
    const Num C158 = C156 / C80;
    const Num C159 = C157 + C158;
    const Num C160 = C159 / C127;
    const Num C161 = (-C160);
    const Num C162 = numeric::expm1(Num(C161));
    const Num C163 = C139 * C162;
    const Num C164 = 0.31090690869654895034e-1 * C163;
    const Num C165 = numeric::powr(Num(C163), 2, 1);
    const Num C166 = 0.96663105875244225331e-3 * C165;
    const Num C167 = C53 / C164;
    const Num C168 = C60 / C166;
    return 0.31090690869654895034e-1 * C55 * 0.25 * C123 *
           (numeric::log1p(Num(((1. / (C162 + 1.) + C167) + C168) - 1.)) -
            numeric::log(Num((C167 + C168) + 1.)));
}

/// PbeCorrelationOneSpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num PbeCorrelationOneSpin(const Num& rho, const Num& gammaGrad) noexcept {
    const Num C173 = 0.016681137650787305 * gammaGrad;
    const Num C174 = numeric::powr(Num(rho), 1, 6);
    const Num C175 = numeric::powr(Num(rho), 7, 6);
    const Num C176 = numeric::spin_tiny<Num>();
    const Num C177 = numeric::powr(Num(gammaGrad), 2, 1);
    const Num C178 = 0.0002782603533245138 * C177;
    const Num C179 = 1.57524663579948650103 * C175;
    const Num C180 = 3.3662 * C174;
    const Num C181 = C174 / 0.7876233178997432505284;
    const Num C182 = C179 + C176;
    const Num C183 = C180 / 0.7876233178997432505284;
    const Num C184 = numeric::powr(Num(C181), 2, 1);
    const Num C185 = numeric::powr(Num(C181), 3, 1);
    const Num C186 = numeric::powr(Num(C181), 4, 1);
    const Num C187 = 6.1977 * C184;
    const Num C188 = 14.1189 * C185;
    const Num C189 = C184 + 0.20548;
    const Num C190 = numeric::powr(Num(C182), 2, 1);
    const Num C191 = C189 * C184;
    const Num C192 = C188 + C187;
    const Num C193 = C192 + C183;
    const Num C194 = C193 + 0.62517;
    const Num C195 = 0.0310907 * C194;
    const Num C196 = C186 * C194;
    const Num C197 = 0.15545345434827447517e-1 * C196;
    const Num C198 = C186 / C195;
    const Num C199 = numeric::log1p(Num(C198));
    const Num C200 = C199 * C195;
    const Num C201 = C191 * C200;
    const Num C202 = C201 / C197;
    const Num C203 = numeric::expm1(Num(C202));
    const Num C204 = C190 * C203;
    const Num C205 = 0.31090690869654895034e-1 * C204;
    const Num C206 = numeric::powr(Num(C204), 2, 1);
    const Num C207 = 0.96663105875244225331e-3 * C206;
    const Num C208 = C173 / C205;
    const Num C209 = C178 / C207;
    return 0.15545345434827447517e-1 * rho *
           (numeric::log1p(Num(((1. / (C203 + 1.) + C208) + C209) - 1.)) -
            numeric::log(Num((C208 + C209) + 1.)));
}

} // namespace excgrid::generated
