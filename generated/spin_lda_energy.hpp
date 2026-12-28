// excgrid interval-tier source: spin-polarised LDA energy-density programs.
// Emitted by the TierInterval pass as generated/spin_lda_energy.hpp.

// Auto-generated file, do not modify
// Templated spin-polarised energy-density programs for the interval tier,
// emitted by the TierInterval pass from the monomialized energy expressions.
#pragma once

#include "excgrid/interval/taylor1.hpp"
#include "excgrid/interval/taylor2.hpp"

namespace excgrid::generated {

/// SlaterExchangeEnergySpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num SlaterExchangeEnergySpin(const Num& rhoA, const Num& rhoB) noexcept {
    return (-0.930525736349100025 *
            (numeric::powr(Num(rhoA), 4, 3) + numeric::powr(Num(rhoB), 4, 3)));
}

/// Vwn5CorrelationEnergySpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num Vwn5CorrelationEnergySpin(const Num& rhoA, const Num& rhoB) noexcept {
    const Num C59 = 2. * rhoB;
    const Num C60 = rhoA + rhoB;
    const Num C61 = rhoB / rhoA;
    const Num C62 = numeric::spin_guard<Num>();
    const Num C63 = numeric::sqrt(Num(0.223816694236e2));
    const Num C64 = numeric::sqrt(Num(0.378469910464e2));
    const Num C65 = numeric::sqrt(Num(0.507386806551e2));
    const Num C66 = C61 + 1.;
    const Num C67 = 1. - C61;
    const Num C68 = 1. - C62;
    const Num C69 = numeric::powr(Num(C60), 1, 6);
    const Num C70 = 0.10498 * C69;
    const Num C71 = 1.13107 * C69;
    const Num C72 = 3.72744 * C69;
    const Num C73 = 7.06042 * C69;
    const Num C74 = C63 * C69;
    const Num C75 = C64 * C69;
    const Num C76 = C65 * C69;
    const Num C77 = C69 / 0.7876233178997432505284;
    const Num C78 = C70 / 0.7876233178997432505284;
    const Num C79 = C71 / 0.7876233178997432505284;
    const Num C80 = C72 / 0.7876233178997432505284;
    const Num C81 = C73 / 0.7876233178997432505284;
    const Num C82 = numeric::powr(Num(C77), 2, 1);
    const Num C83 = 12.9352 * C82;
    const Num C84 = 13.0045 * C82;
    const Num C85 = 18.0578 * C82;
    const Num C86 = C79 + 2.;
    const Num C87 = C80 + 2.;
    const Num C88 = C81 + 2.;
    const Num C89 = numeric::log1p(Num(C78));
    const Num C90 = 0.7876233178997432505284 * C86;
    const Num C91 = 0.7876233178997432505284 * C87;
    const Num C92 = 0.7876233178997432505284 * C88;
    const Num C93 = 2. * C89;
    const Num C94 = C79 + C84;
    const Num C95 = C80 + C83;
    const Num C96 = C81 + C85;
    const Num C97 = C74 / C92;
    const Num C98 = C75 / C91;
    const Num C99 = C76 / C90;
    const Num C100 = numeric::log1p(Num(C94));
    const Num C101 = numeric::log1p(Num(C95));
    const Num C102 = numeric::log1p(Num(C96));
    const Num C103 = C93 - C101;
    const Num C104 = numeric::atan(Num(C97));
    const Num C105 = numeric::atan(Num(C98));
    const Num C106 = numeric::atan(Num(C99));
    const Num C107 = 7.03496 * C105;
    const Num C108 = 7.45488 * C105;
    const Num C109 = C107 / C64;
    const Num C110 = C108 / C64;
    const Num C111 = C103 + C109;
    const Num C112 = C110 - C101;
    const Num C113 = -0.3913066512 * C111;
    const Num C114 = C113 / 12.5549141492;
    const Num C115 = C112 - C114;
    const Num C116 = 0.0310907 * C115;
    return C60 *
           (C116 +
            (-0.16886863940389628574e-1 *
                 ((2.26214 * C106 / C65 - C100) -
                  -0.005382083488 *
                      ((2. * numeric::log1p(Num(0.0047584 * C69 / 0.7876233178997432505284)) -
                        C100) +
                       2.2431064 * C106 / C65) /
                      12.99914055888256) *
                 (numeric::powr(Num(C67), 2, 1) / numeric::powr(Num(C66), 2, 1) + 1.) *
                 (C67 / C66 + 1.) * C59 / (1.70992093416136561755 * C60) +
             (0.01554535 *
                  ((0.1412084e2 * C104 / C63 - C102) -
                   -2.2946365 *
                       ((2. * numeric::log1p(Num(0.325 * C69 / 0.7876233178997432505284)) - C102) +
                        0.1282084e2 * C104 / C63) /
                       15.8687885) -
              C116) *
                 numeric::powr(Num(C67), 4, 1) / numeric::powr(Num(C66), 4, 1)) *
                ((numeric::powr(Num(C68 + 2. * C62 / C66), 4, 3) +
                  numeric::powr(Num(C68 + C62 * C59 / C60), 4, 3)) -
                 2.) /
                0.51984209978974632953);
}

/// Vwn3CorrelationEnergySpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num Vwn3CorrelationEnergySpin(const Num& rhoA, const Num& rhoB) noexcept {
    const Num C118 = rhoA + rhoB;
    const Num C119 = numeric::spin_guard<Num>();
    const Num C120 = numeric::sqrt(Num(0.00002016e2));
    const Num C121 = numeric::sqrt(Num(0.0137284639e2));
    const Num C122 = 1. - C119;
    const Num C123 = numeric::powr(Num(C118), 1, 6);
    const Num C124 = 0.409286 * C123;
    const Num C125 = 13.072 * C123;
    const Num C126 = 20.1231 * C123;
    const Num C127 = C120 * C123;
    const Num C128 = C121 * C123;
    const Num C129 = C123 / 0.7876233178997432505284;
    const Num C130 = C124 / 0.7876233178997432505284;
    const Num C131 = C125 / 0.7876233178997432505284;
    const Num C132 = C126 / 0.7876233178997432505284;
    const Num C133 = numeric::powr(Num(C129), 2, 1);
    const Num C134 = 42.7198 * C133;
    const Num C135 = 101.578 * C133;
    const Num C136 = C131 + 2.;
    const Num C137 = C132 + 2.;
    const Num C138 = numeric::log1p(Num(C130));
    const Num C139 = 0.7876233178997432505284 * C136;
    const Num C140 = 0.7876233178997432505284 * C137;
    const Num C141 = 2. * C138;
    const Num C142 = C131 + C134;
    const Num C143 = C132 + C135;
    const Num C144 = C127 / C139;
    const Num C145 = C128 / C140;
    const Num C146 = numeric::log1p(Num(C142));
    const Num C147 = numeric::log1p(Num(C143));
    const Num C148 = C141 - C146;
    const Num C149 = numeric::atan(Num(C144));
    const Num C150 = numeric::atan(Num(C145));
    const Num C151 = 0.24506856e2 * C149;
    const Num C152 = 0.26144e2 * C149;
    const Num C153 = C151 / C120;
    const Num C154 = C152 / C120;
    const Num C155 = C148 + C153;
    const Num C156 = C154 - C146;
    const Num C157 = -0.5350186592e1 * C155;
    const Num C158 = C157 / 37.537128437796;
    const Num C159 = C156 - C158;
    const Num C160 = 0.0310907 * C159;
    return C118 * (C160 + (0.01554535 * ((0.402462e2 * C150 / C121 - C147) -
                                         -0.149573794914e2 *
                                             ((2. * numeric::log1p(Num(0.743294 * C123 /
                                                                       0.7876233178997432505284)) -
                                               C147) +
                                              0.37273024e2 * C150 / C121) /
                                             0.87173106479036e2) -
                           C160) *
                              ((numeric::powr(Num(C122 + 2. * C119 / (rhoB / rhoA + 1.)), 4, 3) +
                                numeric::powr(Num(C122 + C119 * 2. * rhoB / C118), 4, 3)) -
                               2.) /
                              0.51984209978974632953);
}

/// Pw92CorrelationEnergySpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num Pw92CorrelationEnergySpin(const Num& rhoA, const Num& rhoB) noexcept {
    const Num C162 = 2. * rhoB;
    const Num C163 = rhoA + rhoB;
    const Num C164 = rhoB / rhoA;
    const Num C165 = numeric::spin_guard<Num>();
    const Num C166 = 2. * C165;
    const Num C167 = C165 * C162;
    const Num C168 = C164 + 1.;
    const Num C169 = 1. - C164;
    const Num C170 = 1. - C165;
    const Num C171 = numeric::powr(Num(C163), 1, 6);
    const Num C172 = 0.88026 * C171;
    const Num C173 = 1.6382 * C171;
    const Num C174 = 3.3662 * C171;
    const Num C175 = C166 / C168;
    const Num C176 = C167 / C163;
    const Num C177 = C171 / 0.7876233178997432505284;
    const Num C178 = C170 + C175;
    const Num C179 = C170 + C176;
    const Num C180 = C172 / 0.7876233178997432505284;
    const Num C181 = C173 / 0.7876233178997432505284;
    const Num C182 = C174 / 0.7876233178997432505284;
    const Num C183 = numeric::powr(Num(C177), 2, 1);
    const Num C184 = numeric::powr(Num(C177), 3, 1);
    const Num C185 = numeric::powr(Num(C177), 4, 1);
    const Num C186 = 3.5876 * C183;
    const Num C187 = 3.6231 * C183;
    const Num C188 = 6.1977 * C183;
    const Num C189 = 7.5957 * C184;
    const Num C190 = 10.357 * C184;
    const Num C191 = 14.1189 * C184;
    const Num C192 = C183 + 0.2137;
    const Num C193 = numeric::powr(Num(C178), 4, 3);
    const Num C194 = numeric::powr(Num(C179), 4, 3);
    const Num C195 = C192 * C183;
    const Num C196 = C189 + C186;
    const Num C197 = C190 + C187;
    const Num C198 = C191 + C188;
    const Num C199 = C193 + C194;
    const Num C200 = C196 + C181;
    const Num C201 = C197 + C180;
    const Num C202 = C198 + C182;
    const Num C203 = C199 - 2.;
    const Num C204 = C200 + 0.49294;
    const Num C205 = C201 + 0.49671;
    const Num C206 = C202 + 0.62517;
    const Num C207 = 0.03109 * C206;
    const Num C208 = 0.033774 * C205;
    const Num C209 = 0.062182 * C204;
    const Num C210 = C185 * C204;
    const Num C211 = C185 / C209;
    const Num C212 = numeric::log1p(Num(C211));
    const Num C213 = C212 * C209;
    const Num C214 = C195 * C213;
    const Num C215 = C214 / C210;
    return C163 * (((numeric::powr(Num(C169), 2, 1) / numeric::powr(Num(C168), 2, 1) + 1.) *
                        (C169 / C168 + 1.) * C162 * C203 * (C183 + 0.11125) * C183 *
                        numeric::log1p(Num(C185 / C208)) * C208 /
                        (C185 * C205 * 0.88888888888888888888 * C163) -
                    C215) +
                   (C215 - (C183 + 0.20548) * C183 * numeric::log1p(Num(C185 / C207)) * C207 /
                               (C185 * C206)) *
                       C203 * numeric::powr(Num(C169), 4, 1) /
                       (0.51984209978974632953 * numeric::powr(Num(C168), 4, 1)));
}

/// SvwnEnergySpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num SvwnEnergySpin(const Num& rhoA, const Num& rhoB) noexcept {
    const Num C217 = 2. * rhoB;
    const Num C218 = rhoA + rhoB;
    const Num C219 = rhoB / rhoA;
    const Num C220 = numeric::spin_guard<Num>();
    const Num C221 = numeric::sqrt(Num(0.223816694236e2));
    const Num C222 = numeric::sqrt(Num(0.378469910464e2));
    const Num C223 = numeric::sqrt(Num(0.507386806551e2));
    const Num C224 = C219 + 1.;
    const Num C225 = 1. - C219;
    const Num C226 = 1. - C220;
    const Num C227 = numeric::powr(Num(C218), 1, 6);
    const Num C228 = 0.10498 * C227;
    const Num C229 = 1.13107 * C227;
    const Num C230 = 3.72744 * C227;
    const Num C231 = 7.06042 * C227;
    const Num C232 = C221 * C227;
    const Num C233 = C222 * C227;
    const Num C234 = C223 * C227;
    const Num C235 = C227 / 0.7876233178997432505284;
    const Num C236 = C228 / 0.7876233178997432505284;
    const Num C237 = C229 / 0.7876233178997432505284;
    const Num C238 = C230 / 0.7876233178997432505284;
    const Num C239 = C231 / 0.7876233178997432505284;
    const Num C240 = numeric::powr(Num(C235), 2, 1);
    const Num C241 = 12.9352 * C240;
    const Num C242 = 13.0045 * C240;
    const Num C243 = 18.0578 * C240;
    const Num C244 = C237 + 2.;
    const Num C245 = C238 + 2.;
    const Num C246 = C239 + 2.;
    const Num C247 = numeric::log1p(Num(C236));
    const Num C248 = 0.7876233178997432505284 * C244;
    const Num C249 = 0.7876233178997432505284 * C245;
    const Num C250 = 0.7876233178997432505284 * C246;
    const Num C251 = 2. * C247;
    const Num C252 = C237 + C242;
    const Num C253 = C238 + C241;
    const Num C254 = C239 + C243;
    const Num C255 = C232 / C250;
    const Num C256 = C233 / C249;
    const Num C257 = C234 / C248;
    const Num C258 = numeric::log1p(Num(C252));
    const Num C259 = numeric::log1p(Num(C253));
    const Num C260 = numeric::log1p(Num(C254));
    const Num C261 = C251 - C259;
    const Num C262 = numeric::atan(Num(C255));
    const Num C263 = numeric::atan(Num(C256));
    const Num C264 = numeric::atan(Num(C257));
    const Num C265 = 7.03496 * C263;
    const Num C266 = 7.45488 * C263;
    const Num C267 = C265 / C222;
    const Num C268 = C266 / C222;
    const Num C269 = C261 + C267;
    const Num C270 = C268 - C259;
    const Num C271 = -0.3913066512 * C269;
    const Num C272 = C271 / 12.5549141492;
    const Num C273 = C270 - C272;
    const Num C274 = 0.0310907 * C273;
    return C218 *
               (C274 +
                (-0.16886863940389628574e-1 *
                     ((2.26214 * C264 / C223 - C258) -
                      -0.005382083488 *
                          ((2. * numeric::log1p(Num(0.0047584 * C227 / 0.7876233178997432505284)) -
                            C258) +
                           2.2431064 * C264 / C223) /
                          12.99914055888256) *
                     (numeric::powr(Num(C225), 2, 1) / numeric::powr(Num(C224), 2, 1) + 1.) *
                     (C225 / C224 + 1.) * C217 / (1.70992093416136561755 * C218) +
                 (0.01554535 *
                      ((0.1412084e2 * C262 / C221 - C260) -
                       -2.2946365 *
                           ((2. * numeric::log1p(Num(0.325 * C227 / 0.7876233178997432505284)) -
                             C260) +
                            0.1282084e2 * C262 / C221) /
                           15.8687885) -
                  C274) *
                     numeric::powr(Num(C225), 4, 1) / numeric::powr(Num(C224), 4, 1)) *
                    ((numeric::powr(Num(C226 + 2. * C220 / C224), 4, 3) +
                      numeric::powr(Num(C226 + C220 * C217 / C218), 4, 3)) -
                     2.) /
                    0.51984209978974632953) -
           0.930525736349100025 * (numeric::powr(Num(rhoA), 4, 3) + numeric::powr(Num(rhoB), 4, 3));
}

/// Spw92EnergySpin energy density over any interval-tier number type.
template <class Num>
[[nodiscard]] inline Num Spw92EnergySpin(const Num& rhoA, const Num& rhoB) noexcept {
    const Num C276 = 2. * rhoB;
    const Num C277 = rhoA + rhoB;
    const Num C278 = rhoB / rhoA;
    const Num C279 = numeric::spin_guard<Num>();
    const Num C280 = 2. * C279;
    const Num C281 = C279 * C276;
    const Num C282 = C278 + 1.;
    const Num C283 = 1. - C278;
    const Num C284 = 1. - C279;
    const Num C285 = numeric::powr(Num(C277), 1, 6);
    const Num C286 = 0.88026 * C285;
    const Num C287 = 1.6382 * C285;
    const Num C288 = 3.3662 * C285;
    const Num C289 = C280 / C282;
    const Num C290 = C281 / C277;
    const Num C291 = C285 / 0.7876233178997432505284;
    const Num C292 = C284 + C289;
    const Num C293 = C284 + C290;
    const Num C294 = C286 / 0.7876233178997432505284;
    const Num C295 = C287 / 0.7876233178997432505284;
    const Num C296 = C288 / 0.7876233178997432505284;
    const Num C297 = numeric::powr(Num(C291), 2, 1);
    const Num C298 = numeric::powr(Num(C291), 3, 1);
    const Num C299 = numeric::powr(Num(C291), 4, 1);
    const Num C300 = 3.5876 * C297;
    const Num C301 = 3.6231 * C297;
    const Num C302 = 6.1977 * C297;
    const Num C303 = 7.5957 * C298;
    const Num C304 = 10.357 * C298;
    const Num C305 = 14.1189 * C298;
    const Num C306 = C297 + 0.2137;
    const Num C307 = numeric::powr(Num(C292), 4, 3);
    const Num C308 = numeric::powr(Num(C293), 4, 3);
    const Num C309 = C306 * C297;
    const Num C310 = C303 + C300;
    const Num C311 = C304 + C301;
    const Num C312 = C305 + C302;
    const Num C313 = C307 + C308;
    const Num C314 = C310 + C295;
    const Num C315 = C311 + C294;
    const Num C316 = C312 + C296;
    const Num C317 = C313 - 2.;
    const Num C318 = C314 + 0.49294;
    const Num C319 = C315 + 0.49671;
    const Num C320 = C316 + 0.62517;
    const Num C321 = 0.03109 * C320;
    const Num C322 = 0.033774 * C319;
    const Num C323 = 0.062182 * C318;
    const Num C324 = C299 * C318;
    const Num C325 = C299 / C323;
    const Num C326 = numeric::log1p(Num(C325));
    const Num C327 = C326 * C323;
    const Num C328 = C309 * C327;
    const Num C329 = C328 / C324;
    return C277 * (((numeric::powr(Num(C283), 2, 1) / numeric::powr(Num(C282), 2, 1) + 1.) *
                        (C283 / C282 + 1.) * C276 * C317 * (C297 + 0.11125) * C297 *
                        numeric::log1p(Num(C299 / C322)) * C322 /
                        (C299 * C319 * 0.88888888888888888888 * C277) -
                    C329) +
                   (C329 - (C297 + 0.20548) * C297 * numeric::log1p(Num(C299 / C321)) * C321 /
                               (C299 * C320)) *
                       C317 * numeric::powr(Num(C283), 4, 1) /
                       (0.51984209978974632953 * numeric::powr(Num(C282), 4, 1))) -
           0.930525736349100025 * (numeric::powr(Num(rhoA), 4, 3) + numeric::powr(Num(rhoB), 4, 3));
}

/// SlaterExchangeOneSpin energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num SlaterExchangeOneSpin(const Num& rho) noexcept {
    return (-0.930525736349100025 * numeric::powr(Num(rho), 4, 3));
}

/// Vwn5CorrelationOneSpin energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num Vwn5CorrelationOneSpin(const Num& rho) noexcept {
    const Num C332 = numeric::powr(Num(rho), 1, 6);
    const Num C333 = numeric::sqrt(Num(0.223816694236e2));
    const Num C334 = 7.06042 * C332;
    const Num C335 = C333 * C332;
    const Num C336 = C332 / 0.7876233178997432505284;
    const Num C337 = C334 / 0.7876233178997432505284;
    const Num C338 = numeric::powr(Num(C336), 2, 1);
    const Num C339 = 18.0578 * C338;
    const Num C340 = C337 + 2.;
    const Num C341 = 0.7876233178997432505284 * C340;
    const Num C342 = C337 + C339;
    const Num C343 = C335 / C341;
    const Num C344 = numeric::log1p(Num(C342));
    const Num C345 = numeric::atan(Num(C343));
    return rho * 0.01554535 *
           ((0.1412084e2 * C345 / C333 - C344) -
            -2.2946365 *
                ((2. * numeric::log1p(Num(0.325 * C332 / 0.7876233178997432505284)) - C344) +
                 0.1282084e2 * C345 / C333) /
                15.8687885);
}

/// Vwn3CorrelationOneSpin energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num Vwn3CorrelationOneSpin(const Num& rho) noexcept {
    const Num C347 = numeric::powr(Num(rho), 1, 6);
    const Num C348 = numeric::sqrt(Num(0.0137284639e2));
    const Num C349 = 20.1231 * C347;
    const Num C350 = C348 * C347;
    const Num C351 = C347 / 0.7876233178997432505284;
    const Num C352 = C349 / 0.7876233178997432505284;
    const Num C353 = numeric::powr(Num(C351), 2, 1);
    const Num C354 = 101.578 * C353;
    const Num C355 = C352 + 2.;
    const Num C356 = 0.7876233178997432505284 * C355;
    const Num C357 = C352 + C354;
    const Num C358 = C350 / C356;
    const Num C359 = numeric::log1p(Num(C357));
    const Num C360 = numeric::atan(Num(C358));
    return rho * 0.01554535 *
           ((0.402462e2 * C360 / C348 - C359) -
            -0.149573794914e2 *
                ((2. * numeric::log1p(Num(0.743294 * C347 / 0.7876233178997432505284)) - C359) +
                 0.37273024e2 * C360 / C348) /
                0.87173106479036e2);
}

/// Pw92CorrelationOneSpin energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num Pw92CorrelationOneSpin(const Num& rho) noexcept {
    const Num C362 = numeric::powr(Num(rho), 1, 6);
    const Num C363 = 3.3662 * C362;
    const Num C364 = C362 / 0.7876233178997432505284;
    const Num C365 = C363 / 0.7876233178997432505284;
    const Num C366 = numeric::powr(Num(C364), 2, 1);
    const Num C367 = numeric::powr(Num(C364), 3, 1);
    const Num C368 = numeric::powr(Num(C364), 4, 1);
    const Num C369 = 6.1977 * C366;
    const Num C370 = 14.1189 * C367;
    const Num C371 = C370 + C369;
    const Num C372 = C371 + C365;
    const Num C373 = C372 + 0.62517;
    const Num C374 = 0.03109 * C373;
    return (-rho * (C366 + 0.20548) * C366 * numeric::log1p(Num(C368 / C374)) * C374 /
            (C368 * C373));
}

/// SvwnOneSpin energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num SvwnOneSpin(const Num& rho) noexcept {
    const Num C376 = numeric::powr(Num(rho), 1, 6);
    const Num C377 = numeric::sqrt(Num(0.223816694236e2));
    const Num C378 = 7.06042 * C376;
    const Num C379 = C377 * C376;
    const Num C380 = C376 / 0.7876233178997432505284;
    const Num C381 = C378 / 0.7876233178997432505284;
    const Num C382 = numeric::powr(Num(C380), 2, 1);
    const Num C383 = 18.0578 * C382;
    const Num C384 = C381 + 2.;
    const Num C385 = 0.7876233178997432505284 * C384;
    const Num C386 = C381 + C383;
    const Num C387 = C379 / C385;
    const Num C388 = numeric::log1p(Num(C386));
    const Num C389 = numeric::atan(Num(C387));
    return rho * 0.01554535 *
               ((0.1412084e2 * C389 / C377 - C388) -
                -2.2946365 *
                    ((2. * numeric::log1p(Num(0.325 * C376 / 0.7876233178997432505284)) - C388) +
                     0.1282084e2 * C389 / C377) /
                    15.8687885) -
           0.930525736349100025 * numeric::powr(Num(rho), 4, 3);
}

/// Spw92OneSpin energy density over any interval-tier number type.
template <class Num> [[nodiscard]] inline Num Spw92OneSpin(const Num& rho) noexcept {
    const Num C391 = numeric::powr(Num(rho), 1, 6);
    const Num C392 = 3.3662 * C391;
    const Num C393 = C391 / 0.7876233178997432505284;
    const Num C394 = C392 / 0.7876233178997432505284;
    const Num C395 = numeric::powr(Num(C393), 2, 1);
    const Num C396 = numeric::powr(Num(C393), 3, 1);
    const Num C397 = numeric::powr(Num(C393), 4, 1);
    const Num C398 = 6.1977 * C395;
    const Num C399 = 14.1189 * C396;
    const Num C400 = C399 + C398;
    const Num C401 = C400 + C394;
    const Num C402 = C401 + 0.62517;
    const Num C403 = 0.03109 * C402;
    return (-rho * (C395 + 0.20548) * C395 * numeric::log1p(Num(C397 / C403)) * C403 /
                (C397 * C402) +
            0.930525736349100025 * numeric::powr(Num(rho), 4, 3));
}

} // namespace excgrid::generated
