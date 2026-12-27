#pragma once

// The functionals of the registry as plain functions of the spin quantities, for
// tests that look at one functional at one point.

#include "excgrid/kernel.hpp"

#include <array>
#include <cstddef>
#include <string_view>

namespace excgrid::test {

template <std::size_t kCount>
[[nodiscard]] PointInputs MakePoint(const std::array<double, kCount>& quantities) {
    PointInputs point;

    for (std::size_t i = 0; i < kCount; ++i)
    {
        point.Set(static_cast<Component>(i), quantities[i]);
    }

    return point;
}

[[nodiscard]] inline const XcFunctional& Functional(std::string_view name) {
    return *ResolveFunctional(name, ConsumerSupport{true}).value();
}

template <std::size_t kCount>
[[nodiscard]] XcKernelValue Value(std::string_view name,
                                  const std::array<double, kCount>& quantities) {
    PointResult result;
    static_cast<void>(Functional(name).EvaluatePoint(MakePoint(quantities), result));
    const auto& first = result.first;
    return {result.exc, first[0], first[1], first[2], first[3], first[4], first[5], first[6]};
}

template <std::size_t kCount>
void SecondDerivatives(std::string_view name,
                       const std::array<double, kCount>& quantities,
                       PointSecondDerivativeMatrix& matrix) {
    PointResult result;
    static_cast<void>(
        Functional(name).EvaluatePointMaterialising(MakePoint(quantities), result, matrix));
}

template <std::size_t kCount>
void ThirdDerivatives(std::string_view name,
                      const std::array<double, kCount>& quantities,
                      PointThirdDerivativeTensor& tensor) {
    PointResult result;
    static_cast<void>(Functional(name).EvaluatePointMaterialisingThirdDerivatives(
        MakePoint(quantities), result, tensor));
}

} // namespace excgrid::test

namespace excgrid {

inline XcKernelValue SlaterExchange(double rhoA, double rhoB) {
    return test::Value("slater", std::array{rhoA, rhoB});
}

inline void SlaterExchangeSecondDerivatives(double rhoA,
                                            double rhoB,
                                            PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("slater", std::array{rhoA, rhoB}, matrix);
}

inline void SlaterExchangeThirdDerivatives(double rhoA,
                                           double rhoB,
                                           PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("slater", std::array{rhoA, rhoB}, tensor);
}

inline XcKernelValue Vwn5Correlation(double rhoA, double rhoB) {
    return test::Value("vwn5", std::array{rhoA, rhoB});
}

inline void Vwn5CorrelationSecondDerivatives(double rhoA,
                                             double rhoB,
                                             PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("vwn5", std::array{rhoA, rhoB}, matrix);
}

inline void Vwn5CorrelationThirdDerivatives(double rhoA,
                                            double rhoB,
                                            PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("vwn5", std::array{rhoA, rhoB}, tensor);
}

inline XcKernelValue Vwn3Correlation(double rhoA, double rhoB) {
    return test::Value("vwn3", std::array{rhoA, rhoB});
}

inline void Vwn3CorrelationSecondDerivatives(double rhoA,
                                             double rhoB,
                                             PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("vwn3", std::array{rhoA, rhoB}, matrix);
}

inline void Vwn3CorrelationThirdDerivatives(double rhoA,
                                            double rhoB,
                                            PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("vwn3", std::array{rhoA, rhoB}, tensor);
}

inline XcKernelValue Pw92Correlation(double rhoA, double rhoB) {
    return test::Value("pw92", std::array{rhoA, rhoB});
}

inline void Pw92CorrelationSecondDerivatives(double rhoA,
                                             double rhoB,
                                             PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("pw92", std::array{rhoA, rhoB}, matrix);
}

inline void Pw92CorrelationThirdDerivatives(double rhoA,
                                            double rhoB,
                                            PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("pw92", std::array{rhoA, rhoB}, tensor);
}

inline XcKernelValue Becke88Exchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("becke88", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void Becke88ExchangeSecondDerivatives(double rhoA,
                                             double rhoB,
                                             double sigmaAa,
                                             double sigmaAb,
                                             double sigmaBb,
                                             PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("becke88", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void Becke88ExchangeThirdDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("becke88", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue Pw91Exchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("pw91_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void Pw91ExchangeSecondDerivatives(double rhoA,
                                          double rhoB,
                                          double sigmaAa,
                                          double sigmaAb,
                                          double sigmaBb,
                                          PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("pw91_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void Pw91ExchangeThirdDerivatives(double rhoA,
                                         double rhoB,
                                         double sigmaAa,
                                         double sigmaAb,
                                         double sigmaBb,
                                         PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("pw91_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue PbeExchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("pbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void PbeExchangeSecondDerivatives(double rhoA,
                                         double rhoB,
                                         double sigmaAa,
                                         double sigmaAb,
                                         double sigmaBb,
                                         PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("pbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void PbeExchangeThirdDerivatives(double rhoA,
                                        double rhoB,
                                        double sigmaAa,
                                        double sigmaAb,
                                        double sigmaBb,
                                        PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("pbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue RevPbeExchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("revpbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void RevPbeExchangeSecondDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("revpbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void RevPbeExchangeThirdDerivatives(double rhoA,
                                           double rhoB,
                                           double sigmaAa,
                                           double sigmaAb,
                                           double sigmaBb,
                                           PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("revpbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue RpbeExchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("rpbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void RpbeExchangeSecondDerivatives(double rhoA,
                                          double rhoB,
                                          double sigmaAa,
                                          double sigmaAb,
                                          double sigmaBb,
                                          PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("rpbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void RpbeExchangeThirdDerivatives(double rhoA,
                                         double rhoB,
                                         double sigmaAa,
                                         double sigmaAb,
                                         double sigmaBb,
                                         PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("rpbe_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue MPw91Exchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("mpw91_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void MPw91ExchangeSecondDerivatives(double rhoA,
                                           double rhoB,
                                           double sigmaAa,
                                           double sigmaAb,
                                           double sigmaBb,
                                           PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("mpw91_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void MPw91ExchangeThirdDerivatives(double rhoA,
                                          double rhoB,
                                          double sigmaAa,
                                          double sigmaAb,
                                          double sigmaBb,
                                          PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("mpw91_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue PbeSolExchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("pbesol_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void PbeSolExchangeSecondDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("pbesol_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void PbeSolExchangeThirdDerivatives(double rhoA,
                                           double rhoB,
                                           double sigmaAa,
                                           double sigmaAb,
                                           double sigmaBb,
                                           PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("pbesol_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue LypCorrelation(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("lyp", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void LypCorrelationSecondDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("lyp", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void LypCorrelationThirdDerivatives(double rhoA,
                                           double rhoB,
                                           double sigmaAa,
                                           double sigmaAb,
                                           double sigmaBb,
                                           PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("lyp", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue SrBecke88ExchangeW033(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("sr_becke88_w033", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void SrBecke88ExchangeW033SecondDerivatives(double rhoA,
                                                   double rhoB,
                                                   double sigmaAa,
                                                   double sigmaAb,
                                                   double sigmaBb,
                                                   PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives(
        "sr_becke88_w033", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void SrBecke88ExchangeW033ThirdDerivatives(double rhoA,
                                                  double rhoB,
                                                  double sigmaAa,
                                                  double sigmaAb,
                                                  double sigmaBb,
                                                  PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives(
        "sr_becke88_w033", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue PbeCorrelation(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("pbe_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void PbeCorrelationSecondDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("pbe_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void PbeCorrelationThirdDerivatives(double rhoA,
                                           double rhoB,
                                           double sigmaAa,
                                           double sigmaAb,
                                           double sigmaBb,
                                           PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("pbe_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue Pw91Correlation(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("pw91_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void Pw91CorrelationSecondDerivatives(double rhoA,
                                             double rhoB,
                                             double sigmaAa,
                                             double sigmaAb,
                                             double sigmaBb,
                                             PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("pw91_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void Pw91CorrelationThirdDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("pw91_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue P86Correlation(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    return test::Value("p86", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb});
}

inline void P86CorrelationSecondDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives("p86", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, matrix);
}

inline void P86CorrelationThirdDerivatives(double rhoA,
                                           double rhoB,
                                           double sigmaAa,
                                           double sigmaAb,
                                           double sigmaBb,
                                           PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives("p86", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb}, tensor);
}

inline XcKernelValue TauXExchange(double rhoA,
                                  double rhoB,
                                  double sigmaAa,
                                  double sigmaAb,
                                  double sigmaBb,
                                  double tauA,
                                  double tauB) {
    return test::Value("tau_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB});
}

inline void TauXExchangeSecondDerivatives(double rhoA,
                                          double rhoB,
                                          double sigmaAa,
                                          double sigmaAb,
                                          double sigmaBb,
                                          double tauA,
                                          double tauB,
                                          PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives(
        "tau_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, matrix);
}

inline void TauXExchangeThirdDerivatives(double rhoA,
                                         double rhoB,
                                         double sigmaAa,
                                         double sigmaAb,
                                         double sigmaBb,
                                         double tauA,
                                         double tauB,
                                         PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives(
        "tau_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, tensor);
}

inline XcKernelValue TpssExchange(double rhoA,
                                  double rhoB,
                                  double sigmaAa,
                                  double sigmaAb,
                                  double sigmaBb,
                                  double tauA,
                                  double tauB) {
    return test::Value("tpss_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB});
}

inline void TpssExchangeSecondDerivatives(double rhoA,
                                          double rhoB,
                                          double sigmaAa,
                                          double sigmaAb,
                                          double sigmaBb,
                                          double tauA,
                                          double tauB,
                                          PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives(
        "tpss_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, matrix);
}

inline void TpssExchangeThirdDerivatives(double rhoA,
                                         double rhoB,
                                         double sigmaAa,
                                         double sigmaAb,
                                         double sigmaBb,
                                         double tauA,
                                         double tauB,
                                         PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives(
        "tpss_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, tensor);
}

inline XcKernelValue TpssCorrelation(double rhoA,
                                     double rhoB,
                                     double sigmaAa,
                                     double sigmaAb,
                                     double sigmaBb,
                                     double tauA,
                                     double tauB) {
    return test::Value("tpss_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB});
}

inline void TpssCorrelationSecondDerivatives(double rhoA,
                                             double rhoB,
                                             double sigmaAa,
                                             double sigmaAb,
                                             double sigmaBb,
                                             double tauA,
                                             double tauB,
                                             PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives(
        "tpss_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, matrix);
}

inline void TpssCorrelationThirdDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            double tauA,
                                            double tauB,
                                            PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives(
        "tpss_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, tensor);
}

inline XcKernelValue R2ScanExchange(double rhoA,
                                    double rhoB,
                                    double sigmaAa,
                                    double sigmaAb,
                                    double sigmaBb,
                                    double tauA,
                                    double tauB) {
    return test::Value("r2scan_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB});
}

inline void R2ScanExchangeSecondDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            double tauA,
                                            double tauB,
                                            PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives(
        "r2scan_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, matrix);
}

inline void R2ScanExchangeThirdDerivatives(double rhoA,
                                           double rhoB,
                                           double sigmaAa,
                                           double sigmaAb,
                                           double sigmaBb,
                                           double tauA,
                                           double tauB,
                                           PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives(
        "r2scan_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, tensor);
}

inline XcKernelValue R2ScanCorrelation(double rhoA,
                                       double rhoB,
                                       double sigmaAa,
                                       double sigmaAb,
                                       double sigmaBb,
                                       double tauA,
                                       double tauB) {
    return test::Value("r2scan_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB});
}

inline void R2ScanCorrelationSecondDerivatives(double rhoA,
                                               double rhoB,
                                               double sigmaAa,
                                               double sigmaAb,
                                               double sigmaBb,
                                               double tauA,
                                               double tauB,
                                               PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives(
        "r2scan_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, matrix);
}

inline void R2ScanCorrelationThirdDerivatives(double rhoA,
                                              double rhoB,
                                              double sigmaAa,
                                              double sigmaAb,
                                              double sigmaBb,
                                              double tauA,
                                              double tauB,
                                              PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives(
        "r2scan_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, tensor);
}

inline XcKernelValue ScanExchange(double rhoA,
                                  double rhoB,
                                  double sigmaAa,
                                  double sigmaAb,
                                  double sigmaBb,
                                  double tauA,
                                  double tauB) {
    return test::Value("scan_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB});
}

inline void ScanExchangeSecondDerivatives(double rhoA,
                                          double rhoB,
                                          double sigmaAa,
                                          double sigmaAb,
                                          double sigmaBb,
                                          double tauA,
                                          double tauB,
                                          PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives(
        "scan_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, matrix);
}

inline void ScanExchangeThirdDerivatives(double rhoA,
                                         double rhoB,
                                         double sigmaAa,
                                         double sigmaAb,
                                         double sigmaBb,
                                         double tauA,
                                         double tauB,
                                         PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives(
        "scan_x", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, tensor);
}

inline XcKernelValue ScanCorrelation(double rhoA,
                                     double rhoB,
                                     double sigmaAa,
                                     double sigmaAb,
                                     double sigmaBb,
                                     double tauA,
                                     double tauB) {
    return test::Value("scan_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB});
}

inline void ScanCorrelationSecondDerivatives(double rhoA,
                                             double rhoB,
                                             double sigmaAa,
                                             double sigmaAb,
                                             double sigmaBb,
                                             double tauA,
                                             double tauB,
                                             PointSecondDerivativeMatrix& matrix) {
    test::SecondDerivatives(
        "scan_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, matrix);
}

inline void ScanCorrelationThirdDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            double tauA,
                                            double tauB,
                                            PointThirdDerivativeTensor& tensor) {
    test::ThirdDerivatives(
        "scan_c", std::array{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB}, tensor);
}

} // namespace excgrid
