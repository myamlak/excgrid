#pragma once

#include "excgrid/xc_export.h"

#include "excgrid/kernel.hpp"

namespace excgrid {

/// \defgroup excgrid-kernels The shipped kernel functions
///
/// The LDA and GGA kernels generated from one expression per functional: each
/// name's first-derivative kernel and its second-derivative tier, declared in
/// registry order, the tier of `Foo` being `FooSecondDerivatives`.
/// \{

/// Slater (Dirac) LDA exchange.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \returns The energy density and its spin-density derivatives.
/// \ingroup excgrid-kernels
XcKernelValue SlaterExchange(double rhoA, double rhoB);

/// VWN5 LDA correlation (the interpolation-V parametrization).
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \returns The energy density and its spin-density derivatives.
/// \ingroup excgrid-kernels
XcKernelValue Vwn5Correlation(double rhoA, double rhoB);

/// VWN3 LDA correlation (the RPA-parameter parametrization).
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \returns The energy density and its spin-density derivatives.
/// \ingroup excgrid-kernels
XcKernelValue Vwn3Correlation(double rhoA, double rhoB);

/// PW92 LDA correlation.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \returns The energy density and its spin-density derivatives.
/// \ingroup excgrid-kernels
XcKernelValue Pw92Correlation(double rhoA, double rhoB);

/// Becke 1988 GGA exchange.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue Becke88Exchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// Perdew-Wang 1991 GGA exchange.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue Pw91Exchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// Perdew-Burke-Ernzerhof 1996 GGA exchange.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue PbeExchange(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// revPBE GGA exchange.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue RevPbeExchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// RPBE (Hammer-Hansen-Norskov 1999) GGA exchange.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue RpbeExchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// mPW91 GGA exchange.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue MPw91Exchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// PBEsol GGA exchange.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue PbeSolExchange(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// Lee-Yang-Parr 1988 GGA correlation.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue LypCorrelation(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// Short-range Becke 1988 GGA exchange at omega = 0.33 bohr^-1 (Iikura, Tsuneda,
/// Yanai, Hirao 2001 with the Tawada attenuation function); spin-separable.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue SrBecke88ExchangeW033(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// Perdew-Burke-Ernzerhof 1996 GGA correlation.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue PbeCorrelation(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// Perdew-Wang 1991 GGA correlation.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue Pw91Correlation(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// Perdew 1986 GGA correlation.
/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \returns The energy density and its first derivatives.
/// \ingroup excgrid-kernels
XcKernelValue P86Correlation(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// \name The second-derivative tiers
///
/// One per functional, filling the contract's upper triangle over the
/// components that kernel reads, in identifier order; the matrix is left
/// untouched where the kernel's own guards do not answer.  A functional without
/// one has no declaration here.  These are the generated entry points under
/// XcFunctional::EvaluatePointMaterialising, which re-packs their matrix.  The
/// tau tier is not declared here: its kernel is wider than these pointer types.
/// \{
/// \ingroup excgrid-kernels

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param matrix Filled with the upper triangle over (rhoA, rhoB).
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void SlaterExchangeSecondDerivatives(double rhoA, double rhoB, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param matrix Filled with the upper triangle over (rhoA, rhoB).
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Vwn5CorrelationSecondDerivatives(double rhoA, double rhoB,
                                      PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param matrix Filled with the upper triangle over (rhoA, rhoB).
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Vwn3CorrelationSecondDerivatives(double rhoA, double rhoB,
                                      PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param matrix Filled with the upper triangle over (rhoA, rhoB).
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Pw92CorrelationSecondDerivatives(double rhoA, double rhoB,
                                      PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Becke88ExchangeSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                      double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Pw91ExchangeSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                   double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void PbeExchangeSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                  double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void RevPbeExchangeSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                     double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void RpbeExchangeSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                   double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void MPw91ExchangeSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                    double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void PbeSolExchangeSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                     double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void LypCorrelationSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                     double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void PbeCorrelationSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                     double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Pw91CorrelationSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                      double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void P86CorrelationSecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                     double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param matrix Filled with the upper triangle over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void SrBecke88ExchangeW033SecondDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                     double sigmaBb, PointSecondDerivativeMatrix& matrix);

/// \}
/// \ingroup excgrid-kernels

/// \name The third-derivative tiers
///
/// The 0.15.0 tranche: one per functional whose third-derivative evidence is
/// in this release.  Each fills the contract's symmetric upper simplex over the
/// components that kernel reads, in identifier order; every entry is assigned.
/// A functional outside the tranche has no declaration here and publishes an
/// empty ThirdDerivativeMask, so a request is refused by name.  These are the
/// generated entry points under
/// XcFunctional::EvaluatePointWithThirdDerivatives, which contracts them.
/// \{
/// \ingroup excgrid-kernels

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param tensor Filled with the upper simplex over (rhoA, rhoB).
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void SlaterExchangeThirdDerivatives(double rhoA, double rhoB,
                                    PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param tensor Filled with the upper simplex over (rhoA, rhoB).
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Vwn5CorrelationThirdDerivatives(double rhoA, double rhoB,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param tensor Filled with the upper simplex over (rhoA, rhoB).
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Vwn3CorrelationThirdDerivatives(double rhoA, double rhoB,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param tensor Filled with the upper simplex over (rhoA, rhoB).
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Pw92CorrelationThirdDerivatives(double rhoA, double rhoB,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Becke88ExchangeThirdDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                     double sigmaBb, PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void PbeExchangeThirdDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                 double sigmaBb, PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void PbeCorrelationThirdDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                    double sigmaBb, PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void LypCorrelationThirdDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                    double sigmaBb, PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void SrBecke88ExchangeW033ThirdDerivatives(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                     double sigmaBb, PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Pw91ExchangeThirdDerivatives(double rhoA, double rhoB, double sigmaAa,
                                     double sigmaAb, double sigmaBb,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void RevPbeExchangeThirdDerivatives(double rhoA, double rhoB, double sigmaAa,
                                     double sigmaAb, double sigmaBb,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void RpbeExchangeThirdDerivatives(double rhoA, double rhoB, double sigmaAa,
                                     double sigmaAb, double sigmaBb,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void MPw91ExchangeThirdDerivatives(double rhoA, double rhoB, double sigmaAa,
                                     double sigmaAb, double sigmaBb,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void PbeSolExchangeThirdDerivatives(double rhoA, double rhoB, double sigmaAa,
                                     double sigmaAb, double sigmaBb,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void Pw91CorrelationThirdDerivatives(double rhoA, double rhoB, double sigmaAa,
                                     double sigmaAb, double sigmaBb,
                                     PointThirdDerivativeTensor& tensor);

/// \param rhoA The alpha-spin density.
/// \param rhoB The beta-spin density.
/// \param sigmaAa grad(rhoA) . grad(rhoA).
/// \param sigmaAb grad(rhoA) . grad(rhoB).
/// \param sigmaBb grad(rhoB) . grad(rhoB).
/// \param tensor Filled with the upper simplex over rhoA..sigmaBb.
/// \ingroup excgrid-kernels
EXCGRID_XC_EXPORT void P86CorrelationThirdDerivatives(double rhoA, double rhoB, double sigmaAa,
                                     double sigmaAb, double sigmaBb,
                                     PointThirdDerivativeTensor& tensor);

/// \}
/// \ingroup excgrid-kernels

} // namespace excgrid
