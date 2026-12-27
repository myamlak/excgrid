// Directed-rounding MPFR backend primitive tests.

#include "excgrid/interval/certified_math.hpp"
#include "excgrid/interval/taylor2.hpp"

#include <cmath>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>

#include <gtest/gtest.h>

#ifndef EXCGRID_HAS_MPFR
#define EXCGRID_HAS_MPFR 0
#endif

#ifndef EXCGRID_GENERATED_DIR
#define EXCGRID_GENERATED_DIR ""
#endif

namespace {

using excgrid::numeric::detail::CheckedSubMul;
using excgrid::numeric::detail::MpfrDirectedBackend;
using excgrid::numeric::detail::UnaryOp;

TEST(XcMpfrBackend, ExactSpecialValuesAreEnclosed) {
    const auto* backend = MpfrDirectedBackend();
#if EXCGRID_HAS_MPFR
    ASSERT_NE(backend, nullptr);
    EXPECT_TRUE(backend->correctlyRounded);
    EXPECT_GT(backend->precisionBits, 0U);
    EXPECT_NE(backend->id, nullptr);
    EXPECT_NE(backend->version, nullptr);
    double lo = 0.0;
    double hi = 0.0;
    ASSERT_TRUE(backend->unaryBounds(UnaryOp::kExp, 0.0, lo, hi));
    EXPECT_LE(lo, 1.0);
    EXPECT_GE(hi, 1.0);
    ASSERT_TRUE(backend->unaryBounds(UnaryOp::kLog, 1.0, lo, hi));
    EXPECT_LE(lo, 0.0);
    EXPECT_GE(hi, 0.0);
    ASSERT_TRUE(backend->unaryBounds(UnaryOp::kExpm1, 0.0, lo, hi));
    EXPECT_LE(lo, 0.0);
    EXPECT_GE(hi, 0.0);
    ASSERT_TRUE(backend->unaryBounds(UnaryOp::kAtan, 0.0, lo, hi));
    EXPECT_LE(lo, 0.0);
    EXPECT_GE(hi, 0.0);
    ASSERT_TRUE(backend->unaryBounds(UnaryOp::kSqrt, 4.0, lo, hi));
    EXPECT_LE(lo, 2.0);
    EXPECT_GE(hi, 2.0);
    ASSERT_TRUE(backend->rationalPowerBounds(8.0, 1, 3, lo, hi));
    EXPECT_LE(lo, 2.0);
    EXPECT_GE(hi, 2.0);
    ASSERT_TRUE(backend->realPowerBounds(2.0, 0.5, lo, hi));
    EXPECT_LE(lo, std::sqrt(2.0));
    EXPECT_GE(hi, std::sqrt(2.0));
#else
    EXPECT_EQ(backend, nullptr);
#endif
}

TEST(XcMpfrBackend, RejectsInvalidUnaryDomains) {
    const auto* backend = MpfrDirectedBackend();
#if EXCGRID_HAS_MPFR
    ASSERT_NE(backend, nullptr);
    double lo = 0.0;
    double hi = 0.0;
    EXPECT_FALSE(backend->unaryBounds(UnaryOp::kLog, 0.0, lo, hi));
    EXPECT_FALSE(backend->unaryBounds(UnaryOp::kLog1p, -1.0, lo, hi));
    EXPECT_FALSE(backend->unaryBounds(UnaryOp::kSqrt, -1.0, lo, hi));
    EXPECT_FALSE(backend->unaryBounds(UnaryOp::kExp, std::numeric_limits<double>::infinity(), lo,
                                      hi));
    EXPECT_FALSE(backend->rationalPowerBounds(0.0, 1, 2, lo, hi));
    EXPECT_FALSE(backend->rationalPowerBounds(2.0, 1, 0, lo, hi));
#else
    EXPECT_EQ(backend, nullptr);
#endif
}

TEST(XcMpfrBackend, RationalBoundsEncloseExactNonDyadicRatios) {
    const auto* backend = MpfrDirectedBackend();
#if EXCGRID_HAS_MPFR
    ASSERT_NE(backend, nullptr);
    double lo = 0.0;
    double hi = 0.0;
    ASSERT_TRUE(backend->rationalBounds(-8, 5, lo, hi));
    EXPECT_LE(lo, -1.6L);
    EXPECT_GE(hi, -1.6L);
    EXPECT_LT(lo, hi);
    ASSERT_TRUE(backend->rationalBounds(-1, 6, lo, hi));
    EXPECT_LE(lo, -1.0L / 6.0L);
    EXPECT_GE(hi, -1.0L / 6.0L);
    EXPECT_LT(lo, hi);
    // (-19)/5 is the case where a half-ULP double bracket collapses to the
    // rounded value -3.8 and excludes the exact rational.
    ASSERT_TRUE(backend->rationalBounds(-19, 5, lo, hi));
    EXPECT_LE(lo, -3.8L);
    EXPECT_GE(hi, -3.8L);
    EXPECT_LT(lo, hi);
#else
    EXPECT_EQ(backend, nullptr);
#endif
}

TEST(XcMpfrBackend, CheckedSubMulRejectsOverflow) {
    std::int64_t out = 0;
    EXPECT_TRUE(CheckedSubMul(7, 2, 6, out));
    EXPECT_EQ(out, -5);
    EXPECT_TRUE(CheckedSubMul(1, 2, 6, out));
    EXPECT_EQ(out, -11);
    EXPECT_FALSE(CheckedSubMul(std::numeric_limits<std::int64_t>::min(), 2, 1, out));
    EXPECT_FALSE(CheckedSubMul(std::numeric_limits<std::int64_t>::max(), 2, -1, out));
    EXPECT_FALSE(CheckedSubMul(7, 2, std::numeric_limits<std::int64_t>::max(), out));
}

TEST(XcMpfrBackend, RationalPowersUseExactExponentRatios) {
    const auto* backend = MpfrDirectedBackend();
#if EXCGRID_HAS_MPFR
    ASSERT_NE(backend, nullptr);
    double lo = 0.0;
    double hi = 0.0;
    ASSERT_TRUE(backend->rationalPowerBounds(2.0, -1, 6, lo, hi));
    const long double expected = std::pow(2.0L, -1.0L / 6.0L);
    const long double tol = 1e-14L * std::max(1.0L, expected);
    EXPECT_LE(static_cast<long double>(lo), expected + tol);
    EXPECT_GE(static_cast<long double>(hi), expected - tol);
    ASSERT_TRUE(backend->rationalPowerBounds(0.5, 7, 6, lo, hi));
    const long double expectedSecond = std::pow(0.5L, 7.0L / 6.0L);
    const long double tolSecond = 1e-14L * std::max(1.0L, expectedSecond);
    EXPECT_LE(static_cast<long double>(lo), expectedSecond + tolSecond);
    EXPECT_GE(static_cast<long double>(hi), expectedSecond - tolSecond);
#else
    EXPECT_EQ(backend, nullptr);
#endif
}

} // namespace

TEST(XcGeneratedInterval, ScalarLiteralsAreWrappedForTemplatedEvaluation) {
    const std::string directory(EXCGRID_GENERATED_DIR);
    if (directory.empty())
    {
        return;
    }
    std::ifstream file(directory + "/lda_energy.hpp");
    ASSERT_TRUE(file.is_open());
    const std::string text((std::istreambuf_iterator<char>(file)),
                           std::istreambuf_iterator<char>());
    EXPECT_NE(text.find("numeric::sqrt(Num(0.378469910464e2))"), std::string::npos);
    EXPECT_NE(text.find("numeric::sqrt(Num(0.00002016e2))"), std::string::npos);
    EXPECT_EQ(text.find("numeric::sqrt(0.378469910464e2)"), std::string::npos);
    EXPECT_EQ(text.find("numeric::sqrt(0.00002016e2)"), std::string::npos);
}
