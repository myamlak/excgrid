#pragma once

/// \file
/// Packs of doubles: one type per instruction set, all with the same operations.
///
/// Every operation is an IEEE 754 operation with one correctly rounded result, or
/// works on bits. No operation is a fused multiply-add. Kernels written with packs
/// therefore return the same bits for every width and on the GPU, if the compiler
/// does not fuse a multiplication and an addition by itself (GCC and Clang:
/// `-ffp-contract=off`, NVCC: `--fmad=false`; MSVC does not do it by default).

#include "excgrid/vector/config.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

#if defined(__CUDACC__)
#include <cstring>
#else
#include <bit>
#endif

#if defined(EXCGRID_VECTOR_HAS_SSE2)
#include <immintrin.h>
#endif

#if defined(EXCGRID_VECTOR_HAS_NEON)
#include <arm_neon.h>
#endif

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

/// One double, for scalar code and for the GPU.
/// \ingroup excgrid-vector
struct ScalarPack {
    static constexpr std::size_t kWidth = 1; ///< Values per pack.
    using Mask = bool; ///< Result of a comparison.
    using Bits = std::uint64_t; ///< The values' bit patterns.

    double value; ///< The value.

    ScalarPack() = default;

    /// Copies one number into every place.
    /// \param number The number.
    EXCGRID_VECTOR_INLINE ScalarPack(double number) noexcept : value(number) {}

    /// Reads kWidth values; no alignment is needed.
    /// \param from The first value.
    /// \returns The pack.
    static EXCGRID_VECTOR_INLINE ScalarPack Load(const double* from) noexcept {
        return *from;
    }

    /// Writes kWidth values; no alignment is needed.
    /// \param to The place of the first value.
    EXCGRID_VECTOR_INLINE void Store(double* to) const noexcept {
        *to = value;
    }

    /// Writes the first count values; no alignment is needed.
    /// \param to The place of the first value.
    /// \param count The number of values, from 1 to kWidth.
    EXCGRID_VECTOR_INLINE void StorePartial(double* to, std::size_t count) const noexcept {
        if (count != 0) {
            *to = value;
        }
    }
};

#define EXCGRID_VECTOR_SCALAR_OPERATOR(OP)                                                         \
    EXCGRID_VECTOR_INLINE ScalarPack operator OP(ScalarPack a, ScalarPack b) noexcept {            \
        return a.value OP b.value;                                                                 \
    }
EXCGRID_VECTOR_SCALAR_OPERATOR(+)
EXCGRID_VECTOR_SCALAR_OPERATOR(-)
EXCGRID_VECTOR_SCALAR_OPERATOR(*)
EXCGRID_VECTOR_SCALAR_OPERATOR(/)
#undef EXCGRID_VECTOR_SCALAR_OPERATOR

EXCGRID_VECTOR_INLINE ScalarPack operator-(ScalarPack a) noexcept {
    return -a.value;
}

EXCGRID_VECTOR_INLINE bool operator<(ScalarPack a, ScalarPack b) noexcept {
    return a.value < b.value;
}

EXCGRID_VECTOR_INLINE ScalarPack Sqrt(ScalarPack a) noexcept {
    return ::sqrt(a.value);
}

EXCGRID_VECTOR_INLINE ScalarPack Abs(ScalarPack a) noexcept {
    return ::fabs(a.value);
}

EXCGRID_VECTOR_INLINE ScalarPack Select(bool condition, ScalarPack yes, ScalarPack no) noexcept {
    return condition ? yes : no;
}

EXCGRID_VECTOR_INLINE std::uint64_t ToBits(ScalarPack a) noexcept {
#if defined(__CUDACC__)
    std::uint64_t bits;
    memcpy(&bits, &a.value, sizeof bits);
    return bits;
#else
    return std::bit_cast<std::uint64_t>(a.value);
#endif
}

EXCGRID_VECTOR_INLINE ScalarPack FromBits(std::uint64_t bits) noexcept {
#if defined(__CUDACC__)
    double value;
    memcpy(&value, &bits, sizeof value);
    return value;
#else
    return std::bit_cast<double>(bits);
#endif
}

EXCGRID_VECTOR_INLINE std::uint64_t AddBits(std::uint64_t a, std::uint64_t b) noexcept {
    return a + b;
}

EXCGRID_VECTOR_INLINE std::uint64_t SubtractBits(std::uint64_t a, std::uint64_t b) noexcept {
    return a - b;
}

EXCGRID_VECTOR_INLINE std::uint64_t OrBits(std::uint64_t a, std::uint64_t b) noexcept {
    return a | b;
}

EXCGRID_VECTOR_INLINE std::uint64_t ToExponentField(std::uint64_t a) noexcept {
    return a << 52U;
}

EXCGRID_VECTOR_INLINE std::uint64_t FromExponentField(std::uint64_t a) noexcept {
    return a >> 52U;
}

EXCGRID_VECTOR_INLINE std::uint64_t BroadcastBits(ScalarPack /*type*/,
                                                  std::uint64_t bits) noexcept {
    return bits;
}

#if defined(EXCGRID_VECTOR_HAS_SSE2)

/// Two doubles in an SSE2 register.
/// \ingroup excgrid-vector
struct Sse2Pack {
    static constexpr std::size_t kWidth = 2; ///< Values per pack.
    using Mask = __m128d; ///< Result of a comparison.
    using Bits = __m128i; ///< The values' bit patterns.

    __m128d value; ///< The values.

    Sse2Pack() = default;

    /// Wraps a register.
    /// \param values The register.
    EXCGRID_VECTOR_INLINE Sse2Pack(__m128d values) noexcept : value(values) {}

    /// Copies one number into every place.
    /// \param number The number.
    EXCGRID_VECTOR_INLINE Sse2Pack(double number) noexcept : value(_mm_set1_pd(number)) {}

    /// Reads kWidth values; no alignment is needed.
    /// \param from The first value.
    /// \returns The pack.
    static EXCGRID_VECTOR_INLINE Sse2Pack Load(const double* from) noexcept {
        return _mm_loadu_pd(from);
    }

    /// Writes kWidth values; no alignment is needed.
    /// \param to The place of the first value.
    EXCGRID_VECTOR_INLINE void Store(double* to) const noexcept {
        _mm_storeu_pd(to, value);
    }

    /// Writes the first count values; no alignment is needed.
    /// \param to The place of the first value.
    /// \param count The number of values, from 1 to kWidth.
    EXCGRID_VECTOR_INLINE void StorePartial(double* to, std::size_t count) const noexcept {
        if (count >= 2) {
            _mm_storeu_pd(to, value);
        } else if (count != 0) {
            _mm_store_sd(to, value);
        }
    }
};

EXCGRID_VECTOR_INLINE Sse2Pack operator+(Sse2Pack a, Sse2Pack b) noexcept {
    return _mm_add_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Sse2Pack operator-(Sse2Pack a, Sse2Pack b) noexcept {
    return _mm_sub_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Sse2Pack operator*(Sse2Pack a, Sse2Pack b) noexcept {
    return _mm_mul_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Sse2Pack operator/(Sse2Pack a, Sse2Pack b) noexcept {
    return _mm_div_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Sse2Pack operator-(Sse2Pack a) noexcept {
    return _mm_xor_pd(a.value, _mm_set1_pd(-0.0));
}

EXCGRID_VECTOR_INLINE __m128d operator<(Sse2Pack a, Sse2Pack b) noexcept {
    return _mm_cmplt_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Sse2Pack Sqrt(Sse2Pack a) noexcept {
    return _mm_sqrt_pd(a.value);
}

EXCGRID_VECTOR_INLINE Sse2Pack Abs(Sse2Pack a) noexcept {
    return _mm_andnot_pd(_mm_set1_pd(-0.0), a.value);
}

EXCGRID_VECTOR_INLINE Sse2Pack Select(__m128d condition, Sse2Pack yes, Sse2Pack no) noexcept {
    return _mm_or_pd(_mm_and_pd(condition, yes.value), _mm_andnot_pd(condition, no.value));
}

EXCGRID_VECTOR_INLINE __m128i ToBits(Sse2Pack a) noexcept {
    return _mm_castpd_si128(a.value);
}

EXCGRID_VECTOR_INLINE Sse2Pack FromBits(__m128i bits) noexcept {
    return _mm_castsi128_pd(bits);
}

EXCGRID_VECTOR_INLINE __m128i AddBits(__m128i a, __m128i b) noexcept {
    return _mm_add_epi64(a, b);
}

EXCGRID_VECTOR_INLINE __m128i SubtractBits(__m128i a, __m128i b) noexcept {
    return _mm_sub_epi64(a, b);
}

EXCGRID_VECTOR_INLINE __m128i OrBits(__m128i a, __m128i b) noexcept {
    return _mm_or_si128(a, b);
}

EXCGRID_VECTOR_INLINE __m128i ToExponentField(__m128i a) noexcept {
    return _mm_slli_epi64(a, 52);
}

EXCGRID_VECTOR_INLINE __m128i FromExponentField(__m128i a) noexcept {
    return _mm_srli_epi64(a, 52);
}

EXCGRID_VECTOR_INLINE __m128i BroadcastBits(Sse2Pack /*type*/, std::uint64_t bits) noexcept {
    return _mm_set1_epi64x(static_cast<long long>(bits));
}

#endif

#if defined(EXCGRID_VECTOR_HAS_AVX2)

/// Four doubles in an AVX2 register.
/// \ingroup excgrid-vector
struct Avx2Pack {
    static constexpr std::size_t kWidth = 4; ///< Values per pack.
    using Mask = __m256d; ///< Result of a comparison.
    using Bits = __m256i; ///< The values' bit patterns.

    __m256d value; ///< The values.

    Avx2Pack() = default;

    /// Wraps a register.
    /// \param values The register.
    EXCGRID_VECTOR_INLINE Avx2Pack(__m256d values) noexcept : value(values) {}

    /// Copies one number into every place.
    /// \param number The number.
    EXCGRID_VECTOR_INLINE Avx2Pack(double number) noexcept : value(_mm256_set1_pd(number)) {}

    /// Reads kWidth values; no alignment is needed.
    /// \param from The first value.
    /// \returns The pack.
    static EXCGRID_VECTOR_INLINE Avx2Pack Load(const double* from) noexcept {
        return _mm256_loadu_pd(from);
    }

    /// Writes kWidth values; no alignment is needed.
    /// \param to The place of the first value.
    EXCGRID_VECTOR_INLINE void Store(double* to) const noexcept {
        _mm256_storeu_pd(to, value);
    }

    /// Writes the first count values; no alignment is needed.
    /// \param to The place of the first value.
    /// \param count The number of values, from 1 to kWidth.
    EXCGRID_VECTOR_INLINE void StorePartial(double* to, std::size_t count) const noexcept {
        if (count >= 4) {
            _mm256_storeu_pd(to, value);
        } else if (count != 0) {
            const __m256i mask = _mm256_setr_epi64x(count > 0 ? -1 : 0, count > 1 ? -1 : 0,
                                                    count > 2 ? -1 : 0, count > 3 ? -1 : 0);
            _mm256_maskstore_pd(to, mask, value);
        }
    }
};

EXCGRID_VECTOR_INLINE Avx2Pack operator+(Avx2Pack a, Avx2Pack b) noexcept {
    return _mm256_add_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Avx2Pack operator-(Avx2Pack a, Avx2Pack b) noexcept {
    return _mm256_sub_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Avx2Pack operator*(Avx2Pack a, Avx2Pack b) noexcept {
    return _mm256_mul_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Avx2Pack operator/(Avx2Pack a, Avx2Pack b) noexcept {
    return _mm256_div_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Avx2Pack operator-(Avx2Pack a) noexcept {
    return _mm256_xor_pd(a.value, _mm256_set1_pd(-0.0));
}

EXCGRID_VECTOR_INLINE __m256d operator<(Avx2Pack a, Avx2Pack b) noexcept {
    return _mm256_cmp_pd(a.value, b.value, _CMP_LT_OQ);
}

EXCGRID_VECTOR_INLINE Avx2Pack Sqrt(Avx2Pack a) noexcept {
    return _mm256_sqrt_pd(a.value);
}

EXCGRID_VECTOR_INLINE Avx2Pack Abs(Avx2Pack a) noexcept {
    return _mm256_andnot_pd(_mm256_set1_pd(-0.0), a.value);
}

EXCGRID_VECTOR_INLINE Avx2Pack Select(__m256d condition, Avx2Pack yes, Avx2Pack no) noexcept {
    return _mm256_blendv_pd(no.value, yes.value, condition);
}

EXCGRID_VECTOR_INLINE __m256i ToBits(Avx2Pack a) noexcept {
    return _mm256_castpd_si256(a.value);
}

EXCGRID_VECTOR_INLINE Avx2Pack FromBits(__m256i bits) noexcept {
    return _mm256_castsi256_pd(bits);
}

EXCGRID_VECTOR_INLINE __m256i AddBits(__m256i a, __m256i b) noexcept {
    return _mm256_add_epi64(a, b);
}

EXCGRID_VECTOR_INLINE __m256i SubtractBits(__m256i a, __m256i b) noexcept {
    return _mm256_sub_epi64(a, b);
}

EXCGRID_VECTOR_INLINE __m256i OrBits(__m256i a, __m256i b) noexcept {
    return _mm256_or_si256(a, b);
}

EXCGRID_VECTOR_INLINE __m256i ToExponentField(__m256i a) noexcept {
    return _mm256_slli_epi64(a, 52);
}

EXCGRID_VECTOR_INLINE __m256i FromExponentField(__m256i a) noexcept {
    return _mm256_srli_epi64(a, 52);
}

EXCGRID_VECTOR_INLINE __m256i BroadcastBits(Avx2Pack /*type*/, std::uint64_t bits) noexcept {
    return _mm256_set1_epi64x(static_cast<long long>(bits));
}

#endif

#if defined(EXCGRID_VECTOR_HAS_AVX512)

/// Eight doubles in an AVX-512 register; needs AVX-512F only.
/// \ingroup excgrid-vector
struct Avx512Pack {
    static constexpr std::size_t kWidth = 8; ///< Values per pack.
    using Mask = __mmask8; ///< Result of a comparison.
    using Bits = __m512i; ///< The values' bit patterns.

    __m512d value; ///< The values.

    Avx512Pack() = default;

    /// Wraps a register.
    /// \param values The register.
    EXCGRID_VECTOR_INLINE Avx512Pack(__m512d values) noexcept : value(values) {}

    /// Copies one number into every place.
    /// \param number The number.
    EXCGRID_VECTOR_INLINE Avx512Pack(double number) noexcept : value(_mm512_set1_pd(number)) {}

    /// Reads kWidth values; no alignment is needed.
    /// \param from The first value.
    /// \returns The pack.
    static EXCGRID_VECTOR_INLINE Avx512Pack Load(const double* from) noexcept {
        return _mm512_loadu_pd(from);
    }

    /// Writes kWidth values; no alignment is needed.
    /// \param to The place of the first value.
    EXCGRID_VECTOR_INLINE void Store(double* to) const noexcept {
        _mm512_storeu_pd(to, value);
    }

    /// Writes the first count values; no alignment is needed.
    /// \param to The place of the first value.
    /// \param count The number of values, from 1 to kWidth.
    EXCGRID_VECTOR_INLINE void StorePartial(double* to, std::size_t count) const noexcept {
        if (count >= 8) {
            _mm512_storeu_pd(to, value);
        } else if (count != 0) {
            const __mmask8 mask = static_cast<__mmask8>((1U << count) - 1U);
            _mm512_mask_storeu_pd(to, mask, value);
        }
    }
};

EXCGRID_VECTOR_INLINE Avx512Pack operator+(Avx512Pack a, Avx512Pack b) noexcept {
    return _mm512_add_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Avx512Pack operator-(Avx512Pack a, Avx512Pack b) noexcept {
    return _mm512_sub_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Avx512Pack operator*(Avx512Pack a, Avx512Pack b) noexcept {
    return _mm512_mul_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Avx512Pack operator/(Avx512Pack a, Avx512Pack b) noexcept {
    return _mm512_div_pd(a.value, b.value);
}

EXCGRID_VECTOR_INLINE Avx512Pack operator-(Avx512Pack a) noexcept {
    return _mm512_castsi512_pd(
        _mm512_xor_si512(_mm512_castpd_si512(a.value), _mm512_set1_epi64(INT64_MIN)));
}

EXCGRID_VECTOR_INLINE __mmask8 operator<(Avx512Pack a, Avx512Pack b) noexcept {
    return _mm512_cmp_pd_mask(a.value, b.value, _CMP_LT_OQ);
}

EXCGRID_VECTOR_INLINE Avx512Pack Sqrt(Avx512Pack a) noexcept {
    return _mm512_sqrt_pd(a.value);
}

EXCGRID_VECTOR_INLINE Avx512Pack Abs(Avx512Pack a) noexcept {
    return _mm512_abs_pd(a.value);
}

EXCGRID_VECTOR_INLINE Avx512Pack Select(__mmask8 condition,
                                        Avx512Pack yes,
                                        Avx512Pack no) noexcept {
    return _mm512_mask_blend_pd(condition, no.value, yes.value);
}

EXCGRID_VECTOR_INLINE __m512i ToBits(Avx512Pack a) noexcept {
    return _mm512_castpd_si512(a.value);
}

EXCGRID_VECTOR_INLINE Avx512Pack FromBits(__m512i bits) noexcept {
    return _mm512_castsi512_pd(bits);
}

EXCGRID_VECTOR_INLINE __m512i AddBits(__m512i a, __m512i b) noexcept {
    return _mm512_add_epi64(a, b);
}

EXCGRID_VECTOR_INLINE __m512i SubtractBits(__m512i a, __m512i b) noexcept {
    return _mm512_sub_epi64(a, b);
}

EXCGRID_VECTOR_INLINE __m512i OrBits(__m512i a, __m512i b) noexcept {
    return _mm512_or_si512(a, b);
}

EXCGRID_VECTOR_INLINE __m512i ToExponentField(__m512i a) noexcept {
    return _mm512_slli_epi64(a, 52);
}

EXCGRID_VECTOR_INLINE __m512i FromExponentField(__m512i a) noexcept {
    return _mm512_srli_epi64(a, 52);
}

EXCGRID_VECTOR_INLINE __m512i BroadcastBits(Avx512Pack /*type*/, std::uint64_t bits) noexcept {
    return _mm512_set1_epi64(static_cast<long long>(bits));
}

#endif

#if defined(EXCGRID_VECTOR_HAS_NEON)

/// Two doubles in an Arm Advanced SIMD register.
/// \ingroup excgrid-vector
struct NeonPack {
    static constexpr std::size_t kWidth = 2; ///< Values per pack.
    using Mask = uint64x2_t; ///< Result of a comparison.
    using Bits = uint64x2_t; ///< The values' bit patterns.

    float64x2_t value; ///< The values.

    NeonPack() = default;

    /// Wraps a register.
    /// \param values The register.
    EXCGRID_VECTOR_INLINE NeonPack(float64x2_t values) noexcept : value(values) {}

    /// Copies one number into every place.
    /// \param number The number.
    EXCGRID_VECTOR_INLINE NeonPack(double number) noexcept : value(vdupq_n_f64(number)) {}

    /// Reads kWidth values; no alignment is needed.
    /// \param from The first value.
    /// \returns The pack.
    static EXCGRID_VECTOR_INLINE NeonPack Load(const double* from) noexcept {
        return vld1q_f64(from);
    }

    /// Writes kWidth values; no alignment is needed.
    /// \param to The place of the first value.
    EXCGRID_VECTOR_INLINE void Store(double* to) const noexcept {
        vst1q_f64(to, value);
    }

    /// Writes the first count values; no alignment is needed.
    /// \param to The place of the first value.
    /// \param count The number of values, from 1 to kWidth.
    EXCGRID_VECTOR_INLINE void StorePartial(double* to, std::size_t count) const noexcept {
        if (count >= 2) {
            vst1q_f64(to, value);
        } else if (count != 0) {
            to[0] = vgetq_lane_f64(value, 0);
        }
    }
};

EXCGRID_VECTOR_INLINE NeonPack operator+(NeonPack a, NeonPack b) noexcept {
    return vaddq_f64(a.value, b.value);
}

EXCGRID_VECTOR_INLINE NeonPack operator-(NeonPack a, NeonPack b) noexcept {
    return vsubq_f64(a.value, b.value);
}

EXCGRID_VECTOR_INLINE NeonPack operator*(NeonPack a, NeonPack b) noexcept {
    return vmulq_f64(a.value, b.value);
}

EXCGRID_VECTOR_INLINE NeonPack operator/(NeonPack a, NeonPack b) noexcept {
    return vdivq_f64(a.value, b.value);
}

EXCGRID_VECTOR_INLINE NeonPack operator-(NeonPack a) noexcept {
    return vnegq_f64(a.value);
}

EXCGRID_VECTOR_INLINE uint64x2_t operator<(NeonPack a, NeonPack b) noexcept {
    return vcltq_f64(a.value, b.value);
}

EXCGRID_VECTOR_INLINE NeonPack Sqrt(NeonPack a) noexcept {
    return vsqrtq_f64(a.value);
}

EXCGRID_VECTOR_INLINE NeonPack Abs(NeonPack a) noexcept {
    return vabsq_f64(a.value);
}

EXCGRID_VECTOR_INLINE NeonPack Select(uint64x2_t condition, NeonPack yes, NeonPack no) noexcept {
    return vbslq_f64(condition, yes.value, no.value);
}

EXCGRID_VECTOR_INLINE uint64x2_t ToBits(NeonPack a) noexcept {
    return vreinterpretq_u64_f64(a.value);
}

EXCGRID_VECTOR_INLINE NeonPack FromBits(uint64x2_t bits) noexcept {
    return vreinterpretq_f64_u64(bits);
}

EXCGRID_VECTOR_INLINE uint64x2_t AddBits(uint64x2_t a, uint64x2_t b) noexcept {
    return vaddq_u64(a, b);
}

EXCGRID_VECTOR_INLINE uint64x2_t SubtractBits(uint64x2_t a, uint64x2_t b) noexcept {
    return vsubq_u64(a, b);
}

EXCGRID_VECTOR_INLINE uint64x2_t OrBits(uint64x2_t a, uint64x2_t b) noexcept {
    return vorrq_u64(a, b);
}

EXCGRID_VECTOR_INLINE uint64x2_t ToExponentField(uint64x2_t a) noexcept {
    return vshlq_n_u64(a, 52);
}

EXCGRID_VECTOR_INLINE uint64x2_t FromExponentField(uint64x2_t a) noexcept {
    return vshrq_n_u64(a, 52);
}

EXCGRID_VECTOR_INLINE uint64x2_t BroadcastBits(NeonPack /*type*/, std::uint64_t bits) noexcept {
    return vdupq_n_u64(bits);
}

#endif

/// The widest pack of the instruction set this file is compiled for.
/// \ingroup excgrid-vector
#if defined(EXCGRID_VECTOR_HAS_AVX512)
using NativePack = Avx512Pack;
#elif defined(EXCGRID_VECTOR_HAS_AVX2)
using NativePack = Avx2Pack;
#elif defined(EXCGRID_VECTOR_HAS_SSE2)
using NativePack = Sse2Pack;
#elif defined(EXCGRID_VECTOR_HAS_NEON)
using NativePack = NeonPack;
#else
using NativePack = ScalarPack;
#endif

/// The larger of two values; a first value that is not a number is returned.
/// \param a The first value.
/// \param b The second value, returned as well when \p a is not a number.
/// \returns The larger value.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T Max(T a, T b) noexcept {
    return Select(a < b, b, a);
}

/// The smaller of two values; a first value that is not a number is returned.
/// \param a The first value.
/// \param b The second value, returned as well when \p a is not a number.
/// \returns The smaller value.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T Min(T a, T b) noexcept {
    return Select(b < a, b, a);
}

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
