#pragma once

/// \file
/// Compiler and instruction-set macros of the header-only kernels.

/// \defgroup excgrid-vector Header-only vector kernels
///
/// Functionals as C++ templates: one source for every vector width and for the
/// GPU, with derivatives up to the third order.

// Define EXCGRID_VECTOR_PLAIN_INLINE before the first include to leave inlining to the
// compiler. The code is slower and compiles faster, for instance for a debug build.
#if defined(__CUDACC__)
#define EXCGRID_VECTOR_INLINE __host__ __device__ __forceinline__
#elif defined(EXCGRID_VECTOR_PLAIN_INLINE)
#define EXCGRID_VECTOR_INLINE inline
#elif defined(_MSC_VER) && !defined(__clang__)
#define EXCGRID_VECTOR_INLINE __forceinline
#else
#define EXCGRID_VECTOR_INLINE inline __attribute__((always_inline))
#endif

// Visual C++ warns when it leaves a call of a __forceinline function in place.
#if defined(_MSC_VER) && !defined(__clang__)
#pragma warning(disable : 4714)
#endif

// A device compiler sees the scalar pack only.
#if !defined(__CUDACC__)
#if defined(__AVX512F__)
#define EXCGRID_VECTOR_HAS_AVX512 1
#endif
#if defined(__AVX2__)
#define EXCGRID_VECTOR_HAS_AVX2 1
#endif
#if defined(__SSE2__) || defined(_M_X64)
#define EXCGRID_VECTOR_HAS_SSE2 1
#endif
#if defined(__aarch64__) || defined(_M_ARM64)
#define EXCGRID_VECTOR_HAS_NEON 1
#endif
#endif

// Two files of one program may be compiled for different instruction sets. The
// inline namespace keeps their functions apart, so that the linker never puts an
// AVX-512 function into a program part that runs on a processor without it.
#if defined(__CUDACC__)
#define EXCGRID_VECTOR_ABI device
#elif defined(EXCGRID_VECTOR_HAS_AVX512)
#define EXCGRID_VECTOR_ABI avx512
#elif defined(EXCGRID_VECTOR_HAS_AVX2)
#define EXCGRID_VECTOR_ABI avx2
#elif defined(EXCGRID_VECTOR_HAS_SSE2)
#define EXCGRID_VECTOR_ABI sse2
#elif defined(EXCGRID_VECTOR_HAS_NEON)
#define EXCGRID_VECTOR_ABI neon
#else
#define EXCGRID_VECTOR_ABI scalar
#endif

#if defined(EXCGRID_VECTOR_PLAIN_INLINE) && !defined(__CUDACC__)
#if defined(EXCGRID_VECTOR_HAS_AVX512)
#undef EXCGRID_VECTOR_ABI
#define EXCGRID_VECTOR_ABI plain_avx512
#elif defined(EXCGRID_VECTOR_HAS_AVX2)
#undef EXCGRID_VECTOR_ABI
#define EXCGRID_VECTOR_ABI plain_avx2
#else
#undef EXCGRID_VECTOR_ABI
#define EXCGRID_VECTOR_ABI plain
#endif
#endif
