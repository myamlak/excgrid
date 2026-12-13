#pragma once

/// \file
/// The host/device qualifier the generated kernel functions carry.
///
/// A host build compiles the same generated device sources' qualifiers to
/// nothing; an NVCC build marks the functions callable from both sides.  The
/// qualifier is deliberately the only CUDA-shaped token in a shared header:
/// consumers who never build the device target never meet it.

#if defined(__CUDACC__)
#  define EXCGRID_HD __host__ __device__
#else
#  define EXCGRID_HD
#endif
