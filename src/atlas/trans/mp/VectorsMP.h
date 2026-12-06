/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#pragma once

// Explicit vectorisation of the "mp" transforms (internal): 32-byte vectors of the GCC/Clang vector extensions (two
// SSE2 registers on baseline x86-64, one AVX2 register in code compiled for it, two NEON registers on arm64), so that
// kernels vectorise as written whatever the build's flags. Code for AVX2/FMA is compiled as such through
// __attribute__((target("avx2,fma"))) and used where the CPU has them (cpu_has_avx2_fma): a baseline build runs on any
// x86-64. Without the vector extensions (other compilers), callers fall back to scalar code.

#if defined(__GNUC__) || defined(__clang__)
#define ATLAS_TRANS_MP_VECTORS 1
#else
#define ATLAS_TRANS_MP_VECTORS 0
#endif

#if ATLAS_TRANS_MP_VECTORS
#if defined(__clang__)
#define ATLAS_TRANS_MP_UNROLL _Pragma("unroll")
#else
#define ATLAS_TRANS_MP_UNROLL _Pragma("GCC unroll 16")
#endif
// kernels are inlined into their callers, so that they are compiled for the caller's instruction set
#define ATLAS_TRANS_MP_INLINE inline __attribute__((always_inline))
#endif

namespace atlas {
namespace trans::mp {

#if ATLAS_TRANS_MP_VECTORS
template <typename Value>
struct VectorOf;  // (gcc ignores vector_size on a dependent type: one specialisation per type)
template <>
struct VectorOf<double> {
    typedef double type __attribute__((vector_size(32)));
};
template <>
struct VectorOf<float> {
    typedef float type __attribute__((vector_size(32)));
};
typedef float Float4 __attribute__((vector_size(16)));  // fp32 values of one fp64 vector (4 lanes)
#endif

// AVX2 and FMA available (x86-64, at run time)
inline bool cpu_has_avx2_fma() {
#if ATLAS_TRANS_MP_VECTORS && defined(__x86_64__)
    static const bool has = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    return has;
#else
    return false;
#endif
}

}  // namespace trans::mp
}  // namespace atlas
