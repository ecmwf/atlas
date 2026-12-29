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

// The SIMD layer of the "mp" transforms (internal): instruction sets, their detection at run time, and the dispatch of
// kernels to code compiled for each, whatever the build's flags (a baseline build runs on any CPU of its architecture,
// and uses what the CPU has).
//
// Instruction sets (InstructionSet), each a complete implementation of every operation:
// - scalar: portable C++, the reference (and the only one without vector extensions)
// - baseline: 32-byte vectors of the GCC/Clang vector extensions compiled for the build's target (x86-64: two SSE2
//   registers each; arm64: two NEON registers)
// - avx2: the same, compiled for AVX2 and FMA (x86-64, one register each), where the CPU has them
//
// Kernels: a struct with a static run(InstructionSetTag<I>, args...), always inlined (ATLAS_TRANS_MP_INLINE) so that
// it is compiled for the instruction set of the function dispatch() instantiates for I; written once with the vector
// extensions, tuned per instruction set by if constexpr on I if need be. Code with intrinsics (what the vector
// extensions do not express efficiently) goes into its own function compiled for its instruction set
// (ATLAS_TRANS_MP_TARGET_AVX2), called from the kernel under if constexpr (such a function is called, not inlined:
// compilers inline intrinsics only into functions of their instruction set). Callers keep the scalar implementation
// of each operation, used for InstructionSet::scalar.
//
// Another instruction set (e.g. AVX-512): an enumerator, its detection (detected_instruction_set) and name
// (instruction_set, to_string), a run_<name> function compiled for it and its case in dispatch(); kernels then run on
// it as written (32-byte vectors), tuned for it by if constexpr where it pays.

#include <cstddef>
#include <cstring>
#include <string>
#include <type_traits>
#include <vector>

#include "atlas/runtime/Exception.h"

// vector extensions with __builtin_convertvector (GCC 9, Clang), not of the compilers defining __GNUC__ only for
// compatibility (Intel classic, NVHPC: no GCC unroll pragma)
#if defined(__clang__) || \
    (defined(__GNUC__) && __GNUC__ >= 9 && !defined(__INTEL_COMPILER) && !defined(__NVCOMPILER))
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
#define ATLAS_TRANS_MP_INLINE inline __attribute__((always_inline))
#if defined(__x86_64__)
#define ATLAS_TRANS_MP_TARGET_AVX2 __attribute__((target("avx2,fma")))
#endif
#endif

namespace atlas {
namespace trans::mp {

enum class InstructionSet
{
    scalar,
    baseline,
    avx2,
};

template <InstructionSet I>
using InstructionSetTag = std::integral_constant<InstructionSet, I>;

inline std::string to_string(const InstructionSet isa) {
    switch (isa) {
        case InstructionSet::scalar:
            return "scalar";
        case InstructionSet::baseline:
            return "baseline";
        case InstructionSet::avx2:
            return "avx2";
    }
    return "?";
}

// the most capable instruction set of the CPU (run time)
inline InstructionSet detected_instruction_set() {
#if ATLAS_TRANS_MP_VECTORS && defined(__x86_64__)
    static const bool avx2 = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    return avx2 ? InstructionSet::avx2 : InstructionSet::baseline;
#elif ATLAS_TRANS_MP_VECTORS
    return InstructionSet::baseline;
#else
    return InstructionSet::scalar;
#endif
}

// by name: "auto" (detected_instruction_set), or one the CPU has ("avx2", "baseline", "scalar")
inline InstructionSet instruction_set(const std::string& name) {
    const InstructionSet detected = detected_instruction_set();
    if (name == "auto") {
        return detected;
    }
    const std::vector<InstructionSet> all{InstructionSet::scalar, InstructionSet::baseline, InstructionSet::avx2};
    for (const auto isa : all) {
        if (name == to_string(isa)) {
            if (isa > detected) {
                ATLAS_THROW_EXCEPTION("TransMP: simd \"" << name << "\" not available (" << to_string(detected)
                                                         << " at most)");
            }
            return isa;
        }
    }
    ATLAS_THROW_EXCEPTION("TransMP: simd \"" << name << "\" not supported: auto, avx2, baseline or scalar");
}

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

template <typename Value>
struct HalfVectorOf;  // 16 bytes
template <>
struct HalfVectorOf<double> {
    typedef double type __attribute__((vector_size(16)));
};
template <>
struct HalfVectorOf<float> {
    typedef float type __attribute__((vector_size(16)));
};

// A scalar as an operand of vector operations (scalar op vector: every lane), per instruction set. The vector
// extensions broadcast a scalar operand implicitly; compilers lower that well with AVX2 (vbroadcastsd, from memory
// where the scalar is) but, where a vector spans two registers (x86-64 baseline: SSE2), through memory (4 stores and 2
// loads defeating store forwarding: the on-the-fly kernels 9-13x slower). So: with AVX2 the scalar itself, otherwise
// a vector of it, broadcast explicitly (a 16-byte vector copied into both halves). Written through a reference (a
// 32-byte vector returned changes the ABI without AVX).
template <InstructionSet I, typename Value>
using Broadcast = std::conditional_t<I == InstructionSet::avx2, Value, typename VectorOf<Value>::type>;

template <InstructionSet I, typename Value>
ATLAS_TRANS_MP_INLINE void broadcast(const Value s, Broadcast<I, Value>& b) {
    if constexpr (I == InstructionSet::avx2) {
        b = s;
    }
    else {
        using H = typename HalfVectorOf<Value>::type;
        H h;
        for (size_t i = 0; i < sizeof(H) / sizeof(Value); ++i) {
            h[i] = s;
        }
        std::memcpy(&b, &h, sizeof(H));
        std::memcpy(reinterpret_cast<char*>(&b) + sizeof(H), &h, sizeof(H));
    }
}

namespace detail {
template <typename Kernel, typename... Args>
void run_baseline(Args... args) {
    Kernel::run(InstructionSetTag<InstructionSet::baseline>{}, args...);
}

#if defined(__x86_64__)
template <typename Kernel, typename... Args>
ATLAS_TRANS_MP_TARGET_AVX2 void run_avx2(Args... args) {
    Kernel::run(InstructionSetTag<InstructionSet::avx2>{}, args...);
}
#endif
}  // namespace detail

// Kernel::run(InstructionSetTag<isa>, args...) compiled for isa (a vector instruction set)
template <typename Kernel, typename... Args>
void dispatch(const InstructionSet isa, Args... args) {
    switch (isa) {
#if defined(__x86_64__)
        case InstructionSet::avx2:
            return detail::run_avx2<Kernel>(args...);
#endif
        case InstructionSet::baseline:
            return detail::run_baseline<Kernel>(args...);
        default:
            ATLAS_THROW_EXCEPTION("TransMP: no " << to_string(isa) << " kernel (the scalar implementation's case)");
    }
}
#endif

}  // namespace trans::mp
}  // namespace atlas
