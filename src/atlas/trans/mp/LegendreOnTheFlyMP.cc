/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/LegendreOnTheFlyMP.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <type_traits>

#include "atlas/runtime/Exception.h"
#include "atlas/trans/mp/SimdMP.h"

namespace atlas {
namespace trans::mp {

namespace {

// first coefficient (n = m) of m, indexed as the spectral coefficients
size_t offset(int trc, int m) {
    return size_t((2 * trc + 3 - m) * m / 2);
}

// numbers of symmetric (even n - m) and antisymmetric (odd n - m) polynomials of m
size_t num_sym(int trc, int m) {
    return size_t(trc - m + 2) / 2;
}
size_t num_asym(int trc, int m) {
    return size_t(trc - m + 1) / 2;
}

// recurrence step i (n = m + i) of a symmetric (antisymmetric) polynomial: its index, in descending n
size_t index_sym(size_t nsym, int i) {
    return nsym - 1 - size_t(i / 2);
}
size_t index_asym(size_t nasym, int i) {
    return nasym - 1 - size_t(i / 2);
}

// -- double-double arithmetic (setup only): error-free transformations of products by FMA --

struct DoubleDouble {
    double hi;
    double lo = 0.;
};

DoubleDouble quick_two_sum(double a, double b) {  // |a| >= |b|
    const double s = a + b;
    return {s, b - (s - a)};
}

DoubleDouble operator*(DoubleDouble x, DoubleDouble y) {
    const double p = x.hi * y.hi;
    return quick_two_sum(p, std::fma(x.hi, y.hi, -p) + (x.hi * y.lo + x.lo * y.hi));
}

DoubleDouble operator/(DoubleDouble x, DoubleDouble y) {
    const double q       = x.hi / y.hi;
    const DoubleDouble p = y * DoubleDouble{q};
    return quick_two_sum(q, ((x.hi - p.hi) - p.lo + x.lo) / y.hi);
}

DoubleDouble sqrt(DoubleDouble x) {
    if (x.hi <= 0.) {
        return {0.};
    }
    const double s = std::sqrt(x.hi);
    return quick_two_sum(s, (std::fma(-s, s, x.hi) + x.lo) / (2. * s));
}

// -- the recurrence --

// the polynomials of m at one latitude (also where P(m, m) is scaled), as tables (values ld apart): P = W Q, or Q if
// w is null
template <typename Value>
void latitude(const int ni, const double* alpha, const double* w, const double u, const double pmm, int e, Value* sym,
              Value* asym, const size_t nsym, const size_t nasym, const size_t ld) {
    auto put = [&](int i, double q) {
        Value& p = i % 2 == 0 ? sym[index_sym(nsym, i) * ld] : asym[index_asym(nasym, i) * ld];
        p        = e > 0 ? Value(0) : static_cast<Value>(w != nullptr ? w[i] * q : q);
    };
    double q2 = 0.;
    double q1 = pmm;
    put(0, q1);
    for (int i = 1; i <= ni; ++i) {
        const double q = (alpha[i] - alpha[i] * u) * q1 - q2;
        q2             = q1;
        q1             = q;
        if (e > 0 && std::abs(q1) >= 1.) {
            q1 *= 0x1p-900;
            q2 *= 0x1p-900;
            e--;
        }
        put(i, q1);
    }
}

#if ATLAS_TRANS_MP_VECTORS
using V = VectorOf<double>::type;  // 4 latitudes

// the recurrence of m at a group of 4 NV latitudes (vector lanes)
struct Group {
    int ni;               // steps: n = m .. m + ni
    const double* alpha;  // per step (i = n - m)
    const double* u;      // per latitude
    const double* pmm;    // P(m, m) 2^(900 e)
    const double* exp;    // e per latitude, if any is scaled (e > 0), otherwise null
};

// Q(m, n) at the latitudes of a group, n = m .. m + ni, each passed to f(sym, i, q) as generated (sym:
// std::true_type for even i = n - m, std::false_type for odd; q: NV vectors). Where P(m, m) is scaled (as latitude:
// rescaled as the recurrence grows, zero until then), the recurrence runs with these lanes masked until all are
// rescaled, then as for any group
template <InstructionSet I, int NV, typename F>
ATLAS_TRANS_MP_INLINE void recurrence(const Group& g, F&& f) {
    V u[NV];
    V q1[NV];
    V q2[NV];
    ATLAS_TRANS_MP_UNROLL
    for (int k = 0; k < NV; ++k) {
        std::memcpy(&u[k], g.u + 4 * k, sizeof(V));
        std::memcpy(&q1[k], g.pmm + 4 * k, sizeof(V));
        q2[k] = V{};
    }
    auto step = [&](int i) __attribute__((always_inline)) {
        Broadcast<I, double> a;
        broadcast<I>(g.alpha[i], a);
        ATLAS_TRANS_MP_UNROLL
        for (int k = 0; k < NV; ++k) {
            const V q = (a - a * u[k]) * q1[k] - q2[k];
            q2[k]     = q1[k];
            q1[k]     = q;
        }
    };

    int i = 0;  // the next step
    if (g.exp != nullptr) {
        V e[NV];
        for (int k = 0; k < NV; ++k) {
            std::memcpy(&e[k], g.exp + 4 * k, sizeof(V));
        }
        Broadcast<I, double> zero;
        Broadcast<I, double> one;
        Broadcast<I, double> down;
        broadcast<I>(0., zero);
        broadcast<I>(1., one);
        broadcast<I>(0x1p-900, down);
        auto scaled  = [&] {
            V t = e[0];
            for (int k = 1; k < NV; ++k) {
                t += e[k];
            }
            return (t[0] + t[1]) + (t[2] + t[3]) > 0.;
        };
        for (; i <= g.ni && scaled(); ++i) {
            if (i > 0) {
                step(i);
                // rescaled (1) where e > 0 and |Q| >= 1: vector comparisons are lanes of 0 or -1 (all bits set) in GCC
                // and Clang alike (their documented semantics), converted to -0. or -1. and negated; the compilers
                // without them (Intel classic, NVHPC) take the scalar implementation (ATLAS_TRANS_MP_VECTORS)
                for (int k = 0; k < NV; ++k) {
                    const V r = -__builtin_convertvector((q1[k] * q1[k] >= one) & (e[k] > zero), V);
                    const V s = (one - r) + r * down;  // (exact: 2^-900 - 1 would round to -1)
                    q1[k] *= s;
                    q2[k] *= s;
                    e[k] -= r;
                }
            }
            V q[NV];
            for (int k = 0; k < NV; ++k) {
                q[k] = q1[k] * (one + __builtin_convertvector(e[k] > zero, V));  // zero where still scaled
            }
            i % 2 == 0 ? f(std::true_type{}, i, q) : f(std::false_type{}, i, q);
        }
    }

    if (i == 0) {
        f(std::true_type{}, 0, q1);
        i = 1;
    }
    if (i % 2 == 0 && i <= g.ni) {
        step(i);
        f(std::true_type{}, i, q1);
        ++i;
    }
    for (; i + 1 <= g.ni; i += 2) {
        step(i);
        f(std::false_type{}, i, q1);
        step(i + 1);
        f(std::true_type{}, i + 1, q1);
    }
    if (i <= g.ni) {
        step(i);
        f(std::false_type{}, i, q1);
    }
}

// inverse, fused: C (R rows by 4 NV latitudes, nc of them stored) = A (R rows of the spectra, scaled by W) x Q; A and
// C leading dimension ld. Per n, each row's coefficient (broadcast) times Q, accumulated per latitude (lanes)
template <int R, int NV, typename Value>
struct Inverse {
    template <InstructionSet I>
    static ATLAS_TRANS_MP_INLINE void run(InstructionSetTag<I>, const Group g, const double* Asym, const double* Aasym,
                                          const int ld, const size_t nsym, const size_t nasym, Value* Csym,
                                          Value* Casym, const int nc) {
        V cs[R][NV]{};
        V ca[R][NV]{};
        auto acc = [&](V(&c)[R][NV], const double* a, const V* q) __attribute__((always_inline)) {
            ATLAS_TRANS_MP_UNROLL
            for (int r = 0; r < R; ++r) {
                Broadcast<I, double> ar;
                broadcast<I>(a[r], ar);
                ATLAS_TRANS_MP_UNROLL
                for (int k = 0; k < NV; ++k) {
                    c[r][k] += ar * q[k];
                }
            }
        };
        recurrence<I, NV>(g, [&](auto sym, const int i, const V* q) __attribute__((always_inline)) {
            if constexpr (decltype(sym)::value) {
                acc(cs, Asym + size_t(ld) * index_sym(nsym, i), q);
            }
            else {
                acc(ca, Aasym + size_t(ld) * index_asym(nasym, i), q);
            }
        });
        for (int col = 0; col < nc; ++col) {
            for (int r = 0; r < R; ++r) {
                Csym[size_t(r) + size_t(ld) * size_t(col)]  = static_cast<Value>(cs[r][col / 4][col % 4]);
                Casym[size_t(r) + size_t(ld) * size_t(col)] = static_cast<Value>(ca[r][col / 4][col % 4]);
            }
        }
    }
};

// direct, fused: lane sums B (per n as the spectra: R rows of 4 lanes, leading dimension 4 ld) += A (R rows of the
// Fourier coefficients by 4 NV latitudes, nc of them, leading dimension ld) x Q. Per n, each row's coefficients
// (lanes) times Q, accumulated over the vectors to the lane sums
template <int R, int NV, typename Acc>
struct Direct {
    template <InstructionSet I>
    static ATLAS_TRANS_MP_INLINE void run(InstructionSetTag<I>, const Group g, const Acc* Asym, const Acc* Aasym,
                                          const int ld, const int nc,
                                          const size_t nsym, const size_t nasym, double* Bsym, double* Basym) {
        V fs[R][NV];
        V fa[R][NV];
        for (int r = 0; r < R; ++r) {
            for (int k = 0; k < NV; ++k) {
                for (int l = 0; l < 4; ++l) {
                    const int col = 4 * k + l;
                    fs[r][k][l]   = col < nc ? static_cast<double>(Asym[size_t(r) + size_t(ld) * size_t(col)]) : 0.;
                    fa[r][k][l]   = col < nc ? static_cast<double>(Aasym[size_t(r) + size_t(ld) * size_t(col)]) : 0.;
                }
            }
        }
        const size_t ldb = 4 * size_t(ld);
        auto acc         = [&](const V(&f)[R][NV], double* b, const V* q) __attribute__((always_inline)) {
            ATLAS_TRANS_MP_UNROLL
            for (int r = 0; r < R; ++r) {
                V t;
                std::memcpy(&t, b + 4 * r, sizeof(V));
                ATLAS_TRANS_MP_UNROLL
                for (int k = 0; k < NV; ++k) {
                    t += f[r][k] * q[k];
                }
                std::memcpy(b + 4 * r, &t, sizeof(V));
            }
        };
        recurrence<I, NV>(g, [&](auto sym, const int i, const V* q) __attribute__((always_inline)) {
            if constexpr (decltype(sym)::value) {
                acc(fs, Bsym + ldb * index_sym(nsym, i), q);
            }
            else {
                acc(fa, Basym + ldb * index_asym(nasym, i), q);
            }
        });
    }
};

// tile: P = W Q at the 4 NV latitudes (per n, symmetric/antisymmetric, the latitudes contiguous, ld apart)
template <int NV, typename Value>
struct Tile {
    template <InstructionSet I>
    static ATLAS_TRANS_MP_INLINE void run(InstructionSetTag<I>, const Group g, const double* w, const size_t nsym,
                                          const size_t nasym,
                                          const size_t ld, Value* Tsym, Value* Tasym) {
        auto put = [&](Value* t, const double wi, const V* q) __attribute__((always_inline)) {
            Broadcast<I, double> w;
            broadcast<I>(wi, w);
            ATLAS_TRANS_MP_UNROLL
            for (int k = 0; k < NV; ++k) {
                const V p = w * q[k];
                if constexpr (std::is_same_v<Value, double>) {
                    std::memcpy(t + 4 * k, &p, sizeof(V));
                }
                else {
                    const Float4 h = __builtin_convertvector(p, Float4);
                    std::memcpy(t + 4 * k, &h, sizeof(Float4));
                }
            }
        };
        recurrence<I, NV>(g, [&](auto sym, const int i, const V* q) __attribute__((always_inline)) {
            if constexpr (decltype(sym)::value) {
                put(Tsym + ld * index_sym(nsym, i), w[i], q);
            }
            else {
                put(Tasym + ld * index_asym(nasym, i), w[i], q);
            }
        });
    }
};

// f(std::integral_constant<int, R>, std::integral_constant<int, NV>) for R = 1 .. 4, NV = 1, 2, 4
template <typename F>
void with_block(const int R, const int NV, F&& f) {
    auto nv = [&](auto r) {
        switch (NV) {
            case 1:
                return f(r, std::integral_constant<int, 1>{});
            case 2:
                return f(r, std::integral_constant<int, 2>{});
            default:
                return f(r, std::integral_constant<int, 4>{});
        }
    };
    switch (R) {
        case 1:
            return nv(std::integral_constant<int, 1>{});
        case 2:
            return nv(std::integral_constant<int, 2>{});
        case 3:
            return nv(std::integral_constant<int, 3>{});
        default:
            return nv(std::integral_constant<int, 4>{});
    }
}
#endif

// fused latitudes per block, in vectors of 4: enough independent recurrences to hide the FMA latency, the
// accumulators within the vector registers or nearly. AVX2 (AMD Rome, T1279, 2/4/8 rows): 4 fastest (1.2-1.25x 2 or
// 1, despite spills); NEON (Apple M, T639): within 10%, 2 for blocks of more than 2 rows
int latitude_vectors(const LegendreOnTheFly::Options& options, const int R) {
    return options.nv > 0 ? options.nv : options.instruction_set == InstructionSet::avx2 || R == 1 ? 4 : 2;
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

struct LegendreOnTheFly::Wavenumber {
    int ni;               // recurrence steps: n = m .. m + ni
    size_t nsym;          // symmetric polynomials
    size_t nasym;         // antisymmetric polynomials
    const double* alpha;  // per step
    const double* w;      // per step
    const double* u;      // per latitude (from the first)
    const double* pmm;
    const int* pmm_exp;
    InstructionSet isa;   // of the kernels

    // the latitudes from the first, nb of them, in groups of G (4 NV): per group vector(c0, nc, group) (a group past
    // the last latitude padded with zeros: zero polynomials) or, with InstructionSet::scalar, scalar(c) per latitude
    template <typename Vector, typename Scalar>
    void groups(const int G, const int nb, Vector&& vector, Scalar&& scalar) const {
#if ATLAS_TRANS_MP_VECTORS
        for (int c0 = 0; c0 < nb && isa != InstructionSet::scalar; c0 += G) {
            const int nc       = std::min(G, nb - c0);
            const bool scaled  = std::any_of(pmm_exp + c0, pmm_exp + c0 + nc, [](int e) { return e > 0; });
            double exp[16]     = {};
            std::copy(pmm_exp + c0, pmm_exp + c0 + nc, exp);
            if (nc == G) {
                vector(c0, nc, Group{ni, alpha, u + c0, pmm + c0, scaled ? exp : nullptr});
            }
            else {
                double up[16] = {};
                double pp[16] = {};
                std::copy(u + c0, u + c0 + nc, up);
                std::copy(pmm + c0, pmm + c0 + nc, pp);
                vector(c0, nc, Group{ni, alpha, up, pp, scaled ? exp : nullptr});
            }
        }
        if (isa != InstructionSet::scalar) {
            return;
        }
#endif
        for (int c = 0; c < nb; ++c) {
            scalar(c);
        }
    }

    // the polynomials at latitude c, as tables (ld apart): P, or Q (scaled false)
    template <typename Value>
    void latitude(const int c, const bool scaled, Value* sym, Value* asym, const size_t ld = 1) const {
        mp::latitude(ni, alpha, scaled ? w : nullptr, u[c], pmm[c], pmm_exp[c], sym, asym, nsym, nasym, ld);
    }
};

LegendreOnTheFly::Wavenumber LegendreOnTheFly::wavenumber(const int m, const int lat0) const {
    ATLAS_ASSERT(0 <= m && m <= trc_ && 0 <= lat0 && lat0 <= nlats_);
    const size_t first = offset(trc_, m);
    const size_t lat   = size_t(m) * size_t(nlats_) + size_t(lat0);
    return {trc_ - m,         num_sym(trc_, m),      num_asym(trc_, m), alpha_.data() + first, w_.data() + first,
            u_.data() + lat0, pmm_.data() + lat,     pmm_exp_.data() + lat, options_.instruction_set};
}

// --------------------------------------------------------------------------------------------------------------------

LegendreOnTheFly::LegendreOnTheFly(const int truncation, const int nlats, const double lats[],
                                   const Options& options):
    trc_(truncation), nlats_(nlats), options_(options) {
    ATLAS_ASSERT(trc_ >= 0 && nlats_ >= 0);
    options_.rows = std::clamp(options_.rows, 1, 4);
    if (options_.nv != 1 && options_.nv != 2 && options_.nv != 4) {
        options_.nv = 0;
    }
    ATLAS_ASSERT(options_.instruction_set <= detected_instruction_set());
    const auto nl = size_t(nlats_);

    // per latitude: u, and sin(colatitude) from sin^2 = u (2 - u) (the latitude as represented by u); within ~1 m of
    // the pole P(m, m) = 0 for m > 1 (as compute_legendre_polynomials)
    u_.resize(nl);
    std::vector<DoubleDouble> sine(nl);
    std::vector<bool> pole(nl);
    for (size_t j = 0; j < nl; ++j) {
        const double h = std::sin((M_PI_2 - lats[j]) / 2.);
        u_[j]          = 2. * h * h;
        sine[j]        = sqrt(DoubleDouble{u_[j]} * quick_two_sum(2., -u_[j]));
        pole[j]        = sine[j].hi <= std::sqrt(std::numeric_limits<double>::epsilon());
    }

    // alpha(m, n) and W(m, n) from exact squares: a^2 = (4 n^2 - 1) / (n^2 - m^2), b^2 = (2 n + 1) (n + m - 1)
    // (n - m - 1) / ((2 n - 3) (n + m) (n - m)) (integers exact in fp64 up to T100000)
    alpha_.assign(offset(trc_, trc_ + 1), 0.);
    w_.assign(alpha_.size(), 0.);
    for (int m = 0; m <= trc_; ++m) {
        double* alpha = alpha_.data() + offset(trc_, m);
        double* w     = w_.data() + offset(trc_, m);
        const double dm = m;
        w[0]            = 1.;
        if (m < trc_) {
            w[1]     = 1.;
            alpha[1] = sqrt(DoubleDouble{2. * dm + 3.}).hi;
        }
        DoubleDouble w2_2{1.};  // W^2(m, n - 2)
        DoubleDouble w2_1{1.};  // W^2(m, n - 1)
        for (int n = m + 2; n <= trc_; ++n) {
            const double dn       = n;
            const DoubleDouble a2 = DoubleDouble{4. * dn * dn - 1.} / DoubleDouble{dn * dn - dm * dm};
            const DoubleDouble b2 = DoubleDouble{(2. * dn + 1.) * (dn + dm - 1.) * (dn - dm - 1.)} /
                                    DoubleDouble{(2. * dn - 3.) * (dn + dm) * (dn - dm)};
            const DoubleDouble w2 = w2_2 * b2;
            w[n - m]              = sqrt(w2).hi;
            alpha[n - m]          = sqrt(a2 * w2_1 / w2).hi;
            w2_2                  = w2_1;
            w2_1                  = w2;
        }
    }

    // P(m, m) = P(m - 1, m - 1) sin(colatitude) sqrt((2m + 1) / 2m), scaled by 2^900 below 2^-900
    std::vector<DoubleDouble> factor(size_t(trc_) + 1, DoubleDouble{1.});
    for (int m = 1; m <= trc_; ++m) {
        factor[m] = sqrt(DoubleDouble{2. * m + 1.} / DoubleDouble{2. * m});
    }
    pmm_.resize((size_t(trc_) + 1) * nl);
    pmm_exp_.resize(pmm_.size());
    for (size_t j = 0; j < nl; ++j) {
        DoubleDouble p{1.};
        int e = 0;
        for (int m = 0; m <= trc_; ++m) {
            if (m > 0) {
                p = m > 1 && pole[j] ? DoubleDouble{0.} : p * sine[j] * factor[m];
                if (p.hi != 0. && p.hi < 0x1p-900) {
                    p = {p.hi * 0x1p900, p.lo * 0x1p900};
                    e++;
                }
            }
            pmm_[size_t(m) * nl + j]     = p.hi;
            pmm_exp_[size_t(m) * nl + j] = e;
        }
    }
}

size_t LegendreOnTheFly::footprint() const {
    return sizeof(double) * (u_.size() + alpha_.size() + w_.size() + pmm_.size()) + sizeof(int) * pmm_exp_.size();
}

size_t LegendreOnTheFly::workspace_size(const int nrows) const {
    return (4 * size_t(nrows) + 1) * (num_sym(trc_, 0) + num_asym(trc_, 0));
}

// --------------------------------------------------------------------------------------------------------------------

template <typename Value>
void LegendreOnTheFly::columns(const int m, const int lat0, const int nb, Value sym[], Value asym[]) const {
    const Wavenumber k = wavenumber(m, lat0);
    constexpr int G    = tile_group;
    std::vector<double> tile_sym;  // a group's tile, transposed to the columns
    std::vector<double> tile_asym;
    k.groups(
        G, nb,
        [&](int c0, int nc, const auto& group) {
#if ATLAS_TRANS_MP_VECTORS
            tile_sym.resize(G * k.nsym);
            tile_asym.resize(G * k.nasym);
            dispatch<Tile<4, double>>(k.isa, group, k.w, k.nsym, k.nasym, size_t(G), tile_sym.data(), tile_asym.data());
            for (int c = 0; c < nc; ++c) {
                Value* s = sym + size_t(c0 + c) * k.nsym;
                Value* a = asym + size_t(c0 + c) * k.nasym;
                for (size_t l = 0; l < k.nsym; ++l) {
                    s[l] = static_cast<Value>(tile_sym[l * G + size_t(c)]);
                }
                for (size_t l = 0; l < k.nasym; ++l) {
                    a[l] = static_cast<Value>(tile_asym[l * G + size_t(c)]);
                }
            }
#endif
        },
        [&](int c) { k.latitude(c, true, sym + size_t(c) * k.nsym, asym + size_t(c) * k.nasym); });
}

template <typename Value>
void LegendreOnTheFly::tile(const int m, const int lat0, const int nb, const size_t ld, Value sym[],
                            Value asym[]) const {
    const Wavenumber k = wavenumber(m, lat0);
    ATLAS_ASSERT(ld >= tile_leading_dimension(nb));
    k.groups(
        tile_group, nb,
        [&](int c0, int, const auto& group) {
#if ATLAS_TRANS_MP_VECTORS
            dispatch<Tile<4, Value>>(k.isa, group, k.w, k.nsym, k.nasym, ld, sym + c0, asym + c0);
#endif
        },
        [&](int c) { k.latitude(c, true, sym + c, asym + c, ld); });
}

template <typename Value>
void LegendreOnTheFly::multiply(const int m, const int lat0, const int nb, const int nrows, const Value Asym[],
                                const Value Aasym[], Value Csym[], Value Casym[], double work[]) const {
    const Wavenumber k = wavenumber(m, lat0);
    const auto ld      = size_t(nrows);

    // the spectra scaled by W (as the recurrence generates P / W), in fp64; a latitude's polynomials (scalar)
    double* As = work;
    double* Aa = As + ld * k.nsym;
    double* q  = Aa + ld * k.nasym;
    for (size_t l = 0; l < k.nsym; ++l) {
        for (size_t r = 0; r < ld; ++r) {
            As[r + ld * l] = static_cast<double>(Asym[r + ld * l]) * k.w[2 * (k.nsym - 1 - l)];
        }
    }
    for (size_t l = 0; l < k.nasym; ++l) {
        for (size_t r = 0; r < ld; ++r) {
            Aa[r + ld * l] = static_cast<double>(Aasym[r + ld * l]) * k.w[2 * (k.nasym - 1 - l) + 1];
        }
    }

    for (int r0 = 0; r0 < nrows; r0 += options_.rows) {
        const int R  = std::min(options_.rows, nrows - r0);
        const int NV = latitude_vectors(options_, R);
        k.groups(
            4 * NV, nb,
            [&](int c0, int nc, const auto& group) {
#if ATLAS_TRANS_MP_VECTORS
                with_block(R, NV, [&](auto r, auto nv) {
                    const size_t c = size_t(r0) + ld * size_t(c0);
                    dispatch<Inverse<decltype(r)::value, decltype(nv)::value, Value>>(
                        k.isa, group, As + r0, Aa + r0, nrows, k.nsym, k.nasym, Csym + c, Casym + c, nc);
                });
#endif
            },
            [&](int c) {
                k.latitude(c, false, q, q + k.nsym);
                for (int r = r0; r < r0 + R; ++r) {
                    double ts = 0.;
                    double ta = 0.;
                    for (size_t l = 0; l < k.nsym; ++l) {
                        ts += As[size_t(r) + ld * l] * q[l];
                    }
                    for (size_t l = 0; l < k.nasym; ++l) {
                        ta += Aa[size_t(r) + ld * l] * q[k.nsym + l];
                    }
                    Csym[size_t(r) + ld * size_t(c)]  = static_cast<Value>(ts);
                    Casym[size_t(r) + ld * size_t(c)] = static_cast<Value>(ta);
                }
            });
    }
}

template <typename Acc>
void LegendreOnTheFly::multiply_transposed(const int m, const int lat0, const int nb, const int nrows,
                                           const Acc Asym[], const Acc Aasym[], Acc Csym[], Acc Casym[],
                                           double work[]) const {
    const Wavenumber k = wavenumber(m, lat0);
    const auto ld      = size_t(nrows);

    // lane sums per (row, n) of the products with Q (4 values each), summed and scaled by W; a latitude's polynomials
    // (scalar, into the first lane)
    double* Bsym  = work;
    double* Basym = Bsym + 4 * ld * k.nsym;
    double* q     = Basym + 4 * ld * k.nasym;
    std::fill(Bsym, q, 0.);

    for (int r0 = 0; r0 < nrows; r0 += options_.rows) {
        const int R  = std::min(options_.rows, nrows - r0);
        const int NV = latitude_vectors(options_, R);
        k.groups(
            4 * NV, nb,
            [&](int c0, int nc, const auto& group) {
#if ATLAS_TRANS_MP_VECTORS
                with_block(R, NV, [&](auto r, auto nv) {
                    const size_t c = size_t(r0) + ld * size_t(c0);
                    dispatch<Direct<decltype(r)::value, decltype(nv)::value, Acc>>(k.isa, group, Asym + c, Aasym + c, nrows, nc,
                                                                               k.nsym, k.nasym, Bsym + 4 * r0,
                                                                               Basym + 4 * r0);
                });
#endif
            },
            [&](int c) {
                k.latitude(c, false, q, q + k.nsym);
                for (int r = r0; r < r0 + R; ++r) {
                    const double fs = static_cast<double>(Asym[size_t(r) + ld * size_t(c)]);
                    const double fa = static_cast<double>(Aasym[size_t(r) + ld * size_t(c)]);
                    for (size_t l = 0; l < k.nsym; ++l) {
                        Bsym[4 * (size_t(r) + ld * l)] += fs * q[l];
                    }
                    for (size_t l = 0; l < k.nasym; ++l) {
                        Basym[4 * (size_t(r) + ld * l)] += fa * q[k.nsym + l];
                    }
                }
            });
    }

    auto reduce = [&](const double* B, Acc* C, size_t nn, int parity) {
        for (size_t l = 0; l < nn; ++l) {
            const double w = k.w[2 * (nn - 1 - l) + size_t(parity)];
            for (size_t r = 0; r < ld; ++r) {
                const double* b  = B + 4 * (r + ld * l);
                C[r + ld * l] = static_cast<Acc>(w * ((b[0] + b[1]) + (b[2] + b[3])));
            }
        }
    };
    reduce(Bsym, Csym, k.nsym, 0);
    reduce(Basym, Casym, k.nasym, 1);
}

// --------------------------------------------------------------------------------------------------------------------

#define ATLAS_TRANS_MP_INSTANTIATE(Value)                                                                           \
    template void LegendreOnTheFly::columns(int, int, int, Value[], Value[]) const;                                  \
    template void LegendreOnTheFly::tile(int, int, int, size_t, Value[], Value[]) const;                             \
    template void LegendreOnTheFly::multiply(int, int, int, int, const Value[], const Value[], Value[], Value[],      \
                                             double[]) const;                                                        \
    template void LegendreOnTheFly::multiply_transposed(int, int, int, int, const Value[], const Value[], Value[],   \
                                                        Value[], double[]) const;
ATLAS_TRANS_MP_INSTANTIATE(double)
ATLAS_TRANS_MP_INSTANTIATE(float)
#undef ATLAS_TRANS_MP_INSTANTIATE

}  // namespace trans::mp
}  // namespace atlas
