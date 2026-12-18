/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */
#pragma once

// Internal to the "mp" backend (TransMP*.cc): helpers shared by the parts of the transform

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

#include "eckit/config/Configuration.h"
#include "eckit/log/Bytes.h"
#include "eckit/utils/SafeCasts.h"

#include "pluto/pluto.h"

#include "atlas/grid/StructuredGrid.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"

namespace atlas::trans::mp::detail {

// An option of the configuration, else of the environment (ATLAS_TRANS_MP_<OPTION>: to run tests and benchmarks),
// else its default: as the transforms read it, so as the Legendre caches are named
inline std::string option(const eckit::Configuration& config, const std::string& key, const char* env,
                          const std::string& value) {
    const char* e = std::getenv(env);
    return config.getString(key, e != nullptr && *e != '\0' ? e : value);
}

// The latitude at which pole rows' Legendre polynomials are evaluated (1e-7 deg from the pole, as "local": their
// computations are not exercised at the pole itself); winds on pole rows are the limit at the pole (PoleWind)
constexpr double latPole = 89.9999999;

template <typename Value>
class PooledBuffer {
public:
    explicit PooledBuffer(const std::size_t size):
        size_(size), allocator_(pluto::host_pool_resource()), data_(nullptr) {
        if (size_) {
            data_ = allocator_.allocate(size_);
        }
    }

    ~PooledBuffer() {
        if (data_) {
            allocator_.deallocate(data_, size_);
        }
    }

    PooledBuffer(const PooledBuffer&)            = delete;
    PooledBuffer& operator=(const PooledBuffer&) = delete;

    Value* data() { return data_; }
    Value& operator[](const std::size_t index) { return data_[index]; }

private:
    std::size_t size_;
    pluto::allocator<Value> allocator_;
    Value* data_{nullptr};
};

struct Free {
    void operator()(void* p) const noexcept { std::free(p); }
};
template <typename T>
using AlignedArray = std::unique_ptr<T[], Free>;

// Memory for n values, held for the transform's lifetime: aligned to a cache line (64 bytes, also the widest vector,
// AVX-512), so that no table starts mid-line; the kernels' vector loads need no alignment
template <typename T>
AlignedArray<T> allocate_aligned(const size_t n, const char* what) {
    constexpr size_t alignment = 64;
    const size_t bytes         = sizeof(T) * n;
    Log::debug() << "TransMP: allocating '" << what << "': " << eckit::Bytes(bytes) << std::endl;
    void* ptr = nullptr;
    if (posix_memalign(&ptr, alignment, bytes) != 0) {
        ATLAS_THROW_EXCEPTION("AllocationFailed: Could not allocate " << eckit::Bytes(bytes));
    }
    return AlignedArray<T>(static_cast<T*>(ptr));
}

// Number of spectral coefficients (complex) up to a truncation
inline size_t legendre_size(const size_t truncation) {
    return (truncation + 2) * (truncation + 1) / 2;
}

// Position of the coefficient (m, n) among those of a field stored up to a truncation (per m, n = m .. truncation):
// its real part is at twice this position, its imaginary part follows
inline size_t spectral_index(const int truncation, const int m, const int n) {
    return eckit::into_unsigned((2 * truncation + 3 - m) * m / 2 + (n - m));
}

// Number of total wavenumbers n = m .. truncation of even (symmetric) or odd (antisymmetric) n - m
inline size_t num_n(const int truncation, const int m, const bool symmetric) {
    return eckit::into_unsigned((truncation - m + (symmetric ? 2 : 1)) / 2);
}

// Spectral coefficients of one field, stored up to truncation, at stride: interleaved fields (as the IFS-style
// API, fields fastest) point into one array with stride the number of fields, separate fields have stride 1
template <typename T>
struct SpectralField {
    const T* data;
    size_t stride;
    int truncation;
    T operator[](size_t i) const { return data[i * stride]; }
};

// Spectral coefficients written by the direct (and adjoint) transforms, layout as SpectralField
template <typename T>
struct SpectralOutput {
    T* data;
    size_t stride;
    int truncation;
    T& operator[](size_t i) const { return data[i * stride]; }
};

// Spectral fields by kind (of any representation: to read, to write)
template <typename Field>
struct SpectralFields {
    std::vector<Field> scalars;
    std::vector<Field> vorticity;
    std::vector<Field> divergence;
};

template <typename T>
std::vector<SpectralField<T>> interleaved(const T spectra[], const int nb_fields, const int truncation) {
    const size_t stride = eckit::into_unsigned(nb_fields);
    std::vector<SpectralField<T>> fields;
    for (size_t jfld = 0; jfld < stride; jfld++) {
        fields.push_back({spectra + jfld, stride, truncation});
    }
    return fields;
}

template <typename T>
std::vector<SpectralOutput<T>> interleaved_output(T spectra[], const int nb_fields, const int truncation) {
    const size_t stride = eckit::into_unsigned(nb_fields);
    std::vector<SpectralOutput<T>> fields;
    for (size_t jfld = 0; jfld < stride; jfld++) {
        fields.push_back({spectra + jfld, stride, truncation});
    }
    return fields;
}

template <typename T>
std::vector<SpectralField<T>> separate(const T* const spectra[], const int nb_fields, const int truncation) {
    std::vector<SpectralField<T>> fields;
    for (size_t jfld = 0; jfld < eckit::into_unsigned(nb_fields); jfld++) {
        fields.push_back({spectra[jfld], 1, truncation});
    }
    return fields;
}

template <typename T>
std::vector<SpectralOutput<T>> separate_output(T* const spectra[], const int nb_fields, const int truncation) {
    std::vector<SpectralOutput<T>> fields;
    for (size_t jfld = 0; jfld < eckit::into_unsigned(nb_fields); jfld++) {
        fields.push_back({spectra[jfld], 1, truncation});
    }
    return fields;
}

// Grid-point fields of nb_points each, one after the other in one array (the IFS-style API)
template <typename T>
std::vector<T*> contiguous(T gp_fields[], const int nb_fields, const size_t nb_points) {
    std::vector<T*> fields;
    for (size_t jfld = 0; jfld < eckit::into_unsigned(nb_fields); jfld++) {
        fields.push_back(gp_fields + jfld * nb_points);
    }
    return fields;
}

// Fourier coefficients layout: zonal wavenumber slowest, so that the Legendre transform (per wavenumber) writes
// contiguously, while the FFT input copy (per latitude) reads strided; measured 3-10% faster overall than the
// opposite (as "local"), more so with several fields
constexpr size_t fourier_index(const int jfld, const int imag, const int jlat, const int jm, const int nb_fields,
                           const int nlats) {
    return size_t(imag) + 2 * (size_t(jlat) + size_t(nlats) * (size_t(jfld) + size_t(nb_fields) * size_t(jm)));
}

// (beyond the range of int from T3999 with 34 fields, T7999 with 9)
static_assert(fourier_index(8, 1, 15999, 7999, 9, 16000) == 2303999999);

// Position of each row's first point in a field of a structured grid, and (last) the number of points
inline std::vector<size_t> row_offsets(const StructuredGrid& g) {
    std::vector<size_t> offset(eckit::into_unsigned(g.ny()) + 1, 0);
    for (idx_t j = 0; j < g.ny(); ++j) {
        offset[j + 1] = offset[j] + eckit::into_unsigned(g.nx(j));
    }
    return offset;
}

// The limit of U/cos(lat) at a pole, where U vanishes: only m = 1 contributes, P_n^1(sin(lat)) / cos(lat) -> L_n =
// sqrt((2n + 1) n (n + 1)) / 2 at the north pole, (-1)^(n + 1) L_n at the south pole. With the Fourier convention of
// the transform, the wind there is 2 (A_r cos(lon) - A_i sin(lon)), A = sum_n U_n^1 L_n (a sum of T terms): the values
// differ with longitude, as the local east/north directions turn
template <typename Value>
struct PoleWind {
    Value a_r = 0;
    Value a_i = 0;

    template <typename Field>
    PoleWind(const Field& field, const bool south) {
        const int T = field.truncation;
        for (int n = 1; n <= T; n++) {
            const double sign = south && n % 2 == 0 ? -1. : 1.;
            const auto L      = static_cast<Value>(sign * std::sqrt((2. * n + 1.) * n * (n + 1.)) / 2.);
            const size_t k    = 2 * spectral_index(T, 1, n);
            a_r += static_cast<Value>(field[k]) * L;
            a_i += static_cast<Value>(field[k + 1]) * L;
        }
    }

    Value at(const double lon) const { return 2 * (a_r * Value(std::cos(lon)) - a_i * Value(std::sin(lon))); }
};

}  // namespace atlas::trans::mp::detail
