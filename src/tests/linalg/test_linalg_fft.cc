/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// The FFT backends (see atlas/linalg/fft/Backend.h):
// - which there are in this build, by name, and which one a request is for
// - their transforms, against the definition: series of 32 real values and their 17 Fourier coefficients
// - their wisdom: of the plans of "fftw-measure" only

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "atlas/library.h"
#include "atlas/linalg/fft.h"
#include "atlas/linalg/fft/FFTWMeasure.h"
#include "atlas/linalg/fft/MKL.h"

#include "tests/AtlasTestEnvironment.h"

namespace atlas {
namespace test {

using linalg::FFT;
using linalg::FFTW;
using linalg::FFTWMeasure;
using linalg::MKL;
namespace fft = linalg::fft;

namespace {

const std::vector<std::string> names{"fftw-estimate", "fftw-measure", "mkl", "pocketfft"};

bool measured_plans() {
    return fft::available("fftw-measure");
}

}  // namespace

//-----------------------------------------------------------------------------
// The backends of the build

CASE("backends are known by name, and those of the build are available") {
    EXPECT(not fft::available().empty());
    for (const std::string& name : fft::available()) {
        EXPECT(std::find(names.begin(), names.end(), name) != names.end());
        EXPECT(fft::available(name));
        EXPECT(fft::resolve(name) == name);
        EXPECT(fft::create(name)->type() == name);
    }
}

CASE("FFTW is fftw-estimate, mkl-fftw is mkl") {
    EXPECT(fft::available("FFTW") == fft::available("fftw-estimate"));
    EXPECT(fft::available("mkl-fftw") == fft::available("mkl"));
    if (fft::available("fftw-estimate")) {
        EXPECT(fft::resolve("FFTW") == "fftw-estimate");
    }
    if (fft::available("mkl")) {
        EXPECT(fft::resolve("mkl-fftw") == "mkl");
    }
}

CASE("the default of the build is one of its backends") {
    EXPECT(fft::available(fft::build_default()));
}

CASE("auto, or nothing: the library's backend (ATLAS_LINALG_FFT_BACKEND) if set, else the default of the build") {
    const std::string library  = atlas::Library::instance().linalgFFTBackend();
    const std::string expected = fft::available(library) ? fft::resolve(library) : fft::build_default();
    EXPECT(fft::resolve("auto") == expected);
    EXPECT(fft::resolve("") == expected);
    EXPECT(fft::resolve() == expected);
    EXPECT(fft::create()->type() == expected);
}

CASE("a name that is not a backend's: an error") {
    EXPECT_NOT(fft::available("FFT2"));
    EXPECT_THROWS(fft::resolve("FFT2"));
    EXPECT_THROWS(fft::create("FFT2"));
}

CASE("a backend that is not of the build, by name: an error (unless measured plans can be estimated)") {
    for (const std::string& name : names) {
        const bool estimate = name == "fftw-measure" && fft::available("fftw-estimate");
        if (not fft::available(name) && not estimate) {
            EXPECT_THROWS(fft::resolve(name));
            EXPECT_THROWS(fft::create(name));
        }
    }
}

CASE("fftw-measure without FFTW's threads library: fftw-estimate") {
    if (measured_plans() || not fft::available("fftw-estimate")) {
        return;
    }
    EXPECT(fft::resolve("fftw-measure") == "fftw-estimate");
    EXPECT(fft::create("fftw-measure")->type() == "fftw-estimate");
    EXPECT(FFTWMeasure::planned().measured == 0);
    EXPECT_NO_THROW(FFTWMeasure::forget());
}

CASE("only fftw-measure has wisdom") {
    EXPECT(fft::has_wisdom("fftw-measure"));
    EXPECT_NOT(fft::has_wisdom("fftw-estimate"));
    EXPECT_NOT(fft::has_wisdom("FFTW"));
    EXPECT_NOT(fft::has_wisdom("mkl"));
    EXPECT_NOT(fft::has_wisdom("pocketfft"));
    EXPECT_NOT(fft::has_wisdom("FFT2"));
}

//-----------------------------------------------------------------------------
// The transforms

namespace {

constexpr size_t n  = 32;         // real values of a series
constexpr size_t nc = n / 2 + 1;  // its Fourier coefficients

// (of values up to ~100)
template <typename Real>
constexpr double rounding = std::is_same<Real, float>::value ? 1.e-4 : 1.e-12;

// Series one after the other, each `pad` values from the next, in arrays starting `offset` values into their memory
// (FFTW plans are of the alignment of their arrays)
template <typename Real>
struct Series {
    explicit Series(size_t howmany, size_t pad = 0, size_t offset = 0):
        Series(howmany, pad, offset, offset) {}

    // (each array starting at its own offset)
    Series(size_t howmany, size_t pad, size_t offset, size_t offset_complex):
        count(howmany),
        dist_real(n + pad),
        dist_complex(nc + pad),
        offset(offset),
        offset_complex(offset_complex),
        real_(howmany * dist_real + offset, 0.),
        complex_(2 * howmany * dist_complex + offset_complex, 0.) {}

    Real* real() { return real_.data() + offset; }
    std::complex<Real>* complex() { return reinterpret_cast<std::complex<Real>*>(complex_.data() + offset_complex); }

    // The coefficients of series j: (j + 1) (1 + i) (nc - k) / nc, real for the mean and the shortest wave
    // (no division by a varying number: vectorised, it can divide by zero in lanes not used, which traps in tests)
    void set_coefficients() {
        for (size_t j = 0; j < count; ++j) {
            for (size_t k = 0; k < nc; ++k) {
                const Real c                    = Real(j + 1) * Real(nc - k) / Real(nc);
                complex()[j * dist_complex + k] = {c, k == 0 || k == n / 2 ? Real(0) : c};
            }
        }
    }

    // The values of series j: (j + 1) (n - i) / n
    void set_values() {
        for (size_t j = 0; j < count; ++j) {
            for (size_t i = 0; i < n; ++i) {
                real()[j * dist_real + i] = Real(j + 1) * Real(n - i) / Real(n);
            }
        }
    }

    const size_t count;  // of series
    const size_t dist_real;
    const size_t dist_complex;
    const size_t offset;
    const size_t offset_complex;
    std::vector<Real> real_;
    std::vector<Real> complex_;
};

// The transforms as defined (unnormalised), of one series:
// x_i = sum_k c_k e^(2 pi i k / n), over k = -n/2 + 1 .. n/2 with c_-k the conjugate of c_k
double value(const std::complex<double>* c, size_t i) {
    double x = c[0].real() + c[n / 2].real() * (i % 2 == 0 ? 1. : -1.);
    for (size_t k = 1; k < n / 2; ++k) {
        x += 2. * (c[k] * std::polar(1., 2. * M_PI * double(k * i) / double(n))).real();
    }
    return x;
}

// c_k = sum_i x_i e^(-2 pi i k / n)
std::complex<double> coefficient(const double* x, size_t k) {
    std::complex<double> c = 0.;
    for (size_t i = 0; i < n; ++i) {
        c += x[i] * std::polar(1., -2. * M_PI * double(k * i) / double(n));
    }
    return c;
}

// If the values of the series are those of their coefficients, and the other way around
template <typename Real>
bool values_as_defined(Series<Real>& s) {
    Series<double> expected(s.count, s.dist_real - n);
    expected.set_coefficients();
    for (size_t j = 0; j < s.count; ++j) {
        for (size_t i = 0; i < n; ++i) {
            if (std::abs(double(s.real()[j * s.dist_real + i]) - value(expected.complex() + j * s.dist_complex, i)) > rounding<Real>) {
                return false;
            }
        }
    }
    return true;
}

template <typename Real>
bool coefficients_as_defined(Series<Real>& s) {
    Series<double> expected(s.count);
    expected.set_values();
    for (size_t j = 0; j < s.count; ++j) {
        for (size_t k = 0; k < nc; ++k) {
            if (std::abs(std::complex<double>(s.complex()[j * s.dist_complex + k]) - coefficient(expected.real() + j * n, k)) > rounding<Real>) {
                return false;
            }
        }
    }
    return true;
}

}  // namespace

namespace {

// A check of every backend of the build, in double precision, and in single precision if it has it
template <typename Check>
void every_backend(Check check) {
    for (const std::string& name : fft::available()) {
        check(*fft::create(name), double());
        if (fft::has_fp32(name)) {
            check(*fft::create(name), float());
        }
    }
}

}  // namespace

CASE("c2r: one series") {
    every_backend([&](FFT& backend, auto real) {
        Series<decltype(real)> s(1);
        s.set_coefficients();
        backend.inverse_c2r(n, s.complex(), s.real());
        EXPECT(values_as_defined(s));
    });
}

CASE("r2c: one series") {
    every_backend([&](FFT& backend, auto real) {
        Series<decltype(real)> s(1);
        s.set_values();
        backend.forward_r2c(n, s.real(), s.complex());
        EXPECT(coefficients_as_defined(s));
    });
}

CASE("c2r: many series at once") {
    every_backend([&](FFT& backend, auto real) {
        Series<decltype(real)> s(3);
        s.set_coefficients();
        backend.inverse_c2r_many(s.count, n, s.complex(), s.real());
        EXPECT(values_as_defined(s));
    });
}

CASE("r2c: many series at once") {
    every_backend([&](FFT& backend, auto real) {
        Series<decltype(real)> s(3);
        s.set_values();
        backend.forward_r2c_many(s.count, n, s.real(), s.complex());
        EXPECT(coefficients_as_defined(s));
    });
}

CASE("c2r: many series apart from each other") {
    every_backend([&](FFT& backend, auto real) {
        Series<decltype(real)> s(3, 5);
        s.set_coefficients();
        backend.inverse_c2r_many(s.count, nc, n, s.dist_complex, s.dist_real, s.complex(), s.real());
        EXPECT(values_as_defined(s));
    });
}

CASE("arrays aligned or not (FFTW plans are of an alignment)") {
    every_backend([&](FFT& backend, auto real) {
        const std::vector<size_t> offsets{0, 1};
        for (const size_t offset : offsets) {
            Series<decltype(real)> s(1, 0, offset);
            s.set_coefficients();
            backend.inverse_c2r(n, s.complex(), s.real());
            EXPECT(values_as_defined(s));
        }
    });
}

CASE("arrays each aligned its own way: a plan of one alignment is not used for another") {
    // (the same backend, so the same plans, for every pair of alignments in turn)
    every_backend([&](FFT& backend, auto real) {
        const std::vector<std::pair<size_t, size_t>> offsets{{0, 0}, {0, 1}, {1, 0}, {1, 1}, {0, 2}, {3, 0}};
        for (const auto& offset : offsets) {
            Series<decltype(real)> s(1, 0, offset.first, offset.second);
            s.set_coefficients();
            backend.inverse_c2r(n, s.complex(), s.real());
            EXPECT(values_as_defined(s));

            s.set_values();
            backend.forward_r2c(n, s.real(), s.complex());
            EXPECT(coefficients_as_defined(s));
        }
    });
}

CASE("planning ahead: the arrays are left as they are, and the transforms are the same") {
    every_backend([&](FFT& backend, auto real) {
        Series<decltype(real)> s(3);
        s.set_coefficients();
        const auto coefficients = s.complex_;

        backend.plan_inverse_c2r(n, s.complex(), s.real());
        backend.plan_forward_r2c(n, s.real(), s.complex());
        backend.plan_inverse_c2r_many(s.count, n, s.complex(), s.real());
        backend.plan_forward_r2c_many(s.count, n, s.real(), s.complex());
        EXPECT(s.complex_ == coefficients);

        backend.inverse_c2r_many(s.count, n, s.complex(), s.real());
        EXPECT(values_as_defined(s));
    });
}

CASE("single precision of a backend without it: an error") {
    for (const std::string& name : fft::available()) {
        if (not fft::has_fp32(name)) {
            Series<float> s(1);
            EXPECT_THROWS(fft::create(name)->inverse_c2r(n, s.complex(), s.real()));
            EXPECT_THROWS(fft::create(name)->forward_r2c(n, s.real(), s.complex()));
        }
    }
    EXPECT_NOT(fft::has_fp32("FFT2"));
}

//-----------------------------------------------------------------------------
// Wisdom

CASE("backends without wisdom: none given, none taken") {
    for (const std::string& name : fft::available()) {
        if (not fft::has_wisdom(name)) {
            const auto backend = fft::create(name);
            EXPECT(backend->wisdom().empty());
            EXPECT_NOT(backend->import_wisdom("anything"));
        }
    }
}

namespace {

// 4 plans: each transform of one series, and of 3 at once (always of the same arrays: plans are of their alignment)
template <typename Real = double>
void transform(FFT& backend) {
    static Series<Real> s(3);
    s.set_coefficients();
    backend.inverse_c2r(n, s.complex(), s.real());
    backend.forward_r2c(n, s.real(), s.complex());
    backend.inverse_c2r_many(s.count, n, s.complex(), s.real());
    backend.forward_r2c_many(s.count, n, s.real(), s.complex());
}

}  // namespace

CASE("fftw-estimate: plans are estimated, once for the process") {
    if (not fft::available("fftw-estimate")) {
        return;
    }
    FFTW::forget();
    const auto before = FFTW::planned();

    transform(*fft::create("fftw-estimate"));
    EXPECT(FFTW::planned().estimated == before.estimated + 4);

    transform(*fft::create("fftw-estimate"));
    EXPECT(FFTW::planned().estimated == before.estimated + 4);
    EXPECT(FFTW::planned().measured == before.measured);
}

CASE("mkl: descriptors are made once for the process") {
    if (not fft::available("mkl")) {
        return;
    }

    transform(*fft::create("mkl"));
    const auto made = MKL::descriptors_made();
    EXPECT(made > 0);

    transform(*fft::create("mkl"));
    EXPECT(MKL::descriptors_made() == made);
}

CASE("FFTW: transforms in place are not supported") {
    if (not fft::available("fftw-estimate")) {
        return;
    }
    Series<double> s(1);
    auto* in_place = reinterpret_cast<std::complex<double>*>(s.real());
    EXPECT_THROWS(fft::create("fftw-estimate")->inverse_c2r(n, in_place, s.real()));
}

CASE("fftw-measure without wisdom: plans are measured, once for the process") {
    if (not measured_plans()) {
        return;
    }
    FFTWMeasure::forget();
    const auto before = FFTWMeasure::planned();

    transform(*fft::create("fftw-measure"));
    EXPECT(FFTWMeasure::planned().measured == before.measured + 4);
    EXPECT(FFTWMeasure::planned().from_wisdom == before.from_wisdom);

    transform(*fft::create("fftw-measure"));
    EXPECT(FFTWMeasure::planned().measured == before.measured + 4);
}

CASE("fftw-measure wisdom: exported as text, and imported: plans come from it") {
    if (not measured_plans()) {
        return;
    }
    const auto backend = fft::create("fftw-measure");
    transform(*backend);
    const std::string wisdom = backend->wisdom();
    EXPECT(not wisdom.empty());

    FFTWMeasure::forget();
    EXPECT(backend->import_wisdom(wisdom));
    EXPECT(backend->import_wisdom(wisdom));  // (once is enough: not parsed again)
    const auto before = FFTWMeasure::planned();

    transform(*fft::create("fftw-measure"));
    EXPECT(FFTWMeasure::planned().from_wisdom == before.from_wisdom + 4);
    EXPECT(FFTWMeasure::planned().measured == before.measured);
}

CASE("fftw-measure wisdom: of both precisions") {
    if (not fft::has_fp32("fftw-measure")) {
        return;
    }
    FFTWMeasure::forget();
    const auto backend = fft::create("fftw-measure");
    transform<double>(*backend);
    transform<float>(*backend);
    const std::string wisdom = backend->wisdom();

    FFTWMeasure::forget();
    EXPECT(backend->import_wisdom(wisdom));
    const auto before = FFTWMeasure::planned();
    const auto other  = fft::create("fftw-measure");
    transform<double>(*other);
    transform<float>(*other);
    EXPECT(FFTWMeasure::planned().from_wisdom == before.from_wisdom + 8);
    EXPECT(FFTWMeasure::planned().measured == before.measured);
}

CASE("fftw-measure wisdom: not anything is wisdom") {
    if (not measured_plans()) {
        return;
    }
    EXPECT_NOT(fft::create("fftw-measure")->import_wisdom("not FFTW wisdom"));
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas

int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
