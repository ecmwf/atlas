/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMPFourier.h"

#include <algorithm>
#include <cmath>
#include <complex>

#include "atlas/linalg/dense.h"
#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/mp/TransMPGeometry.h"
#include "atlas/util/Constants.h"

namespace atlas::trans::mp {

using namespace detail;

namespace {

// The FFTs of reduced grids are done in blocks of consecutive latitudes and all fields, the coefficients of each FFT
// in a row: rows of 64-byte multiples (all aligned as the arrays the FFTs were planned with), blocks of up to ~4 MiB
// and 16 latitudes
template <typename Real>
struct FourierBlocks {
    FourierBlocks(const int num_complex_max, const int nb_fields):
        row((size_t(num_complex_max) + multiple - 1) / multiple * multiple),
        nlats(std::clamp(int(max_bytes / (size_t(nb_fields) * row * sizeof(std::complex<Real>))), 1, max_nlats)) {}

    static constexpr size_t multiple  = 64 / sizeof(std::complex<Real>);
    static constexpr size_t max_bytes = size_t(4) << 20;
    static constexpr int max_nlats    = 16;

    const size_t row;  // complex coefficients per row
    const int nlats;   // latitudes per block
};

// C = A B, column-major A (m x k), B (k x n) and C (m x n): GEMM of the eckit dense backend (fp64, the DFT)
void matrix_multiply(const double* A, const double* B, double* C, int m, size_t k, int n,
                     const linalg::dense::Backend& backend) {
    linalg::Matrix a(const_cast<double*>(A), m, k);
    linalg::Matrix b(const_cast<double*>(B), k, n);
    linalg::Matrix c(C, m, n);
    linalg::matrix_multiply(a, b, c, backend);
}

// Fourier coefficients of one latitude (real/imaginary pairs, for m = 0..truncation, stride_m apart), as input to a
// complex-to-real FFT of n points: wavenumbers above the truncation (up to the Nyquist wavenumber) are zero
template <typename Value, typename Real>
void fourier_coefficients(const Value scl_fourier_lat[], const size_t stride_m, const int n, const int truncation,
                          std::complex<Real> in[]) {
    const int num_complex = n / 2 + 1;
    const int ncopy       = std::min(num_complex, truncation + 1);
    for (int jm = 0; jm < ncopy; jm++) {
        const Value* f = scl_fourier_lat + stride_m * size_t(jm);
        in[jm]         = {static_cast<Real>(f[0]), static_cast<Real>(f[1])};
    }
    std::fill(in + ncopy, in + num_complex, std::complex<Real>{});
}

// Fourier coefficients of a row starting at longitude lon0, from (sign 1) or to (sign -1) those of the FFT, which
// samples from longitude 0: f(lon0 + x) = sum_m c_m e^(i m lon0) e^(i m x)
template <typename Real>
void rotate(std::complex<Real>* c, const int ncoeffs, const double lon0, const int sign) {
    for (int m = 1; m < ncoeffs; ++m) {
        c[m] *= std::complex<Real>(std::polar(1., sign * m * lon0));
    }
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

namespace {
const std::string off = "OFF";
}

std::string TransMP::Fourier::backend_name(const eckit::Configuration& config) {
    const std::string value = config.getString("fft", "auto");
    return value == off ? off : linalg::fft::resolve(value);
}

std::unique_ptr<linalg::FFT> TransMP::Fourier::backend(const eckit::Configuration& config) {
    const std::string name = backend_name(config);
    if (fp32(config) && not linalg::fft::has_fp32(name)) {
        ATLAS_THROW_EXCEPTION("TransMP: fft_precision \"fp32\" is not available with fft \""
                              << name << "\" in this build of atlas");
    }
    return name == off ? nullptr : linalg::fft::create(name);
}

bool TransMP::Fourier::fp32(const eckit::Configuration& config) {
    const std::string value = config.getString("fft_precision", "fp64");
    if (value != "fp64" && value != "fp32") {
        ATLAS_THROW_EXCEPTION("TransMP: fft_precision \"" << value << "\" is not one of the supported: fp64, fp32");
    }
    return value == "fp32";
}

bool TransMP::Fourier::has_wisdom(const eckit::Configuration& config) {
    return linalg::fft::has_wisdom(backend_name(config));
}

const std::string& TransMP::Fourier::backend() const {
    return fft_ ? fft_->type() : off;
}

std::string TransMP::Fourier::wisdom() const {
    return fft_ ? fft_->wisdom() : std::string{};
}

// --------------------------------------------------------------------------------------------------------------------

// --------------------------------------------------------------------------------------------------------------------

class TransMP::Fourier::Transforms {
public:
    virtual ~Transforms() = default;

    virtual void inverse(int nb_fields, const double scl_fourier[], double* const gp_fields[]) const = 0;
    virtual void inverse(int nb_fields, const float scl_fourier[], double* const gp_fields[]) const  = 0;
    virtual void direct(int nb_fields, int nb_wind_fields, const double* const gp_fields[],
                        const std::vector<double>& means, double scl_fourier[], Direction) const     = 0;
    virtual void direct(int nb_fields, int nb_wind_fields, const double* const gp_fields[],
                        const std::vector<double>& means, float scl_fourier[], Direction) const      = 0;
};

// The matrix of the Fourier transform at the longitudes of a regular grid (the same on every row), which sums the
// series of every zonal wavenumber exactly, in fp64 (regional grids: not performance-critical)
class TransMP::Fourier::Matrix final : public Transforms {
public:
    Matrix(const StructuredGrid&, int truncation);

    void inverse(int nb_fields, const double scl_fourier[], double* const gp_fields[]) const override {
        inverse_as(nb_fields, scl_fourier, gp_fields);
    }
    void inverse(int nb_fields, const float scl_fourier[], double* const gp_fields[]) const override {
        inverse_as(nb_fields, scl_fourier, gp_fields);
    }
    void direct(int, int, const double* const[], const std::vector<double>&, double[], Direction) const override {
        throw_NotImplemented("TransMP: direct transforms need an FFT", Here());
    }
    void direct(int, int, const double* const[], const std::vector<double>&, float[], Direction) const override {
        throw_NotImplemented("TransMP: direct transforms need an FFT", Here());
    }

private:
    template <typename Value>
    void inverse_as(int nb_fields, const Value scl_fourier[], double* const gp_fields[]) const;

    const StructuredGrid grid_;
    const int truncation_;
    AlignedArray<double> dft_;
};

// FFTs of the rows of the global grid, in the precision Real: where the grid's rows are among the longitudes of the
// global rows, and the plans (made with the wisdom of a cache, by the FFTs that have wisdom)
template <typename Real>
class TransMP::Fourier::FFTs final : public Transforms {
public:
    FFTs(const StructuredGrid&, const Geometry&, int truncation, linalg::FFT&, const char* wisdom);

    void inverse(int nb_fields, const double scl_fourier[], double* const gp_fields[]) const override {
        inverse_as(nb_fields, scl_fourier, gp_fields);
    }
    void inverse(int nb_fields, const float scl_fourier[], double* const gp_fields[]) const override {
        inverse_as(nb_fields, scl_fourier, gp_fields);
    }
    void direct(int nb_fields, int nb_wind_fields, const double* const gp_fields[], const std::vector<double>& means,
                double scl_fourier[], Direction direction) const override {
        direct_as(nb_fields, nb_wind_fields, gp_fields, means, scl_fourier, direction);
    }
    void direct(int nb_fields, int nb_wind_fields, const double* const gp_fields[], const std::vector<double>& means,
                float scl_fourier[], Direction direction) const override {
        direct_as(nb_fields, nb_wind_fields, gp_fields, means, scl_fourier, direction);
    }

private:
    void plan(const StructuredGrid& gs_global, const Geometry&, bool forward);

    template <typename Value>
    void inverse_as(int nb_fields, const Value scl_fourier[], double* const gp_fields[]) const {
        if (regular_) {
            inverse_regular(nb_fields, scl_fourier, gp_fields);
        }
        else {
            inverse_reduced(nb_fields, scl_fourier, gp_fields);
        }
    }

    template <typename Value, typename GpValue>
    void inverse_regular(int nb_fields, const Value scl_fourier[], GpValue* const gp_fields[]) const;

    template <typename Value, typename GpValue>
    void inverse_reduced(int nb_fields, const Value scl_fourier[], GpValue* const gp_fields[]) const;

    template <typename Acc, typename GpValue>
    void direct_as(int nb_fields, int nb_wind_fields, const GpValue* const gp_fields[],
                   const std::vector<double>& means, Acc scl_fourier[], Direction) const;

    // Regular grids: the rows of a field are transformed in blocks of this many latitudes (one FFT plan of all), which
    // threads share. The same blocks whatever the number of threads, so the plans, and the results, are the same
    static constexpr int regular_block = 32;

    const StructuredGrid grid_;
    const bool regular_;  // the global grid
    const int truncation_;
    linalg::FFT& fft_;

    // The grid's rows in those of the global grid (regular grids: as the first row)
    const int nlonsMaxGlobal_;
    std::vector<idx_t> nlonsGlobal_;  // (reduced grids)
    std::vector<idx_t> jlonMin_;      // the global row's point of each row's first
    std::vector<double> lon0_;        // the global rows' first longitudes (radian) if any is not 0 (FFTs sample from 0)
};

// --------------------------------------------------------------------------------------------------------------------

TransMP::Fourier::Fourier(const Grid& grid, const Geometry& geometry, const int truncation,
                          std::unique_ptr<linalg::FFT> fft, const bool fp32, const char* wisdom):
    fft_(geometry.nested ? std::move(fft) : nullptr) {
    if (not fft_) {
        if (not RegularGrid(geometry.global)) {
            throw_NotImplemented("TransMP: reduced grids need an FFT (fft \"OFF\" is for regular grids)", Here());
        }
        transforms_ = std::make_unique<Matrix>(grid, truncation);
    }
    else if (fp32) {
        transforms_ = std::make_unique<FFTs<float>>(grid, geometry, truncation, *fft_, wisdom);
    }
    else {
        transforms_ = std::make_unique<FFTs<double>>(grid, geometry, truncation, *fft_, wisdom);
    }
}

TransMP::Fourier::~Fourier() = default;

void TransMP::Fourier::inverse(const int nb_fields, const double scl_fourier[], double* const gp_fields[]) const {
    transforms_->inverse(nb_fields, scl_fourier, gp_fields);
}

void TransMP::Fourier::inverse(const int nb_fields, const float scl_fourier[], double* const gp_fields[]) const {
    transforms_->inverse(nb_fields, scl_fourier, gp_fields);
}

void TransMP::Fourier::direct(const int nb_fields, const int nb_wind_fields, const double* const gp_fields[],
                              const std::vector<double>& means, double scl_fourier[],
                              const Direction direction) const {
    transforms_->direct(nb_fields, nb_wind_fields, gp_fields, means, scl_fourier, direction);
}

void TransMP::Fourier::direct(const int nb_fields, const int nb_wind_fields, const double* const gp_fields[],
                              const std::vector<double>& means, float scl_fourier[], const Direction direction) const {
    transforms_->direct(nb_fields, nb_wind_fields, gp_fields, means, scl_fourier, direction);
}

// --------------------------------------------------------------------------------------------------------------------

TransMP::Fourier::Matrix::Matrix(const StructuredGrid& grid, const int truncation):
    grid_(grid), truncation_(truncation) {
    const StructuredGrid& g = grid_;
    const idx_t nlonsMax = g.nxmax();
    dft_ = allocate_aligned<double>(2 * eckit::into_unsigned(truncation_ + 1) * eckit::into_unsigned(nlonsMax),
                                    "Fourier coeffs");
    ATLAS_TRACE("Fourier precomputations (NoFFT)");
    size_t idx = 0;
    for (int jm = 0; jm < truncation_ + 1; jm++) {
        const double factor = jm > 0 ? 2. : 1.;
        for (idx_t jlon = 0; jlon < nlonsMax; jlon++) {
            const double lon = g.x(jlon, 0) * util::Constants::degreesToRadians();
            dft_[idx++]      = +std::cos(jm * lon) * factor;  // real part
        }
        for (idx_t jlon = 0; jlon < nlonsMax; jlon++) {
            const double lon = g.x(jlon, 0) * util::Constants::degreesToRadians();
            dft_[idx++]      = -std::sin(jm * lon) * factor;  // imaginary part
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

template <typename Real>
TransMP::Fourier::FFTs<Real>::FFTs(const StructuredGrid& grid, const Geometry& geometry, const int truncation,
                                   linalg::FFT& fft, const char* wisdom):
    grid_(grid),
    regular_(RegularGrid(geometry.global)),
    truncation_(truncation),
    fft_(fft),
    nlonsMaxGlobal_(StructuredGrid(geometry.global).nxmax()),
    jlonMin_(1, 0) {
    const StructuredGrid& g = grid_;
    const StructuredGrid gs_global(geometry.global);
    const idx_t nlats = g.ny();

    // longitudinal location of the domain within the global grid, for the FFTs of cropped grids
    auto wrapAngle = [](double angle) {
        double result = std::fmod(angle, 360.);
        if (result < 0.) {
            result += 360.;
        }
        return result;
    };
    if (regular_) {
        const double lonmin = wrapAngle(g.x(0, 0));
        for (idx_t jlon = 0; jlon < nlonsMaxGlobal_; ++jlon) {
            if (gs_global.x(jlon, 0) < lonmin) {
                jlonMin_[0]++;
            }
        }
    }
    else {
        nlonsGlobal_.resize(nlats);
        jlonMin_.resize(nlats);
        for (idx_t jlat = 0; jlat < nlats; jlat++) {
            const double lonmin = wrapAngle(g.x(0, jlat));
            nlonsGlobal_[jlat]  = gs_global.nx(jlat + geometry.jlatMin);
            jlonMin_[jlat]      = 0;
            for (idx_t jlon = 0; jlon < nlonsGlobal_[jlat]; ++jlon) {
                if (gs_global.x(jlon, jlat + geometry.jlatMin) < lonmin) {
                    jlonMin_[jlat]++;
                }
            }
        }
    }

    // FFTs sample from longitude 0: of rows starting elsewhere (e.g. Slon64x33, from 2.8125 deg), the
    // coefficients are rotated (only then: lon0_ empty otherwise)
    const idx_t nrows = regular_ ? 1 : nlats;
    for (idx_t jlat = 0; jlat < nrows; jlat++) {
        lon0_.push_back(gs_global.x(0, jlat + geometry.jlatMin) * util::Constants::degreesToRadians());
    }
    if (std::all_of(lon0_.begin(), lon0_.end(), [](double lon0) { return lon0 == 0.; })) {
        lon0_.clear();
    }

    ATLAS_TRACE("Fourier precomputations (" + fft_.type() + ")");

    // FFTs with wisdom (whose plans are costly): plans from the wisdom of the cache, and of the direct transforms as
    // well, for the cache to hold their wisdom (the other FFTs plan them in the first direct transform, at no cost to
    // speak of)
    const bool measure = linalg::fft::has_wisdom(fft_.type());
    if (measure && wisdom != nullptr) {
        Log::debug() << "TransMP: FFT wisdom from the cache" << std::endl;
        if (not fft_.import_wisdom(wisdom)) {
            Log::warning() << "TransMP: FFT wisdom of the cache could not be imported (plans made without it)"
                           << std::endl;
        }
    }

    plan(gs_global, geometry, measure);
}

// Plans of the inverse transforms' FFTs, and of the direct ones' if asked
template <typename Real>
void TransMP::Fourier::FFTs<Real>::plan(const StructuredGrid& gs_global, const Geometry& geometry, const bool forward) {
    const idx_t nlats = grid_.ny();

    // plans are for any arrays aligned as these (pooled, as those of each transform, which then reuse them)
    const size_t num_complex = eckit::into_unsigned(nlonsMaxGlobal_ / 2 + 1);
    const size_t howmany     = regular_ ? eckit::into_unsigned(regular_block) : 1;
    PooledBuffer<std::complex<Real>> in(howmany * num_complex);
    PooledBuffer<Real> out(howmany * eckit::into_unsigned(nlonsMaxGlobal_));

    if (regular_) {
        // (whole blocks of latitudes, and the last if it is not whole)
        std::vector<int> blocks;
        if (nlats >= regular_block) {
            blocks.push_back(regular_block);
        }
        if (nlats % regular_block != 0) {
            blocks.push_back(int(nlats % regular_block));
        }
        for (const int nb : blocks) {
            fft_.plan_inverse_c2r_many(nb, nlonsMaxGlobal_, in.data(), out.data());
            if (forward) {
                fft_.plan_forward_r2c_many(nb, nlonsMaxGlobal_, out.data(), in.data());
            }
        }
    }
    else {
        for (idx_t j = 0; j < geometry.nlatsLegDomain; j++) {
            fft_.plan_inverse_c2r(gs_global.nx(geometry.jlatMinLeg + j), in.data(), out.data());
            if (forward) {
                fft_.plan_forward_r2c(gs_global.nx(geometry.jlatMinLeg + j), out.data(), in.data());
            }
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

template <typename Real>
template <typename Value, typename GpValue>
void TransMP::Fourier::FFTs<Real>::inverse_regular(const int nb_fields, const Value scl_fourier[],
                                       GpValue* const gp_fields[]) const {
    const int nlats = grid_.ny();
    const int nlons = grid_.nxmax();
    ATLAS_TRACE("Inverse Fourier Transform (" + fft_.type() + ", RegularGrid)");

    const int num_complex = (nlonsMaxGlobal_ / 2) + 1;
    const int block       = regular_block;
    const int nblocks     = (nlats + block - 1) / block;

    // Blocks of latitudes of each field are independent, each writing its own grid points: shared between threads,
    // each with its scratch (per call, and pooled: concurrent transforms do not share it either)
    atlas_omp_parallel {
        PooledBuffer<std::complex<Real>> in(size_t(block) * size_t(num_complex));
        PooledBuffer<Real> out(size_t(block) * size_t(nlonsMaxGlobal_));

        atlas_omp_pragma(omp for collapse(2) schedule(static))
        for (int jfld = 0; jfld < nb_fields; jfld++) {
            for (int jblock = 0; jblock < nblocks; jblock++) {
                const int jlat0 = jblock * block;
                const int nb    = std::min(block, nlats - jlat0);

                for (int l = 0; l < nb; l++) {
                    std::complex<Real>* coefficients = in.data() + size_t(l) * size_t(num_complex);
                    fourier_coefficients(scl_fourier + fourier_index(jfld, 0, jlat0 + l, 0, nb_fields, nlats),
                                         fourier_index(0, 0, 0, 1, nb_fields, nlats), nlonsMaxGlobal_, truncation_,
                                         coefficients);
                    if (not lon0_.empty()) {
                        rotate(coefficients, std::min(num_complex, truncation_ + 1), lon0_[0], 1);
                    }
                }

                fft_.inverse_c2r_many(nb, nlonsMaxGlobal_, in.data(), out.data());

                // global longitudes from jlonMin_, wrapping around
                GpValue* gp = gp_fields[jfld] + size_t(jlat0) * size_t(nlons);
                for (int l = 0; l < nb; l++) {
                    const Real* row = out.data() + size_t(nlonsMaxGlobal_) * size_t(l);
                    for (int jlon = 0, j = jlonMin_[0]; jlon < nlons; jlon++, j++) {
                        *gp++ = static_cast<GpValue>(row[j < nlonsMaxGlobal_ ? j : j - nlonsMaxGlobal_]);
                    }
                }
            }
        }
    }
}

template <typename Value>
void TransMP::Fourier::Matrix::inverse_as(const int nb_fields, const Value scl_fourier[],
                                          double* const gp_fields[]) const {
    const int nlats = grid_.ny();
    const int nlons = grid_.nxmax();
    ATLAS_TRACE("Inverse Fourier Transform (NoFFT)");
    // The DFT matrix is fp64 (regional grids, not performance-critical): products in fp64 of the
    // Fourier coefficients (rows: real/imaginary of m = 0..truncation; columns: latitudes then fields), fields
    // contiguous, then copied to the fields
    const size_t nrows      = size_t(truncation_ + 1) * 2;
    const size_t size_field = size_t(nlons) * size_t(nlats);
    PooledBuffer<double> scl_fourier_fp64(nrows * size_t(nb_fields) * size_t(nlats));
    PooledBuffer<double> gp_fp64(size_field * size_t(nb_fields));
    for (int jfld = 0, col = 0; jfld < nb_fields; jfld++) {
        for (int jlat = 0; jlat < nlats; jlat++, col++) {
            for (int jm = 0; jm <= truncation_; jm++) {
                for (int imag = 0; imag < 2; imag++) {
                    scl_fourier_fp64[size_t(imag + 2 * jm) + nrows * size_t(col)] =
                        scl_fourier[fourier_index(jfld, imag, jlat, jm, nb_fields, nlats)];
                }
            }
        }
    }

    matrix_multiply(dft_.get(), scl_fourier_fp64.data(), gp_fp64.data(), nlons, (truncation_ + 1) * 2,
                    nb_fields * nlats, linalg::dense::Backend{});

    for (int jfld = 0; jfld < nb_fields; jfld++) {
        const double* gp = gp_fp64.data() + size_field * size_t(jfld);
        std::copy(gp, gp + size_field, gp_fields[jfld]);
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Reduced grids: one FFT per field and latitude, their inputs gathered for a block of consecutive latitudes and all
// fields at a time: per m, the latitudes of a block are contiguous (per field), so the coefficients (m-slowest, as the
// Legendre transform writes them) are read in runs of block x 16 bytes rather than 16 bytes 2 x nlats x nb_fields
// apart (each its own cache line and page: on x86 that gather took over the FFTs for many fields); the block's FFT
// inputs, rows per latitude and field, are written sequentially in m, and stay in cache for the FFTs that follow
template <typename Real>
template <typename Value, typename GpValue>
void TransMP::Fourier::FFTs<Real>::inverse_reduced(const int nb_fields, const Value scl_fourier[],
                                       GpValue* const gp_fields[]) const {
    const StructuredGrid& g = grid_;
    const int nlats         = g.ny();
    ATLAS_TRACE("Inverse Fourier Transform (" + fft_.type() + ", ReducedGrid)");

    using Complex                    = std::complex<Real>;
    const std::vector<size_t> offset = row_offsets(g);  // of each latitude in the grid-point fields
    const FourierBlocks<Real> blocks(int(*std::max_element(nlonsGlobal_.begin(), nlonsGlobal_.end())) / 2 + 1,
                                     nb_fields);
    const size_t row  = blocks.row;
    const int block   = blocks.nlats;
    const size_t step = fourier_index(0, 0, 0, 1, nb_fields, nlats);  // between consecutive m

    // Blocks of latitudes are independent, each writing its own grid points: shared between threads, each with its
    // scratch (per call, and pooled), and dealt out in turn, as rows are shorter towards the poles
    atlas_omp_parallel {
        PooledBuffer<Complex> in(size_t(block) * size_t(nb_fields) * row);
        PooledBuffer<Real> out(nlonsMaxGlobal_);

        atlas_omp_pragma(omp for schedule(static, 1))
        for (int jlat0 = 0; jlat0 < nlats; jlat0 += block) {
            const int nb = std::min(block, nlats - jlat0);
            auto row_of  = [&](int l, int jfld) {
                return in.data() + (size_t(l) * size_t(nb_fields) + size_t(jfld)) * row;
            };

            // gather: per m, the block's latitudes (contiguous) of each field; coefficients beyond a latitude's FFT
            // size (n / 2 + 1, near the poles) are not used, those up to it beyond the truncation are zero
            int ncopy_max = 0;
            for (int l = 0; l < nb; ++l) {
                ncopy_max = std::max(ncopy_max, std::min(int(nlonsGlobal_[jlat0 + l]) / 2 + 1, truncation_ + 1));
            }
            for (int jm = 0; jm < ncopy_max; ++jm) {
                for (int jfld = 0; jfld < nb_fields; ++jfld) {
                    const Value* f =
                        scl_fourier + fourier_index(jfld, 0, jlat0, 0, nb_fields, nlats) + step * size_t(jm);
                    for (int l = 0; l < nb; ++l) {
                        row_of(l, jfld)[jm] = {static_cast<Real>(f[2 * l]), static_cast<Real>(f[2 * l + 1])};
                    }
                }
            }

            for (int l = 0; l < nb; ++l) {
                const int jlat        = jlat0 + l;
                const int n           = nlonsGlobal_[jlat];
                const int num_complex = n / 2 + 1;
                const int ncopy       = std::min(num_complex, truncation_ + 1);
                const int nx          = g.nx(jlat);
                for (int jfld = 0; jfld < nb_fields; ++jfld) {
                    Complex* coeffs = row_of(l, jfld);
                    std::fill(coeffs + ncopy, coeffs + num_complex, Complex{});
                    if (not lon0_.empty()) {
                        rotate(coeffs, ncopy, lon0_[jlat], 1);
                    }
                    fft_.inverse_c2r(n, coeffs, out.data());

                    // global longitudes from jlonMin_, wrapping around
                    GpValue* gp = gp_fields[jfld] + offset[jlat];
                    for (int jlon = 0, j = jlonMin_[jlat]; jlon < nx; jlon++, j++) {
                        gp[jlon] = static_cast<GpValue>(out[j < n ? j : j - n]);
                    }
                }
            }
        }
    }
}

// --------------------------------------------------------------------------------------------------------------------

// Grid points (u, v divided by cos(lat)) to Fourier coefficients, per latitude: placed in its global row (from
// jlonMin_, wrapping around; zero elsewhere on cropped grids), forward FFT, scaled (direct: 1 / n; adjoint: the
// transpose of the inverse FFT's real part, 2 for 0 < m < n / 2), up to the truncation and the latitude's n / 2.
// Reduced grids: the FFTs of a block of latitudes and all fields, scattered per m in runs of the block's latitudes (as
// inverse_reduced gathers them)
template <typename Real>
template <typename Acc, typename GpValue>
void TransMP::Fourier::FFTs<Real>::direct_as(const int nb_fields, const int nb_wind_fields,
                                             const GpValue* const gp_fields[], const std::vector<double>& means,
                                             Acc scl_fourier[], const Direction direction) const {
    ATLAS_TRACE("Direct Fourier Transform (" + fft_.type() + ")");
    using Complex           = std::complex<Real>;
    const StructuredGrid& g = grid_;
    const int nlats         = g.ny();
    const bool direct       = direction == Direction::direct;

    std::vector<double> coslatinvs(eckit::into_unsigned(nlats));
    for (int jlat = 0; jlat < nlats; jlat++) {
        coslatinvs[jlat] = 1. / std::cos(g.y(jlat) * util::Constants::degreesToRadians());
    }

    // one row: the field's values at a latitude in its global row, less its mean
    auto place = [&](Real* row, int n, int jlat, int jfld, const GpValue* gp) {
        const idx_t nx     = g.nx(jlat);
        const double scale = jfld < nb_wind_fields ? coslatinvs[jlat] : 1.;
        if (nx < n) {
            std::fill(row, row + n, Real(0));
        }
        const idx_t j0 = jlonMin_[regular_ ? 0 : jlat];
        for (idx_t jlon = 0, j = j0; jlon < nx; jlon++, j++) {
            row[j < n ? j : j - n] = static_cast<Real>(static_cast<double>(gp[jlon]) * scale - means[jfld]);
        }
    };

    // the coefficient of wavenumber m (imaginary part zero for m = 0 and n / 2, as the inverse FFT ignores it)
    auto store = [direct](Acc* dst, const Complex& c, int jm, int n) {
        const bool real   = jm == 0 || 2 * jm == n;
        const double scl  = direct ? 1. / double(n) : (real ? 1. : 2.);
        dst[0]            = static_cast<Acc>(c.real() * scl);
        dst[1]            = real ? Acc(0) : static_cast<Acc>(c.imag() * scl);
    };

    if (regular_) {
        const int n           = nlonsMaxGlobal_;
        const int num_complex = n / 2 + 1;
        const int ncopy       = std::min(num_complex, truncation_ + 1);
        const size_t nx       = eckit::into_unsigned(g.nx(0));
        const int block       = regular_block;
        const int nblocks     = (nlats + block - 1) / block;

        // (blocks of latitudes of each field shared between threads, as the inverse transform)
        atlas_omp_parallel {
            PooledBuffer<Real> in(size_t(block) * size_t(n));
            PooledBuffer<Complex> out(size_t(block) * size_t(num_complex));

            atlas_omp_pragma(omp for collapse(2) schedule(static))
            for (int jfld = 0; jfld < nb_fields; jfld++) {
                for (int jblock = 0; jblock < nblocks; jblock++) {
                    const int jlat0 = jblock * block;
                    const int nb    = std::min(block, nlats - jlat0);

                    for (int l = 0; l < nb; l++) {
                        place(in.data() + size_t(n) * size_t(l), n, jlat0 + l, jfld,
                              gp_fields[jfld] + size_t(jlat0 + l) * nx);
                    }

                    fft_.forward_r2c_many(nb, n, in.data(), out.data());

                    for (int l = 0; l < nb; l++) {
                        Complex* coefficients = out.data() + size_t(num_complex) * size_t(l);
                        if (not lon0_.empty()) {
                            rotate(coefficients, ncopy, lon0_[0], -1);
                        }
                        for (int jm = 0; jm < ncopy; jm++) {
                            store(scl_fourier + fourier_index(jfld, 0, jlat0 + l, jm, nb_fields, nlats),
                                  coefficients[jm], jm, n);
                        }
                    }
                }
            }
        }
        return;
    }

    const std::vector<size_t> offset = row_offsets(g);  // of each latitude in the grid-point fields
    const FourierBlocks<Real> blocks(int(*std::max_element(nlonsGlobal_.begin(), nlonsGlobal_.end())) / 2 + 1,
                                     nb_fields);
    const size_t row  = blocks.row;
    const int block   = blocks.nlats;
    const size_t step = fourier_index(0, 0, 0, 1, nb_fields, nlats);  // between consecutive m

    // (blocks of latitudes shared between threads, as the inverse transform)
    atlas_omp_parallel {
        PooledBuffer<Complex> out(size_t(block) * size_t(nb_fields) * row);
        PooledBuffer<Real> in(nlonsMaxGlobal_);

        atlas_omp_pragma(omp for schedule(static, 1))
        for (int jlat0 = 0; jlat0 < nlats; jlat0 += block) {
            const int nb = std::min(block, nlats - jlat0);
            auto row_of  = [&](int l, int jfld) {
                return out.data() + (size_t(l) * size_t(nb_fields) + size_t(jfld)) * row;
            };

            int ncopy_max = 0;
            for (int l = 0; l < nb; ++l) {
                const int jlat = jlat0 + l;
                const int n    = nlonsGlobal_[jlat];
                ncopy_max      = std::max(ncopy_max, std::min(n / 2 + 1, truncation_ + 1));
                for (int jfld = 0; jfld < nb_fields; ++jfld) {
                    place(in.data(), n, jlat, jfld, gp_fields[jfld] + offset[jlat]);
                    fft_.forward_r2c(n, in.data(), row_of(l, jfld));
                    if (not lon0_.empty()) {
                        rotate(row_of(l, jfld), std::min(n / 2 + 1, truncation_ + 1), lon0_[jlat], -1);
                    }
                }
            }

            // scatter: per m, the block's latitudes (contiguous) of each field
            for (int jm = 0; jm < ncopy_max; ++jm) {
                for (int jfld = 0; jfld < nb_fields; ++jfld) {
                    Acc* f = scl_fourier + fourier_index(jfld, 0, jlat0, 0, nb_fields, nlats) + step * size_t(jm);
                    for (int l = 0; l < nb; ++l) {
                        const int n = nlonsGlobal_[jlat0 + l];
                        if (jm < std::min(n / 2 + 1, truncation_ + 1)) {
                            store(f + 2 * l, row_of(l, jfld)[jm], jm, n);
                        }
                    }
                }
            }
        }
    }
}

template class TransMP::Fourier::FFTs<double>;
template class TransMP::Fourier::FFTs<float>;

}  // namespace atlas::trans::mp
