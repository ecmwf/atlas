/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMP.h"

#include <string>

#include "eckit/log/Bytes.h"

#include "atlas/domain.h"
#include "atlas/grid/Iterator.h"
#include "atlas/grid/StructuredGrid.h"
#include "atlas/parallel/mpi/mpi.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/VorDivToUV.h"
#include "atlas/trans/detail/TransFactory.h"
#include "atlas/trans/local/VorDivToUVLocal.h"
#include "atlas/trans/mp/LegendrePolynomialsMP.h"
#include "atlas/trans/mp/TransMPCache.h"
#include "atlas/trans/mp/TransMPDetail.h"
#include "atlas/trans/mp/TransMPFourier.h"
#include "atlas/trans/mp/TransMPGeometry.h"
#include "atlas/trans/mp/TransMPLegendre.h"
#include "atlas/trans/mp/TransMPRegional.h"
#include "atlas/trans/mp/TransMPVorDiv.h"
#include "atlas/util/Constants.h"

namespace atlas {
namespace trans::mp {

using namespace detail;

namespace {
static TransBuilderGrid<TransMP> builder("mp", "mp");

// Spectral vorticity/divergence to U/V is shared with "local" (cheap, O(T^2)), registered under "mp" so that clients
// selecting a backend by name (e.g. MIR) find it
static VorDivToUVBuilder<VorDivToUVLocal> vordiv_to_uv_builder("mp");

TransMP::Precision precision(const eckit::Configuration& config) {
    const auto value = config.getString("precision", "fp64");
    if (value == "fp64") {
        return TransMP::Precision::fp64;
    }
    if (value == "fp32") {
        return TransMP::Precision::fp32;
    }
    ATLAS_THROW_EXCEPTION("TransMP: precision \"" << value << "\" is not one of the supported: fp64, fp32");
}

// Direct transforms in fp32: products accumulated in fp64 ("fp64", default) or in the working precision
bool dirtrans_accumulation_fp64(const eckit::Configuration& config) {
    const auto value = config.getString("dirtrans_accumulation", "fp64");
    if (value != "fp64" && value != "working") {
        ATLAS_THROW_EXCEPTION("TransMP: dirtrans_accumulation \"" << value
                                                                  << "\" is not one of the supported: fp64, working");
    }
    return value == "fp64";
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

TransMP::TransMP(const Cache& cache, const Grid& grid, const Domain& domain, const long truncation,
                 const eckit::Configuration& config):
    // the spectral function space's undistributed layout (all coefficients on the task), which it names "local"
    spectral_(static_cast<int>(truncation), util::Config("backend", "local")),
    grid_(grid, domain),
    truncation_(static_cast<int>(truncation)),
    cache_(cache),
    precision_(mp::precision(config)),
    dirtrans_accumulation_fp64_(mp::dirtrans_accumulation_fp64(config)),
    dirtrans_remove_mean_(config.getBool("dirtrans_remove_mean", true)),
    warning_(config.getInt("warning", 1)),
    precompute_(config.getBool("precompute", false)) {
    ATLAS_TRACE("TransMP constructor");
    ATLAS_ASSERT_MSG(truncation_ > 0, "TransMP: truncation " + std::to_string(truncation_) + " is not > 0");

    // (the options of every part are validated, whichever the grid)
    const CacheContents contents(cache.legendre());
    auto fft              = Fourier::backend(config);
    auto legendre_options = Legendre::options(config, contents.tables != nullptr);
    regional_             = std::make_unique<Regional>(*this, config);
    vordiv_               = std::make_unique<VorDiv>(truncation_);

    if (mpi::size() > 1) {
        ATLAS_THROW_EXCEPTION("TransMP: one MPI task only");
    }

    if (not StructuredGrid(grid_) || grid_.projection()) {
        // Unstructured grids: polynomials per point, precomputed (here) or computed in turn (see invtrans_unstructured)
        if (precompute_) {
            ATLAS_TRACE("Legendre precomputations (unstructured)");
            const size_t size = legendre_size(eckit::into_unsigned(truncation_ + 1));
            const size_t npts = eckit::into_unsigned(grid_.size());
            if (warning()) {
                Log::warning() << "TransMP: precomputing the Legendre polynomials of each point of an unstructured "
                                  "grid: "
                               << eckit::Bytes(sizeof(double) * size * npts) << " ("
                               << eckit::Bytes(sizeof(double) * size) << " for each of " << npts << " points)"
                               << std::endl;
            }
            unstructured_legendre_.resize(size * npts);
            LegendrePolynomialsWorkspace workspace(truncation_ + 1);
            size_t ip = 0;
            for (const PointLonLat p : grid_.lonlat()) {
                compute_legendre_polynomials_lat(p.lat() * util::Constants::degreesToRadians(),
                                                 unstructured_legendre_.data() + size * ip++, workspace);
            }
        }
        if (not legendre_options.write.empty()) {
            throw_NotImplemented(
                "Caching for unstructured grids or structured grids with projections not yet implemented", Here());
        }
        return;
    }

    // (the FFTs first: the wisdom of their plans, if any, goes into the cache written or exported with the tables)
    geometry_ = std::make_unique<Geometry>(grid, domain, grid_, truncation_);
    fourier_  = std::make_unique<Fourier>(grid_, *geometry_, truncation_, std::move(fft), Fourier::fp32(config),
                                          contents.wisdom);
    if (legendre_options.export_cache || not legendre_options.write.empty()) {
        legendre_options.wisdom = fourier_->wisdom();
    }
    legendre_ = std::make_unique<Legendre>(*geometry_, truncation_, precision_, contents, legendre_options);

    Log::debug() << "TransMP set up with:\n"
                 << " - grid: " << grid.name() << '\n'
                 << " - truncation: " << truncation_ << '\n';
    if (not domain.global()) {
        Log::debug() << " - domain: " << domain << '\n';
    }
    if (GlobalDomain(domain)) {
        if (GlobalDomain(domain).west() != 0.) {
            Log::debug() << " - global domain with modified west: " << GlobalDomain(domain).west() << '\n';
        }
    }
    Log::debug() << " - fft: " << fourier_->backend() << '\n'
                 << " - matrix_multiply: " << config.getString("matrix_multiply", "auto") << '\n'
                 << " - legendre_cache: " << std::boolalpha << (cache.legendre().data() != nullptr) << " (tables "
                 << (contents.tables != nullptr) << ", FFT wisdom " << (contents.wisdom != nullptr) << ")\n"
                 << " - legendre: " << (legendre_->on_the_fly() ? "on-the-fly" : "table") << '\n'
                 << " - simd: " << to_string(legendre_options.otf.instruction_set) << std::endl;
}

// --------------------------------------------------------------------------------------------------------------------

TransMP::TransMP(const Grid& grid, const long truncation, const eckit::Configuration& config):
    TransMP(Cache(), grid, grid.domain(), truncation, config) {}

TransMP::TransMP(const Grid& grid, const Domain& domain, const long truncation, const eckit::Configuration& config):
    TransMP(Cache(), grid, domain, truncation, config) {}

TransMP::TransMP(const Cache& cache, const Grid& grid, const long truncation, const eckit::Configuration& config):
    TransMP(cache, grid, grid.domain(), truncation, config) {}

// --------------------------------------------------------------------------------------------------------------------

TransMP::~TransMP() = default;

// --------------------------------------------------------------------------------------------------------------------

const functionspace::Spectral& TransMP::spectral() const {
    return spectral_;
}

bool TransMP::warning() const {
    return warning_ > 0 && grid_.size() >= warning_;
}

Cache TransMP::export_legendre() const {
    return legendre_ ? legendre_->exported() : Cache();
}

}  // namespace trans::mp
}  // namespace atlas
