/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/LegendreCacheCreatorMP.h"

#include <cmath>
#include <sstream>
#include <string>

#include "eckit/types/FloatCompare.h"
#include "eckit/utils/MD5.h"
#include "eckit/utils/SafeCasts.h"

#include "atlas/grid.h"
#include "atlas/option.h"
#include "atlas/runtime/Exception.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/mp/TransMP.h"
#include "atlas/trans/mp/TransMPCache.h"
#include "atlas/trans/mp/TransMPDetail.h"
#include "atlas/trans/mp/TransMPFourier.h"

namespace atlas {
namespace trans::mp {

namespace {
static LegendreCacheCreatorBuilder<LegendreCacheCreatorMP> builder("mp");
}

namespace {

std::string truncate(const std::string& str) {
    const size_t trunc = std::min<size_t>(10, str.size());
    return str.substr(0, trunc);
}

std::string hash(const Grid& grid) {
    eckit::MD5 h;

    StructuredGrid structured(grid);
    if (structured && not grid.projection()) {
        for (auto& y : structured.y()) {
            h.add(std::lround(y * 1.e8));
        }
    }
    else {
        grid.hash(h);
    }
    return truncate(h.digest());
}

// If the cache holds tables: as the transform creating it uses them ("legendre", see TransMP)
bool with_tables(const eckit::Configuration& config) {
    return detail::option(config, "legendre", "ATLAS_TRANS_MP_LEGENDRE", "on-the-fly") == "table";
}

// @param fft_with_wisdom the FFT (and its precision), if its wisdom is cached (none otherwise)
std::string hash(const eckit::Configuration& config, const std::string& fft_with_wisdom) {
    eckit::MD5 h;

    // what changes the cache: the working precision, how the tables are computed, and what it holds (tables, the
    // wisdom of an FFT that has any); defaults are not added
    // (as "precision" before it was "legendre_precision": the same caches, by the same names)
    if (auto precision = config.getString("legendre_precision", "fp64"); precision != "fp64") {
        h << "precision" << precision;
    }
    if (not with_tables(config)) {
        // (caches named before they could be without tables hold them)
        h << "legendre" << "on-the-fly";
    }
    if (not fft_with_wisdom.empty()) {
        h << "fft" << fft_with_wisdom;
    }

    return truncate(h.digest());
}

}  // namespace

std::string LegendreCacheCreatorMP::uid() const {
    if (unique_identifier_.empty()) {
        std::ostringstream stream;
        auto give_up = [&]() {
            // We cannot make more assumptions on reusability for different grids
            stream << "grid-" << hash(grid_);
        };
        stream << "mp-T" << truncation_ << "-";
        StructuredGrid structured(grid_);
        if (grid_.projection()) {
            give_up();
        }
        else if (GaussianGrid(grid_)) {
            // Same cache for any global Gaussian grid
            stream << "GaussianN" << GaussianGrid(grid_).N();
        }
        else if (RegularLonLatGrid(grid_)) {
            // Same cache for any global regular grid
            auto g = RegularLonLatGrid(grid_);

            const double dy_2 = 90. / double(g.ny());
            bool shifted_lat  = eckit::types::is_approximately_equal(g.y().front(), 90. - dy_2) &&
                                eckit::types::is_approximately_equal(g.y().back(), -90. + dy_2);
            bool standard_lat = eckit::types::is_approximately_equal(g.y().front(), 90.) &&
                                eckit::types::is_approximately_equal(g.y().back(), -90.);

            if (standard_lat) {
                stream << "L"
                       << "-ny" << g.ny();
            }
            else if (shifted_lat) {
                stream << "S"
                       << "-ny" << g.ny();
            }
            else {  // I don't think we get here, but just in case, give up
                give_up();
            }
        }
        else if (RegularGrid(grid_) && structured.yspace().type() == "linear") {
            RectangularDomain domain(grid_.domain());
            ATLAS_ASSERT(domain);
            stream << "Regional";
            stream << "-south" << domain.ymin();
            stream << "-north" << domain.ymax();
            stream << "-ny" << structured.ny();
        }
        else {  // It gets too complicated, so let's not be smart
            give_up();
        }
        std::string fft_with_wisdom;
        if (TransMP::Fourier::has_wisdom(config_)) {
            // (wisdom is of a precision, and of the lengths of the rows, which the names above do not tell apart:
            // octahedral, classic and regular Gaussian grids of one N, regular grids of other longitudes)
            eckit::MD5 rows;
            if (structured) {
                for (const idx_t nx : structured.nx()) {
                    rows.add(static_cast<long>(nx));
                }
            }
            fft_with_wisdom = TransMP::Fourier::backend_name(config_) +
                              (TransMP::Fourier::fp32(config_) ? "-fp32-" : "-") + truncate(rows.digest());
        }
        stream << "-OPT" << hash(config_, fft_with_wisdom);
        unique_identifier_ = stream.str();
    }
    return unique_identifier_;
}

LegendreCacheCreatorMP::~LegendreCacheCreatorMP() = default;

LegendreCacheCreatorMP::LegendreCacheCreatorMP(const Grid& grid, int truncation, const eckit::Configuration& config):
    grid_(grid), truncation_(truncation), config_(config) {}

bool LegendreCacheCreatorMP::supported() const {
    if (not StructuredGrid(grid_)) {
        return false;
    }
    if (grid_.projection()) {
        return false;
    }
    return true;
}

bool LegendreCacheCreatorMP::cacheable() const {
    // (regional grids, not a crop of a global grid, are transformed without FFT, so have no FFT wisdom)
    const bool wisdom = TransMP::Fourier::has_wisdom(config_) && grid_.domain().global();
    return supported() && (with_tables(config_) || wisdom);
}

// (grids not supported() are left to the transform, which throws)
// Nothing to cache: callers asking cacheable() set up transforms without a cache; callers that don't (MIR up to 2.0)
// get the smallest valid cache, the trailer alone, which transforms read as none
void LegendreCacheCreatorMP::create(const std::string& path) const {
    if (supported() && not cacheable()) {
        CacheFile(path).end(CacheTables(), "");
        return;
    }
    Trans tmp(grid_, truncation_, config_ | option::type("mp") | option::write_legendre(path));
}

Cache LegendreCacheCreatorMP::create() const {
    if (supported() && not cacheable()) {
        const Cache cache = LegendreCache(cache_size(CacheTables(), ""));
        write_cache_end(const_cast<void*>(cache.legendre().data()), CacheTables(), "");  // (memory owned by the cache)
        return cache;
    }
    util::Config export_legendre("export_legendre", true);
    Trans tmp(grid_, truncation_, config_ | option::type("mp") | export_legendre);
    const auto* impl = dynamic_cast<const TransMP*>(tmp.get());
    ATLAS_ASSERT(impl != nullptr);
    return impl->export_legendre();
}

// The tables, if any; FFT wisdom ("fftw-measure": 0.75 MB for O640, 1.55 MB for O1280) is allowed 4 MB
size_t LegendreCacheCreatorMP::estimate() const {
    if (not cacheable()) {
        return 0;
    }
    const size_t bytes  = config_.getString("legendre_precision", "fp64") == "fp32" ? sizeof(float) : sizeof(double);
    const size_t T      = eckit::into_unsigned(truncation_);
    const size_t tables = with_tables(config_) ? T * T * T / 2 * bytes : 0;
    const size_t wisdom = TransMP::Fourier::has_wisdom(config_) ? size_t(4) << 20 : 0;
    return tables + wisdom + sizeof(CacheTrailer);
}


}  // namespace trans::mp
}  // namespace atlas
