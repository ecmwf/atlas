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

#include <cctype>
#include <cmath>
#include <sstream>
#include <string>

#include "eckit/types/FloatCompare.h"
#include "eckit/utils/MD5.h"
#include "eckit/utils/SafeCasts.h"

#include "atlas/grid.h"
#include "atlas/linalg/fft/Backend.h"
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

// @param fft_with_wisdom what the wisdom of the FFT is of, if it has any (see wisdom_name; none otherwise)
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

// The latitudes of a grid, by its kind where that tells them: what Legendre tables are of
std::string latitudes_name(const Grid& grid) {
    std::ostringstream stream;
    auto give_up = [&]() {
        // We cannot make more assumptions on reusability for different grids
        stream << "grid-" << hash(grid);
    };

    StructuredGrid structured(grid);
    if (grid.projection()) {
        give_up();
    }
    else if (GaussianGrid(grid)) {
        // Same cache for any global Gaussian grid
        stream << "GaussianN" << GaussianGrid(grid).N();
    }
    else if (RegularLonLatGrid(grid)) {
        // Same cache for any global regular grid
        auto g = RegularLonLatGrid(grid);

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
    else if (RegularGrid(grid) && structured.yspace().type() == "linear") {
        RectangularDomain domain(grid.domain());
        ATLAS_ASSERT(domain);
        stream << "Regional";
        stream << "-south" << domain.ymin();
        stream << "-north" << domain.ymax();
        stream << "-ny" << structured.ny();
    }
    else {  // It gets too complicated, so let's not be smart
        give_up();
    }

    return stream.str();
}

}  // namespace

// What the FFT wisdom of a grid's transforms is of, none if the FFT has no wisdom: the FFT and its precision, the
// lengths of the grid's rows (one plan for each), and the library that measured the plans
std::string LegendreCacheCreatorMP::wisdom_name() const {
    if (not TransMP::Fourier::has_wisdom(config_)) {
        return {};
    }

    eckit::MD5 rows;
    if (const StructuredGrid structured(grid_); structured) {
        for (const idx_t nx : structured.nx()) {
            rows.add(static_cast<long>(nx));
        }
    }

    // (as the library names itself, of characters for a file name)
    const std::string backend = TransMP::Fourier::backend_name(config_);
    std::string library       = linalg::fft::wisdom_library(backend);
    for (char& c : library) {
        if (not std::isalnum(static_cast<unsigned char>(c)) && c != '.' && c != '-') {
            c = '_';
        }
    }

    return backend + (TransMP::Fourier::fp32(config_) ? "-fp32" : "-fp64") + "-rows" + truncate(rows.digest()) + "-" +
           library;
}

// A cache is named by what it holds, to be found again by every transform it serves and by no other:
//
// 1. Legendre tables ("legendre" "table"). They are of the truncation, of the grid's latitudes (the lengths of its
//    rows do not matter: octahedral, classic and regular Gaussian grids of one N share them) and of their precision
//    ("legendre_precision"): "mp-T<truncation>-<latitudes>-OPT<hash of the options>"
//
// 2. FFT wisdom, of an FFT with measured plans ("fft" "fftw-measure"). It is of the lengths of the grid's rows, of
//    the precision of the FFTs ("fft_precision") and of the FFTW library that measured the plans (which refuses the
//    wisdom of another). It is not of the truncation, nor of anything of the Legendre transforms, so without tables
//    (the default: polynomials on the fly) one cache serves every truncation transformed to a grid, in either
//    direction: "mp-<fft>-<precision>-rows<hash of the lengths>-<library>"
//
//    A plan is in fact of the length of one row (its direction and precision), not of the grid: rows of one length
//    in two grids have the same plan (those of O640 are all among those of O1280), and where a row starts in
//    longitude does not matter (that is applied to the coefficients, not by the FFT). Naming by the set of lengths,
//    so by the grid, is a compromise with the caller's cache (as MIR's), which makes a file once under a name and
//    never updates it: wisdom kept by length would be one file that grows as grids are met.
//
// 3. Both, in one file, found again only by what both are of: named as 1., the hash also of what 2. is named by
//
// Nothing cached (see cacheable) is named as 1. Options not above change no cache: the polar cutoff and the choice of
// products are applied by the transform, to the same tables.
std::string LegendreCacheCreatorMP::uid() const {
    if (unique_identifier_.empty()) {
        const std::string wisdom = wisdom_name();

        // (without tables, a cache is the wisdom)
        const bool wisdom_only = not with_tables(config_) && cacheable();

        std::ostringstream stream;
        if (wisdom_only) {
            stream << "mp-" << wisdom;
        }
        else {
            stream << "mp-T" << truncation_ << "-" << latitudes_name(grid_) << "-OPT" << hash(config_, wisdom);
        }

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
