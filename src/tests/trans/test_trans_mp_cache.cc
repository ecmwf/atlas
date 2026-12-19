/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// The cache of the "mp" spectral transforms, and the wisdom of their FFTs:
// - a cache holds what the transform creating it uses: Legendre tables ("legendre": "table"), the wisdom of its FFT
//   if it has any ("fft": "fftw-measure", FFTW's wisdom of measured plans), and a trailer saying so (see
//   TransMPCache.h)
// - a transform using neither has nothing to cache: its configuration is not "cacheable", and no cache is made
// - measured plans come from the wisdom of a cache, and are kept by the process (see linalg::FFTWMeasure)
// - without FFTW's threads library, "fftw-measure" is "fftw-estimate"
// All on O32 (or F32, a regular grid) at T31, with one field.

#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "eckit/filesystem/PathName.h"

#include "atlas/grid.h"
#include "atlas/library.h"
#include "atlas/linalg/fft.h"
#include "atlas/linalg/fft/FFTWMeasure.h"
#include "atlas/option.h"
#include "atlas/trans/LegendreCacheCreator.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/mp/TransMPCache.h"

#include "tests/AtlasTestEnvironment.h"
#include "tests/trans/TransMPTestTools.h"

namespace atlas {
namespace test {

using trans::Cache;
using trans::LegendreCache;
using trans::LegendreCacheCreator;
using trans::Trans;
using trans::mp::CacheContents;
using trans::mp::CacheTrailer;
using linalg::FFTWMeasure;

namespace {

const int T = 31;
const Grid grid("O32");

bool fftw() {
    return linalg::fft::available("fftw-estimate");
}

const util::Config mp       = option::type("mp");
const util::Config table    = mp | util::Config("legendre", "table");
const util::Config measure  = mp | util::Config("fft", "fftw-measure");
const util::Config estimate = mp | util::Config("fft", fftw() ? "fftw-estimate" : "pocketfft");  // (both no wisdom)

// if the build has FFTW with measured plans (otherwise "fftw-measure" is "fftw-estimate", or an error without FFTW)
bool measured_plans() {
    return linalg::fft::available("fftw-measure");
}

// measured and estimated plans are different algorithms: their transforms agree to rounding
const double rounding = 1.e-13;

std::vector<double> field(const Trans& trans) {
    return invtrans(trans, random_spectra(T, 1), 1);
}

Cache create_cache(const util::Config& config) {
    return LegendreCacheCreator(grid, T, config).create();
}

std::string uid(const util::Config& config) {
    return LegendreCacheCreator(grid, T, config).uid();
}

std::vector<char> bytes(const Cache& cache) {
    auto* begin = static_cast<const char*>(cache.legendre().data());
    return std::vector<char>(begin, begin + cache.legendre().size());
}

// a cache of wisdom only, in memory
std::vector<char> wisdom_cache(const std::string& wisdom) {
    std::vector<char> cache(trans::mp::cache_size(trans::mp::CacheTables(), wisdom));
    trans::mp::write_cache_end(cache.data(), trans::mp::CacheTables(), wisdom);
    return cache;
}

// a cache of only a trailer: one holding nothing (no transform makes it: there is nothing to cache)
const std::vector<char> trailer_bytes = wisdom_cache("");
const LegendreCache trailer_only(trailer_bytes.data(), trailer_bytes.size());

// (a file of this test's alone: the test also runs with an FFT as the library's, possibly side by side)
eckit::PathName new_file(const std::string& name) {
    const std::string fft = atlas::Library::instance().linalgFFTBackend();
    eckit::PathName path(fft.empty() ? name : fft + "-" + name);
    if (path.exists()) {
        path.unlink();
    }
    return path;
}

}  // namespace

//-----------------------------------------------------------------------------
// The cache: tables, wisdom, trailer

CASE("no cache: nothing in it") {
    const CacheContents contents{Cache().legendre()};
    EXPECT(not contents.given);
    EXPECT(contents.tables == nullptr);
    EXPECT(contents.wisdom == nullptr);
}

CASE("cache of only a trailer: nothing in it either, and a transform given it is as one without cache") {
    const CacheContents contents(trailer_only.legendre());
    EXPECT(contents.given);
    EXPECT(contents.tables == nullptr);
    EXPECT(contents.wisdom == nullptr);

    EXPECT(field(Trans(trailer_only, grid, T, estimate)) == field(Trans(grid, T, estimate)));
}

CASE("cache of tables: the tables, then the trailer") {
    const Cache cache = create_cache(table | estimate);
    const CacheContents contents(cache.legendre());
    EXPECT(contents.tables == cache.legendre().data());
    EXPECT(contents.tables_bytes + sizeof(CacheTrailer) == cache.legendre().size());
    EXPECT(contents.wisdom == nullptr);

    EXPECT(field(Trans(cache, grid, T, table)) == field(Trans(grid, T, table)));
}

CASE("not a cache (tables without their trailer, as a file cut short): not used") {
    const Cache cache = create_cache(table | estimate);
    const CacheContents contents(cache.legendre());
    const LegendreCache tables_only(contents.tables, contents.tables_bytes);

    const CacheContents cut(tables_only.legendre());
    EXPECT(cut.given);
    EXPECT(cut.tables == nullptr);
    EXPECT(cut.wisdom == nullptr);

    EXPECT(field(Trans(tables_only, grid, T, table)) == field(Trans(cache, grid, T, table)));
}

CASE("cache of tables of another truncation: an error") {
    const Cache cache = create_cache(table | estimate);
    EXPECT_THROWS(Trans(cache, grid, T - 1, table));
    EXPECT_THROWS(Trans(cache, Grid("O48"), T, table));
}

CASE("cache with tables: used by default; without tables: on the fly by default") {
    const auto on_the_fly = field(Trans(grid, T, mp));
    const auto tables     = field(Trans(grid, T, table));
    EXPECT(on_the_fly != tables);  // (to rounding only)

    EXPECT(field(Trans(create_cache(table), grid, T, mp)) == tables);
    EXPECT(field(Trans(trailer_only, grid, T, mp)) == on_the_fly);
}

CASE("tables asked of a cache without them: computed") {
    EXPECT(field(Trans(trailer_only, grid, T, table)) == field(Trans(grid, T, table)));
}

CASE("cache in a file: the same bytes as in memory") {
    const auto path = new_file("test_trans_mp_cache.legendre");
    const LegendreCacheCreator creator(grid, T, table | estimate);
    creator.create(path);
    EXPECT(bytes(LegendreCache(path)) == bytes(creator.create()));
    path.unlink();
}

CASE("a cache file that is not completed: nothing is left") {
    const auto path = new_file("test_trans_mp_cache_incomplete.legendre");
    {
        trans::mp::CacheFile file(path);
        const std::vector<double> tables(4, 0.);
        file.tables(tables.data(), tables.size() * sizeof(double));
    }
    EXPECT_NOT(path.exists());
}

CASE("a transform given a cache writes none") {
    const auto path = new_file("test_trans_mp_cache_not_written.legendre");
    Trans(create_cache(table), grid, T, table | option::write_legendre(path));
    EXPECT(not path.exists());
}

CASE("cache of another version, or of a machine of another byte order: not used") {
    const std::vector<char> tables = bytes(create_cache(table | estimate));
    const std::vector<bool> versions{true, false};
    for (const bool another_version : versions) {
        std::vector<char> cache = tables;
        char* at_end            = cache.data() + cache.size() - sizeof(CacheTrailer);
        CacheTrailer trailer;
        std::memcpy(&trailer, at_end, sizeof(trailer));
        if (another_version) {
            trailer.version += 1;
        }
        else {
            trailer.byte_order = 0x04030201;
        }
        std::memcpy(at_end, &trailer, sizeof(trailer));

        const LegendreCache other(cache.data(), cache.size());
        EXPECT(CacheContents(other.legendre()).tables == nullptr);
        EXPECT(field(Trans(other, grid, T, table)) == field(Trans(grid, T, table)));
    }
}

//-----------------------------------------------------------------------------
// The cache creator: if there is anything to cache

CASE("on the fly with estimated plans: nothing to cache, although supported") {
    const LegendreCacheCreator creator(grid, T, estimate);
    EXPECT(creator.supported());
    EXPECT_NOT(creator.cacheable());
    EXPECT(creator.estimate() == 0);
}

CASE("nothing to cache: a transform writes no file") {
    const auto path = new_file("test_trans_mp_cache_nothing.legendre");
    Trans(grid, T, estimate | option::write_legendre(path));
    EXPECT(not path.exists());
}

CASE("nothing to cache, created anyway (callers not asking cacheable): the trailer, holding nothing") {
    const auto path = new_file("test_trans_mp_cache_nothing.legendre");
    LegendreCacheCreator(grid, T, estimate).create(path);
    EXPECT(size_t(path.size()) == sizeof(CacheTrailer));
    path.unlink();

    const Cache cache = create_cache(estimate);
    const CacheContents contents(cache.legendre());
    EXPECT(contents.given);
    EXPECT(contents.tables == nullptr);
    EXPECT(contents.wisdom == nullptr);
    EXPECT(field(Trans(cache, grid, T, estimate)) == field(Trans(grid, T, estimate)));
}

CASE("tables: cacheable") {
    EXPECT(LegendreCacheCreator(grid, T, table | estimate).cacheable());
}

CASE("an FFT with wisdom (measured plans): cacheable") {
    if (not measured_plans()) {
        return;
    }
    EXPECT(LegendreCacheCreator(grid, T, measure).cacheable());
}

CASE("no FFT: nothing to cache") {
    EXPECT_NOT(LegendreCacheCreator(grid, T, mp | util::Config("fft", "OFF")).cacheable());
}

CASE("regional grid (not a crop of a global grid), transformed without FFT: only tables to cache") {
    const Grid regional(Grid("F32"), RectangularDomain({0., 90.}, {0., 45.}));
    if (measured_plans()) {
        EXPECT_NOT(LegendreCacheCreator(regional, T, measure).cacheable());
    }
    EXPECT(LegendreCacheCreator(regional, T, table).cacheable());
}

CASE("grid not supported: not cacheable") {
    const Grid unstructured = UnstructuredGrid(std::vector<PointXY>{{0., 0.}, {90., 45.}});
    const LegendreCacheCreator creator(unstructured, T, table);
    EXPECT_NOT(creator.supported());
    EXPECT_NOT(creator.cacheable());
}

//-----------------------------------------------------------------------------
// The cache creator: names and sizes

CASE("cache names tell apart what caches hold") {
    EXPECT(uid(estimate) != uid(table | estimate));
    if (measured_plans()) {
        EXPECT(uid(estimate) != uid(measure));
        EXPECT(uid(table | estimate) != uid(table | measure));
    }
}

CASE("cache names tell apart the precision of FFTs with wisdom only") {
    const util::Config fp32("fft_precision", "fp32");
    EXPECT(uid(estimate) == uid(estimate | fp32));
    if (linalg::fft::has_fp32("fftw-measure")) {
        EXPECT(uid(measure) != uid(measure | fp32));
    }
}

CASE("cache names: FFT wisdom alone is of the grid's rows, not of the truncation or the Legendre transforms") {
    if (measured_plans()) {
        auto name = [](const std::string& gridname, int truncation, const util::Config& config) {
            return LegendreCacheCreator(Grid(gridname), truncation, config).uid();
        };
        const util::Config legendre_fp32("legendre_precision", "fp32");

        // one cache for the grid ...
        EXPECT(name("O32", 31, measure) == name("O32", 15, measure));
        EXPECT(name("O32", 31, measure) == name("O32", 31, measure | legendre_fp32));

        // ... not for others of the same latitudes, whose rows are of other lengths
        EXPECT(name("O32", 31, measure) != name("N32", 31, measure));
        EXPECT(name("O32", 31, measure) != name("F32", 31, measure));
        EXPECT(name("O32", 31, measure) != name("O48", 31, measure));

        // of the library that measured the plans
        EXPECT(not linalg::fft::wisdom_library("fftw-measure").empty());
        EXPECT(linalg::fft::wisdom_library("fftw-estimate").empty());
        EXPECT(name("O32", 31, measure).find("mp-fftw-measure-fp64-rows") == 0);
        Log::info() << name("O32", 31, measure) << std::endl;

        // with tables, which are of the truncation and of their precision, the cache is of all it holds
        EXPECT(name("O32", 31, table | measure) != name("O32", 15, table | measure));
        EXPECT(name("O32", 31, table | measure) != name("O32", 31, table | measure | legendre_fp32));
        EXPECT(name("O32", 31, table | measure) != name("O32", 31, measure));
    }

    // nothing cached: named by the truncation, as tables
    const LegendreCacheCreator nothing(grid, T, estimate);
    EXPECT_NOT(nothing.cacheable());
    EXPECT(nothing.uid() != LegendreCacheCreator(grid, T - 1, estimate).uid());
}

CASE("a cache of FFT wisdom alone, created at one truncation, serves another (no plans measured again)") {
    if (measured_plans()) {
        FFTWMeasure::forget();
        const Cache cache = LegendreCacheCreator(grid, T, measure).create();
        EXPECT(cache.legendre().size() > 0);

        FFTWMeasure::forget();
        const auto before = FFTWMeasure::planned();

        // (inverse and direct: wisdom is of both directions)
        const Trans other(cache, grid, T - 4, measure);
        const auto values = invtrans(other, random_spectra(T - 4, 1), 1);
        dirtrans(other, values, 1);

        EXPECT(FFTWMeasure::planned().measured == before.measured);
        EXPECT(FFTWMeasure::planned().from_wisdom > before.from_wisdom);
    }
}

CASE("cache names tell apart grids of other rows, with FFT wisdom only (plans are of the rows' lengths)") {
    auto name = [](const std::string& gridname, const util::Config& config) {
        return LegendreCacheCreator(Grid(gridname), T, config).uid();
    };
    EXPECT(name("O32", table | estimate) == name("N32", table | estimate));
    EXPECT(name("O32", table | estimate) == name("F32", table | estimate));
    if (measured_plans()) {
        EXPECT(name("O32", table | measure) != name("N32", table | measure));
        EXPECT(name("O32", table | measure) != name("F32", table | measure));
    }
}

namespace {

// a structured grid with a projection (a rotated pole): not for a cache
Grid rotated() {
    util::Config projection("type", "rotated_lonlat");
    projection.set("north_pole", std::vector<double>{-170., 40.});
    return Grid(util::Config("type", "regional")("nx", 8)("ny", 5)("dx", 1.)("dy", 1.)("lonlat(centre)",
                                                                                        std::vector<double>{0., 0.}) |
                util::Config("projection", projection));
}

}  // namespace

CASE("cache names: by the kind of grid and its latitudes, or by the grid itself") {
    // global regular grids (with and without pole rows), a regional one, and an unstructured one
    const std::vector<Grid> grids{Grid("O32"),
                                  Grid("L64x33"),
                                  Grid("S64x32"),
                                  Grid("L64x33", RectangularDomain({0., 90.}, {0., 45.})),
                                  StructuredGrid(StructuredGrid::XSpace(grid::LinearSpacing(0., 90., 10)),
                                                 StructuredGrid::YSpace(grid::LinearSpacing(60., 30., 5))),
                                  rotated(),
                                  UnstructuredGrid(std::vector<PointXY>{{0., 0.}, {90., 45.}})};
    std::vector<std::string> names;
    for (const Grid& g : grids) {
        const LegendreCacheCreator creator(g, T, table);
        EXPECT(creator.uid() == LegendreCacheCreator(g, T, table).uid());
        names.push_back(creator.uid());
        Log::info() << names.back() << std::endl;
    }
    std::sort(names.begin(), names.end());
    EXPECT(std::adjacent_find(names.begin(), names.end()) == names.end());

    // (with a projection: named, and not supported)
    EXPECT_NOT(LegendreCacheCreator(rotated(), T, table).supported());
    EXPECT_NOT(LegendreCacheCreator(rotated(), T, table).cacheable());
}

CASE("cache names do not tell apart FFTs without wisdom: their caches hold the same") {
    EXPECT(uid(estimate) == uid(mp | util::Config("fft", "OFF")));
    if (fftw()) {
        EXPECT(uid(estimate) == uid(mp | util::Config("fft", "FFTW")));
    }
}

CASE("cache names follow the environment, unless configured") {
    ::setenv("ATLAS_TRANS_MP_LEGENDRE", "table", 1);
    EXPECT(uid(mp) == uid(table));
    ::unsetenv("ATLAS_TRANS_MP_LEGENDRE");
}

CASE("cache names follow the library's FFT (ATLAS_LINALG_FFT_BACKEND), unless configured") {
    const std::string fft = atlas::Library::instance().linalgFFTBackend();
    if (fft.empty()) {
        return;
    }
    EXPECT(uid(mp) == uid(mp | util::Config("fft", fft)));
}

CASE("cache size estimates: the tables, more with wisdom") {
    const size_t tables = LegendreCacheCreator(grid, T, table | estimate).estimate();
    EXPECT(tables > 0);
    if (measured_plans()) {
        EXPECT(LegendreCacheCreator(grid, T, measure).estimate() > 0);
        EXPECT(LegendreCacheCreator(grid, T, table | measure).estimate() > tables);
    }
}

//-----------------------------------------------------------------------------
// FFTs, and the wisdom of their plans

CASE("fft: a backend by name, nothing else") {
    EXPECT_NO_THROW(Trans(grid, T, estimate));
    EXPECT_THROWS(Trans(grid, T, mp | util::Config("fft", "fftw-patient")));
}

CASE("fftw-measure without FFTW: an error") {
    if (not fftw()) {
        EXPECT_THROWS(Trans(grid, T, measure));
    }
}

CASE("without FFTW's threads library: fftw-measure is fftw-estimate, and there is no wisdom to cache") {
    if (measured_plans() || not fftw()) {
        return;
    }
    EXPECT(field(Trans(grid, T, measure)) == field(Trans(grid, T, estimate)));
    EXPECT(uid(measure) == uid(estimate));
    EXPECT_NOT(LegendreCacheCreator(grid, T, measure).cacheable());
    EXPECT(CacheContents(create_cache(measure).legendre()).wisdom == nullptr);
    EXPECT(CacheContents(create_cache(table | measure).legendre()).wisdom == nullptr);
    EXPECT(FFTWMeasure::planned().measured == 0);
}

CASE("measured plans: transforms as with estimated plans, inverse and direct, reduced and regular grids") {
    if (not measured_plans()) {
        return;
    }
    const std::vector<std::string> grids{"O32", "F32"};
    for (const auto& name : grids) {
        const Trans estimated(Grid(name), T, estimate);
        const Trans measured(Grid(name), T, measure);

        const auto gp = field(estimated);
        EXPECT(max_relative_difference(field(measured), gp) < rounding);
        EXPECT(max_relative_difference(dirtrans(measured, gp, 1), dirtrans(estimated, gp, 1)) < rounding);
    }
}

CASE("measured plans without wisdom: measured") {
    if (not measured_plans()) {
        return;
    }
    FFTWMeasure::forget();
    const auto before = FFTWMeasure::planned();
    Trans(grid, T, measure);
    EXPECT(FFTWMeasure::planned().measured > before.measured);
    EXPECT(FFTWMeasure::planned().from_wisdom == before.from_wisdom);
}

CASE("cache with measured plans: holds FFTW wisdom, after the tables if any") {
    if (not measured_plans()) {
        return;
    }
    {
        const Cache cache = create_cache(measure);
        const CacheContents contents(cache.legendre());
        EXPECT(contents.tables == nullptr);
        EXPECT(contents.wisdom == cache.legendre().data());
        EXPECT(contents.wisdom_bytes == std::strlen(contents.wisdom) + 1);
        EXPECT(contents.wisdom_bytes + sizeof(CacheTrailer) == cache.legendre().size());
    }
    {
        const Cache cache = create_cache(table | measure);
        const CacheContents contents(cache.legendre());
        EXPECT(contents.tables == cache.legendre().data());
        EXPECT(contents.wisdom == static_cast<const char*>(contents.tables) + contents.tables_bytes);
        EXPECT(contents.tables_bytes + contents.wisdom_bytes + sizeof(CacheTrailer) == cache.legendre().size());
    }
}

CASE("measured plans with the wisdom of a cache (in memory, or a file): none measured") {
    if (not measured_plans()) {
        return;
    }
    const auto path = new_file("test_trans_mp_cache_wisdom.legendre");
    LegendreCacheCreator(grid, T, measure).create(path);
    const std::vector<Cache> caches{create_cache(measure), LegendreCache(path)};
    path.unlink();

    const auto reference = field(Trans(grid, T, estimate));
    for (const Cache& cache : caches) {
        FFTWMeasure::forget();  // (the only wisdom is the cache's)
        const auto before = FFTWMeasure::planned();

        const Trans trans(cache, grid, T, measure);
        const auto gp = field(trans);
        dirtrans(trans, gp, 1);

        EXPECT(FFTWMeasure::planned().from_wisdom > before.from_wisdom);
        EXPECT(FFTWMeasure::planned().measured == before.measured);
        EXPECT(max_relative_difference(gp, reference) < rounding);
    }
}

CASE("measured plans in single precision, with the wisdom of a cache: none measured") {
    if (not linalg::fft::has_fp32("fftw-measure")) {
        return;
    }
    const util::Config measure32 = measure | util::Config("fft_precision", "fp32");
    const Cache cache            = create_cache(measure32);

    FFTWMeasure::forget();  // (the only wisdom is the cache's)
    const auto before = FFTWMeasure::planned();

    const Trans trans(cache, grid, T, measure32);
    const auto gp = field(trans);
    dirtrans(trans, gp, 1);

    EXPECT(FFTWMeasure::planned().from_wisdom > before.from_wisdom);
    EXPECT(FFTWMeasure::planned().measured == before.measured);
    EXPECT(max_relative_difference(gp, field(Trans(grid, T, estimate))) < 1.e-6);
}

CASE("the process keeps its plans: a second transform plans nothing") {
    if (not measured_plans()) {
        return;
    }
    const Cache cache = create_cache(measure);
    const Trans first(cache, grid, T, measure);
    const auto before = FFTWMeasure::planned();

    const Trans second(cache, grid, T, measure);
    EXPECT(FFTWMeasure::planned().from_wisdom == before.from_wisdom);
    EXPECT(FFTWMeasure::planned().measured == before.measured);
    EXPECT(field(second) == field(first));
}

CASE("cache whose wisdom is not the FFT's: plans measured") {
    if (not measured_plans()) {
        return;
    }
    const std::vector<char> cache = wisdom_cache("not FFTW wisdom");
    FFTWMeasure::forget();
    const auto before = FFTWMeasure::planned();

    const Trans trans(LegendreCache(cache.data(), cache.size()), grid, T, measure);
    EXPECT(FFTWMeasure::planned().measured > before.measured);
    EXPECT(max_relative_difference(field(trans), field(Trans(grid, T, estimate))) < rounding);
}

CASE("estimated plans: no use of a cache's wisdom") {
    if (not measured_plans()) {
        return;
    }
    const Cache cache = create_cache(measure);
    FFTWMeasure::forget();
    const auto before = FFTWMeasure::planned();

    Trans(cache, grid, T, estimate);
    EXPECT(FFTWMeasure::planned().from_wisdom == before.from_wisdom);
    EXPECT(FFTWMeasure::planned().measured == before.measured);
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas

int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
