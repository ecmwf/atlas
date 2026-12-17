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

// The cache of the "mp" backend (a "Legendre cache": one file, or as much memory), in three parts:
// - the Legendre tables (symmetric, then antisymmetric: see TransMP::Legendre), if the transform uses tables;
// - the wisdom of its FFTs (text, null-terminated), if they have any (see linalg::FFT::wisdom: "fft": "fftw-measure");
// - a trailer (CacheTrailer) stating which of these there are, and their sizes.
// The tables come first, so aligned as the cache; a cache without trailer is all tables (as written before there were
// trailers). Values are those of the machine (byte order, floating point), as the tables.
// A transform with neither tables nor wisdom has nothing to cache, and makes no cache (a cache of only a trailer is
// read as holding nothing).

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>

namespace eckit {
class DataHandle;
class PathName;
}  // namespace eckit

namespace atlas::trans {
class TransCacheEntry;
}

namespace atlas::trans::mp {

struct CacheTrailer {
    static constexpr char magic_value[8]    = {'A', 'T', 'L', 'A', 'S', 'M', 'P', 'C'};
    static constexpr std::uint64_t version_ = 1;
    static constexpr std::uint64_t tables   = 1;  // flags
    static constexpr std::uint64_t wisdom   = 2;

    char magic[8];
    std::uint64_t version;
    std::uint64_t flags;
    std::uint64_t tables_bytes;
    std::uint64_t wisdom_bytes;  // with the terminating null
};

/// The parts of a cache, in place (none if there is no cache)
struct CacheContents {
    explicit CacheContents(const TransCacheEntry&);

    bool given{false};  // if there is a cache (which may hold neither tables nor wisdom)
    const void* tables{nullptr};
    size_t tables_bytes{0};
    const char* wisdom{nullptr};  // null-terminated
    size_t wisdom_bytes{0};
};

/// The size of a cache of tables and wisdom (either may be empty)
size_t cache_size(size_t tables_bytes, const std::string& wisdom);

/// What follows the tables of a cache in memory (of cache_size): the wisdom and the trailer
void write_cache_end(void* cache, size_t tables_bytes, const std::string& wisdom);

/// A cache written to a new file (existing files are not overwritten): tables, then end()
class CacheFile {
public:
    explicit CacheFile(const eckit::PathName&);
    ~CacheFile();

    void tables(const void*, size_t bytes);
    void end(const std::string& wisdom);

    size_t size() const { return tables_bytes_ + end_bytes_; }

private:
    std::unique_ptr<eckit::DataHandle> dh_;
    size_t tables_bytes_{0};
    size_t end_bytes_{0};
};

}  // namespace atlas::trans::mp
