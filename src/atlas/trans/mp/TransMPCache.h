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
// - a trailer (CacheTrailer) stating which of these there are, their sizes, and what the tables are of.
// The tables come first, so aligned as the cache. Values are those of the machine (byte order, floating point), as
// the tables: the trailer tells a cache of another machine, version or program apart, which is then not used (with
// a warning), as if it held nothing.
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

/// What the tables of a cache are of (none by default)
struct CacheTables {
    size_t bytes{0};
    int truncation{0};   // of the polynomials
    int nlats{0};        // latitudes of the polynomials (one hemisphere)
    int value_bytes{0};  // of a polynomial (the working precision)
};

struct CacheTrailer {
    static constexpr char magic_value[8]       = {'A', 'T', 'L', 'A', 'S', 'M', 'P', 'C'};
    static constexpr std::uint32_t version_    = 2;
    static constexpr std::uint32_t byte_order_ = 0x01020304;  // (read otherwise on a machine of another byte order)

    char magic[8];
    std::uint32_t version;
    std::uint32_t byte_order;
    std::uint64_t tables_bytes;
    std::uint64_t wisdom_bytes;  // with the terminating null
    std::uint32_t truncation;    // (of the tables, as CacheTables)
    std::uint32_t nlats;
    std::uint32_t value_bytes;
    std::uint32_t reserved;
};

/// The parts of a cache, in place (none if there is no cache)
struct CacheContents {
    explicit CacheContents(const TransCacheEntry&);

    bool given{false};  // if there is a cache (which may hold neither tables nor wisdom, or not be used)
    const void* tables{nullptr};
    size_t tables_bytes{0};
    CacheTables tables_of;
    const char* wisdom{nullptr};  // null-terminated
    size_t wisdom_bytes{0};
};

/// The size of a cache of tables and wisdom (either may be empty)
size_t cache_size(const CacheTables&, const std::string& wisdom);

/// What follows the tables of a cache in memory (of cache_size): the wisdom and the trailer
void write_cache_end(void* cache, const CacheTables&, const std::string& wisdom);

/// A cache written to a new file (existing files are not overwritten): tables, then end(). The file appears under
/// its name when complete (written under another name, then renamed), so that no process reads part of it
class CacheFile {
public:
    explicit CacheFile(const eckit::PathName&);
    ~CacheFile();

    void tables(const void*, size_t bytes);

    /// @param tables_of what the tables written are (of as many bytes)
    void end(const CacheTables& tables_of, const std::string& wisdom);

    size_t size() const { return tables_bytes_ + end_bytes_; }

private:
    const std::string path_;
    const std::string partial_;  // the name it is written under
    std::unique_ptr<eckit::DataHandle> dh_;
    bool complete_{false};
    size_t tables_bytes_{0};
    size_t end_bytes_{0};
};

}  // namespace atlas::trans::mp
