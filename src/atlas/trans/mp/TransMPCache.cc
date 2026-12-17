/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMPCache.h"

#include <algorithm>
#include <cstring>
#include <sstream>
#include <vector>

#include "eckit/filesystem/PathName.h"
#include "eckit/io/DataHandle.h"
#include "eckit/utils/SafeCasts.h"

#include "atlas/runtime/Exception.h"
#include "atlas/trans/Cache.h"

namespace atlas::trans::mp {

namespace {

// What follows the tables: the wisdom (if any, null-terminated) and the trailer
std::vector<char> cache_end(const size_t tables_bytes, const std::string& wisdom) {
    CacheTrailer trailer;
    std::copy_n(CacheTrailer::magic_value, sizeof(trailer.magic), trailer.magic);
    trailer.version      = CacheTrailer::version_;
    trailer.flags        = (tables_bytes > 0 ? CacheTrailer::tables : 0) | (wisdom.empty() ? 0 : CacheTrailer::wisdom);
    trailer.tables_bytes = tables_bytes;
    trailer.wisdom_bytes = wisdom.empty() ? 0 : wisdom.size() + 1;

    std::vector<char> end(trailer.wisdom_bytes + sizeof(trailer), '\0');
    std::copy(wisdom.begin(), wisdom.end(), end.begin());
    std::memcpy(end.data() + trailer.wisdom_bytes, &trailer, sizeof(trailer));
    return end;
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

// A trailer is recognised by its magic and by sizes adding up to the cache's (tables end in polynomials or zero
// padding, not likely either); the trailer is copied, as it is not aligned in the cache
CacheContents::CacheContents(const TransCacheEntry& cache) {
    const char* data  = static_cast<const char*>(cache.data());
    const size_t size = cache.size();
    if (data == nullptr || size == 0) {
        return;
    }
    given = true;

    CacheTrailer trailer;
    bool found = false;
    if (size >= sizeof(trailer)) {
        std::memcpy(&trailer, data + size - sizeof(trailer), sizeof(trailer));
        found = std::equal(trailer.magic, trailer.magic + sizeof(trailer.magic), CacheTrailer::magic_value) &&
                trailer.tables_bytes <= size && trailer.wisdom_bytes <= size &&
                trailer.tables_bytes + trailer.wisdom_bytes + sizeof(trailer) == size;
    }
    if (not found) {
        tables       = data;
        tables_bytes = size;
        return;
    }

    ATLAS_ASSERT_MSG(trailer.version == CacheTrailer::version_,
                     "TransMP: cache of version " + std::to_string(trailer.version) + " not supported");
    if (trailer.tables_bytes > 0) {
        tables       = data;
        tables_bytes = trailer.tables_bytes;
    }
    if (trailer.wisdom_bytes > 0) {
        wisdom       = data + trailer.tables_bytes;
        wisdom_bytes = trailer.wisdom_bytes;
        ATLAS_ASSERT_MSG(wisdom[wisdom_bytes - 1] == '\0', "TransMP: cache with FFT wisdom not terminated");
    }
}

// --------------------------------------------------------------------------------------------------------------------

size_t cache_size(const size_t tables_bytes, const std::string& wisdom) {
    return tables_bytes + cache_end(tables_bytes, wisdom).size();
}

void write_cache_end(void* cache, const size_t tables_bytes, const std::string& wisdom) {
    const std::vector<char> end = cache_end(tables_bytes, wisdom);
    std::copy(end.begin(), end.end(), static_cast<char*>(cache) + tables_bytes);
}

// --------------------------------------------------------------------------------------------------------------------

CacheFile::CacheFile(const eckit::PathName& path): dh_(path.fileHandle(/*overwrite = */ true)) {
    if (path.exists()) {
        std::stringstream err;
        err << "Cannot open cache file " << path << " for writing as it already exists. Remove first.";
        throw_Exception(err.str(), Here());
    }
    dh_->openForWrite(0);
}

CacheFile::~CacheFile() {
    dh_->close();
}

void CacheFile::tables(const void* data, const size_t bytes) {
    dh_->write(data, eckit::into_signed(bytes));
    tables_bytes_ += bytes;
}

void CacheFile::end(const std::string& wisdom) {
    const std::vector<char> end = cache_end(tables_bytes_, wisdom);
    dh_->write(end.data(), eckit::into_signed(end.size()));
    end_bytes_ = end.size();
}

}  // namespace atlas::trans::mp
