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

#include <unistd.h>

#include "eckit/filesystem/PathName.h"
#include "eckit/io/DataHandle.h"
#include "eckit/utils/SafeCasts.h"

#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/trans/Cache.h"

namespace atlas::trans::mp {

namespace {

// What follows the tables: the wisdom (if any, null-terminated) and the trailer
std::vector<char> cache_end(const CacheTables& tables, const std::string& wisdom) {
    CacheTrailer trailer{};
    std::copy_n(CacheTrailer::magic_value, sizeof(trailer.magic), trailer.magic);
    trailer.version      = CacheTrailer::version_;
    trailer.byte_order   = CacheTrailer::byte_order_;
    trailer.tables_bytes = tables.bytes;
    trailer.wisdom_bytes = wisdom.empty() ? 0 : wisdom.size() + 1;
    trailer.truncation   = eckit::into_unsigned(tables.truncation);
    trailer.nlats        = eckit::into_unsigned(tables.nlats);
    trailer.value_bytes  = eckit::into_unsigned(tables.value_bytes);

    std::vector<char> end(trailer.wisdom_bytes + sizeof(trailer), '\0');
    std::copy(wisdom.begin(), wisdom.end(), end.begin());
    std::memcpy(end.data() + trailer.wisdom_bytes, &trailer, sizeof(trailer));
    return end;
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

// A cache is recognised by its trailer (copied, as it is not aligned in the cache): the magic, version and byte
// order of this program, and sizes adding up to the cache's. Any other is not used: a file of another program or
// version, or cut short, could otherwise be read as tables
CacheContents::CacheContents(const TransCacheEntry& cache) {
    const char* data  = static_cast<const char*>(cache.data());
    const size_t size = cache.size();
    if (data == nullptr || size == 0) {
        return;
    }

    given = true;

    CacheTrailer trailer;
    bool valid = false;
    if (size >= sizeof(trailer)) {
        std::memcpy(&trailer, data + size - sizeof(trailer), sizeof(trailer));
        valid = std::equal(trailer.magic, trailer.magic + sizeof(trailer.magic), CacheTrailer::magic_value) &&
                trailer.version == CacheTrailer::version_ && trailer.byte_order == CacheTrailer::byte_order_ &&
                trailer.tables_bytes <= size && trailer.wisdom_bytes <= size &&
                trailer.tables_bytes + trailer.wisdom_bytes + sizeof(trailer) == size &&
                (trailer.wisdom_bytes == 0 || data[trailer.tables_bytes + trailer.wisdom_bytes - 1] == '\0');
    }
    if (not valid) {
        Log::warning() << "TransMP: Legendre cache given is not one of this version of the \"mp\" transforms: not used"
                       << std::endl;
        return;
    }

    if (trailer.tables_bytes > 0) {
        tables       = data;
        tables_bytes = trailer.tables_bytes;
        tables_of    = {tables_bytes, eckit::into_signed<int>(trailer.truncation),
                        eckit::into_signed<int>(trailer.nlats), eckit::into_signed<int>(trailer.value_bytes)};
    }
    if (trailer.wisdom_bytes > 0) {
        wisdom       = data + trailer.tables_bytes;
        wisdom_bytes = trailer.wisdom_bytes;
    }
}

// --------------------------------------------------------------------------------------------------------------------

size_t cache_size(const CacheTables& tables, const std::string& wisdom) {
    return tables.bytes + cache_end(tables, wisdom).size();
}

void write_cache_end(void* cache, const CacheTables& tables, const std::string& wisdom) {
    const std::vector<char> end = cache_end(tables, wisdom);
    std::copy(end.begin(), end.end(), static_cast<char*>(cache) + tables.bytes);
}

// --------------------------------------------------------------------------------------------------------------------

CacheFile::CacheFile(const eckit::PathName& path):
    path_(path.asString()), partial_(path_ + ".partial-" + std::to_string(::getpid())) {
    if (path.exists()) {
        std::stringstream err;
        err << "Cannot open cache file " << path << " for writing as it already exists. Remove first.";
        throw_Exception(err.str(), Here());
    }

    dh_.reset(eckit::PathName(partial_).fileHandle(/*overwrite = */ true));
    dh_->openForWrite(0);
}

CacheFile::~CacheFile() {
    dh_->close();

    const eckit::PathName partial(partial_);
    if (complete_) {
        eckit::PathName::rename(partial, eckit::PathName(path_));
    }
    else if (partial.exists()) {
        partial.unlink();
    }
}

void CacheFile::tables(const void* data, const size_t bytes) {
    dh_->write(data, eckit::into_signed(bytes));
    tables_bytes_ += bytes;
}

void CacheFile::end(const CacheTables& tables_of, const std::string& wisdom) {
    ATLAS_ASSERT(tables_of.bytes == tables_bytes_);

    const std::vector<char> end = cache_end(tables_of, wisdom);
    dh_->write(end.data(), eckit::into_signed(end.size()));
    end_bytes_ = end.size();
    complete_  = true;
}

}  // namespace atlas::trans::mp
