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

#include <memory>

#include "atlas/trans/Trans.h"
#include "atlas/util/Config.h"
#include "atlas/util/Object.h"
#include "atlas/util/ObjectHandle.h"

//-----------------------------------------------------------------------------
// Forward declarations

namespace atlas {
class Grid;
}  // namespace atlas

//-----------------------------------------------------------------------------

namespace atlas {
namespace trans {

//-----------------------------------------------------------------------------

class LegendreCacheCreatorImpl : public util::Object {
public:
    virtual ~LegendreCacheCreatorImpl() = 0;

    virtual bool supported() const = 0;

    virtual std::string uid() const = 0;

    virtual void create(const std::string& path) const = 0;

    virtual Cache create() const = 0;

    virtual size_t estimate() const = 0;

    // (last, and not pure: added after the others, backends without it keep their behaviour)
    virtual bool cacheable() const;
};

// ------------------------------------------------------------------

class LegendreCacheCreator : DOXYGEN_HIDE(public util::ObjectHandle<LegendreCacheCreatorImpl>) {
public:
    using Handle::Handle;
    LegendreCacheCreator() = default;
    LegendreCacheCreator(const Grid&, int truncation, const eckit::Configuration& = util::NoConfig());

    /// If the backend can create caches for this grid (if not: create() is not to be called, and transforms are set
    /// up without a cache, each computing what a cache would hold)
    bool supported() const;

    /// If a cache would hold anything for this grid, truncation and configuration: supported(), and something to
    /// cache. If not, although supported() (e.g. "mp" computing its Legendre polynomials on the fly), transforms are
    /// to be set up without a cache, at no cost (estimate() is 0); create() still makes a valid cache, holding nothing,
    /// for callers that do not ask. Backends that do not say are cacheable where supported()
    bool cacheable() const;

    std::string uid() const;

    void create(const std::string& path) const;

    Cache create() const;

    size_t estimate() const;
};

//----------------------------------------------------------------------------------------------------------------------

class LegendreCacheCreatorFactory {
public:
    /*!
   * \brief build Trans
   * \return TransImpl
   */
    static LegendreCacheCreatorImpl* build(const Grid&, int truncation, const eckit::Configuration& = util::Config());

    /*!
   * \brief list all registered trans implementations
   */
    static void list(std::ostream&);

    static bool has(const std::string& name);

private:
    std::string name_;
    virtual LegendreCacheCreatorImpl* make(const Grid& /*gp*/, int truncation, const eckit::Configuration&) {
        return nullptr;
    }

protected:
    LegendreCacheCreatorFactory(const std::string&);
    virtual ~LegendreCacheCreatorFactory();
};

//----------------------------------------------------------------------------------------------------------------------

template <class T>
class LegendreCacheCreatorBuilder : public LegendreCacheCreatorFactory {
    virtual LegendreCacheCreatorImpl* make(const Grid& grid, int truncation, const eckit::Configuration& config) {
        return new T(grid, truncation, config);
    }

public:
    LegendreCacheCreatorBuilder(const std::string& name): LegendreCacheCreatorFactory(name) {}
};

//----------------------------------------------------------------------------------------------------------------------

}  // namespace trans
}  // namespace atlas
