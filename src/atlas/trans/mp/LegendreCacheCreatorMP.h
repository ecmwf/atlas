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

#include "atlas/grid/Grid.h"
#include "atlas/trans/LegendreCacheCreator.h"
#include "atlas/util/Config.h"

//-----------------------------------------------------------------------------

namespace atlas {
namespace trans::mp {

//-----------------------------------------------------------------------------

class LegendreCacheCreatorMP : public trans::LegendreCacheCreatorImpl {
public:
    LegendreCacheCreatorMP(const Grid&, int truncation, const eckit::Configuration& = util::NoConfig());

    virtual ~LegendreCacheCreatorMP() override;

    virtual bool supported() const override;

    virtual std::string uid() const override;

    virtual void create(const std::string& path) const override;

    virtual Cache create() const override;

    size_t estimate() const override;

    /// If the cache holds anything: Legendre tables ("legendre": "table") or the wisdom of an FFT that has any
    /// ("fft": "fftw-measure", where available). If not (the default: polynomials on the fly, FFTs without wisdom)
    /// nothing is created: create(path) writes no file, create() is an empty Cache (as Cache(): a transform given it
    /// is as one given none), estimate() is 0
    bool cacheable() const override;

private:
    std::string wisdom_name() const;

    const Grid grid_;
    const int truncation_;
    const util::Config config_;
    mutable std::string unique_identifier_;
};

// ------------------------------------------------------------------

}  // namespace trans::mp
}  // namespace atlas
