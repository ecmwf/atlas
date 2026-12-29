/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMPUnstructured.h"

#include <algorithm>
#include <cmath>

#include "eckit/log/Bytes.h"
#include "eckit/utils/SafeCasts.h"

#include "atlas/grid/Iterator.h"
#include "atlas/parallel/omp/omp.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/mp/LegendrePolynomialsMP.h"
#include "atlas/trans/mp/TransMPVorDiv.h"
#include "atlas/util/Constants.h"

namespace atlas::trans::mp {

using namespace detail;

TransMP::Unstructured::Unstructured(const Grid& grid, const int truncation, const bool precompute, const bool warn):
    truncation_(truncation), warn_(warn) {
    // (the points, once: transforms share them between threads)
    for (const PointLonLat p : grid.lonlat()) {
        points_.push_back(p);
    }

    if (not precompute) {
        return;
    }

    ATLAS_TRACE("Legendre precomputations (unstructured)");
    const size_t size = legendre_size(eckit::into_unsigned(truncation_ + 1));
    const size_t npts = points_.size();
    if (warn_) {
        Log::warning() << "TransMP: precomputing the Legendre polynomials of each point of an unstructured grid: "
                       << eckit::Bytes(sizeof(double) * size * npts) << " (" << eckit::Bytes(sizeof(double) * size)
                       << " for each of " << npts << " points)" << std::endl;
    }

    precomputed_.resize(size * npts);
    LegendrePolynomialsWorkspace workspace(truncation_ + 1);
    for (size_t ip = 0; ip < npts; ++ip) {
        compute_legendre_polynomials_lat(points_[ip].lat() * util::Constants::degreesToRadians(),
                                         precomputed_.data() + size * ip, workspace);
    }
}

template <typename IOValue>
void TransMP::Unstructured::inverse(const std::vector<SpectralField<IOValue>>& spectra, const int nb_wind_fields,
                                    IOValue* const gp_fields[]) const {
    ATLAS_TRACE("invtrans_unstructured");
    if (precomputed_.empty() && warn_) {
        Log::warning() << "TransMP: unstructured grids are transformed point by point, without FFT (slow)"
                       << std::endl;
    }

    const int trc     = truncation_ + 1;  // of the polynomials
    const size_t size = legendre_size(eckit::into_unsigned(trc));
    const long npts = long(points_.size());

    // Points are independent: shared between threads, each with its polynomials and workspace
    atlas_omp_parallel {
        LegendrePolynomialsWorkspace workspace(trc);
        std::vector<double> legendre(precomputed_.empty() ? size : 0);
        std::vector<double> cos_m(eckit::into_unsigned(trc + 1));
        std::vector<double> sin_m(cos_m.size());

        atlas_omp_for (long ip = 0; ip < npts; ++ip) {
            const PointLonLat& p = points_[size_t(ip)];
            const double lon = p.lon() * util::Constants::degreesToRadians();
            const double lat = p.lat() * util::Constants::degreesToRadians();
            const double* P = legendre.data();
            if (not precomputed_.empty()) {
                P = precomputed_.data() + size * size_t(ip);
            }
            else {
                compute_legendre_polynomials_lat(lat, legendre.data(), workspace);
            }

            for (int m = 0; m <= trc; m++) {
                cos_m[m] = std::cos(m * lon);
                sin_m[m] = std::sin(m * lon);
            }

            for (size_t jfld = 0; jfld < spectra.size(); jfld++) {
                const auto& field = spectra[jfld];
                const int T       = field.truncation;
                double value      = 0.;
                for (int m = 0; m <= T; m++) {
                    const double* Pm = P + size_t((2 * trc + 3 - m) * m / 2) - size_t(m);  // indexed by n
                    const size_t k0  = size_t((2 * T + 3 - m) * m / 2) - size_t(m);     // of (m, n) in the field
                    double re        = 0.;
                    double im        = 0.;
                    for (int n = m; n <= T; n++) {
                        re += static_cast<double>(field[2 * (k0 + size_t(n))]) * Pm[n];
                        im += static_cast<double>(field[2 * (k0 + size_t(n)) + 1]) * Pm[n];
                    }
                    value += m == 0 ? re : 2. * (re * cos_m[m] - im * sin_m[m]);
                }

                if (int(jfld) >= nb_wind_fields) {
                    gp_fields[jfld][ip] = static_cast<IOValue>(value);
                }
                else if (std::abs(p.lat()) == 90.) {
                    gp_fields[jfld][ip] = static_cast<IOValue>(PoleWind<double>(field, p.lat() < 0.).at(lon));
                }
                else {
                    const double latw = std::clamp(p.lat(), -latPole, latPole) * util::Constants::degreesToRadians();
                    gp_fields[jfld][ip] = static_cast<IOValue>(value / std::cos(latw));
                }
            }
        }
    }
}

template void TransMP::Unstructured::inverse<double>(const std::vector<SpectralField<double>>&, int,
                                                     double* const[]) const;

}  // namespace atlas::trans::mp
