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

#include <cstddef>
#include <vector>

namespace atlas {
namespace trans::mp {

//-----------------------------------------------------------------------------
// Routine to compute the Legendre polynomials in serial according to Belousov
// (using correction by Swarztrauber)
//
// Reference:
// S.L. Belousov, Tables of normalized associated Legendre Polynomials, Pergamon
// Press (1962)
// P.N. Swarztrauber, On computing the points and weights for Gauss-Legendre
// quadrature,
//      SIAM J. Sci. Comput. Vol. 24 (3) pp. 945-954 (2002)
//
// Author of Fortran version:
// Mats Hamrud, Philippe Courtier, Nils Wedi *ECMWF*
//
// Ported to C++ by:
// Andreas Mueller *ECMWF*
//
// Polynomials are always computed in double precision; only their storage (compute_legendre_polynomials) can be
// single precision.

// Latitude-independent part of the computation (series and recurrence coefficients), and scratch space: set up once
// per truncation, then reused for every latitude
struct LegendrePolynomialsWorkspace {
    explicit LegendrePolynomialsWorkspace(int trc);

    static constexpr int batch = 8;  // latitudes computed together (see compute_legendre_polynomials)

    struct Recurrence {
        double c;
        double d;
        double e;
    };

    const int trc;
    std::vector<double> zfn;        // Taylor series coefficients, Belousov (19) and (21)
    std::vector<Recurrence> recur;  // general recurrence coefficients, Belousov (17), indexed as legpol
    std::vector<double> vsin;       // per latitude of a batch
    std::vector<double> vcos;
};

// Legendre polynomials at one latitude, for 0 <= m <= n <= trc, indexed by (2 * trc + 3 - m) * m / 2 + n - m
void compute_legendre_polynomials_lat(const double lat,                // latitude in radians (in)
                                      double legpol[],                 // legendre polynomials (out)
                                      LegendrePolynomialsWorkspace&);  // for the truncation (in/scratch)

template <typename Value>
void compute_legendre_polynomials(
    const int trc,                   // truncation (in)
    const int nlats,                 // number of latitudes
    const double lats[],             // latitudes in radians (in)
    Value legendre_sym[],            // values of associated Legendre functions, symmetric part
    Value legendre_asym[],           // values of associated Legendre functions, asymmetric part
    const size_t leg_start_sym[],    // start indices for different zonal wave numbers, symmetric part
    const size_t leg_start_asym[]);  // start indices for different zonal wave numbers, asymmetric part

// legendre polynomials for all latitudes

// --------------------------------------------------------------------------------------------------------------------

}  // namespace trans::mp
}  // namespace atlas
