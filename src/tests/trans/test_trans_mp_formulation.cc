/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// The "mp" spectral transforms against their formulation (see TransMPTestTools.h), in every configuration of the
// Legendre polynomials (tables, or on the fly), working precision
// (fp64, fp32) and instruction set of the kernels (the scalar reference, and the vector ones of the CPU, see SimdMP.h):
// - inverse transforms: spherical harmonics, on regular and reduced Gaussian grids, global and cropped; every m up
//   to the truncation, scalars alone or with winds
// - direct transforms: the coefficients of spherical harmonics (Gaussian quadrature, exact)
// - winds: rotational and divergent flows of degree 1 (solid-body rotations, sources), inverse and direct
// - round trips, spectral -> grid -> spectral, exact on regular Gaussian grids (scalars and winds)
// - linear and field by field: the transform of many fields (scalars with winds) is the transform of each
// - cropped grids: the global transform at the points of the domain

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "atlas/grid.h"
#include "atlas/linalg/fft/Backend.h"
#include "atlas/option.h"
#include "atlas/trans/Trans.h"
#include "atlas/util/Earth.h"

#include "tests/AtlasTestEnvironment.h"
#include "tests/trans/TransMPTestTools.h"

namespace atlas {
namespace test {

//-----------------------------------------------------------------------------

using trans::Trans;

struct Configuration {
    std::string name;
    util::Config config;
    double tolerance;  // relative to the largest value, of results accurate to the working precision
    std::string simd;  // the instruction set of the kernels
};

std::vector<Configuration> configurations() {
    std::vector<Configuration> c;
    for (const auto& simd : instruction_sets()) {
        const std::vector<std::string> precisions{"fp64", "fp32"};
        for (const std::string& precision : precisions) {
            const std::vector<std::string> legendres{"table", "on-the-fly"};
            for (const std::string& legendre : legendres) {
                util::Config config = option::type("mp");
                config.set("legendre_precision", precision);
                config.set("legendre", legendre);
                c.push_back({legendre + " " + precision + " " + simd, config, precision == "fp64" ? 1.e-12 : 2.e-6,
                             simd});
            }
        }
    }
    // (the precision of the FFTs is apart from that of the Legendre transforms)
    if (linalg::fft::has_fp32(linalg::fft::resolve("auto"))) {
        c.push_back({"FFTs in fp32", option::type("mp") | util::Config("fft_precision", "fp32"), 2.e-6, "auto"});
    }
    return c;
}

const std::vector<std::string> gaussian_grids{"F24", "O24", "N24"};  // regular, octahedral and classic reduced
const int T = 21;                                                    // (below the grids' cubic truncation)

// (wholly in the southern hemisphere, across the Greenwich meridian)
Domain southern_africa() {
    return RectangularDomain({-10., 55.}, {-60., -10.});
}

Domain europe() {
    return RectangularDomain({-25., 45.}, {30., 75.});
}

double radians(double degrees) {
    return degrees * M_PI / 180.;
}

// fields of spherical harmonics: (m, n, imag), m <= 4 (resolved on every latitude of the reduced grids)
struct Harmonic {
    int m;
    int n;
    int imag;
};

std::vector<Harmonic> harmonics() {
    std::vector<Harmonic> h;
    for (int m = 0; m <= 4; ++m) {
        for (int n = m; n <= 10; ++n) {
            for (int imag = 0; imag < (m == 0 ? 1 : 2); ++imag) {
                h.push_back({m, n, imag});
            }
        }
    }
    return h;
}

// fields (one after the other) of the harmonics at the points of a grid
std::vector<double> harmonic_fields(const Grid& grid, const std::vector<Harmonic>& h) {
    std::vector<double> gp;
    gp.reserve(h.size() * size_t(grid.size()));
    for (const auto& x : h) {
        for (const auto p : grid.lonlat()) {
            gp.push_back(spherical_harmonic(x.m, x.n, x.imag, radians(p.lon()), radians(p.lat())));
        }
    }
    return gp;
}

// spectra (interleaved) of the harmonics: one unit coefficient per field
std::vector<double> harmonic_spectra(const std::vector<Harmonic>& h) {
    const int nb = int(h.size());
    std::vector<double> sp(nb_spectral(T, nb), 0.);
    for (int f = 0; f < nb; ++f) {
        sp[spectral_index(T, h[f].m, h[f].n, h[f].imag, f, nb)] = 1.;
    }
    return sp;
}

// the field f (of nb_fields one after the other) of gp
std::vector<double> field(const std::vector<double>& gp, int f, int nb_fields) {
    const size_t n = gp.size() / size_t(nb_fields);
    return {gp.begin() + long(n * f), gp.begin() + long(n * (f + 1))};
}

// degree 1 flows, each a vorticity/divergence pair and its winds (u, v) at (lon, lat) in radians (unit amplitude)
struct Flow {
    std::string name;
    int m;
    double vorticity;   // real coefficient of (m, n = 1)
    double divergence;  // real coefficient of (m, n = 1)
    double (*u)(double lon, double lat);
    double (*v)(double lon, double lat);
};

std::vector<Flow> flows() {
    const double a = util::Earth::radius();
    const double s = 1. / (a * std::sqrt(1.5));  // c_1 P(1, 1) = 2 sqrt(3/2) cos(lat)
    const double z = 2. / (a * std::sqrt(3.));   // P(0, 1) = sqrt(3) sin(lat)
    return {
        // rotation about the polar axis: psi = -a sin(lat), vorticity 2 sin(lat) / a
        {"rotation, polar axis", 0, z, 0., [](double, double lat) { return std::cos(lat); },
         [](double, double) { return 0.; }},
        // rotation about an equatorial axis: psi = -a cos(lat) cos(lon), vorticity 2 cos(lat) cos(lon) / a
        {"rotation, equatorial axis", 1, s, 0.,
         [](double lon, double lat) { return -std::sin(lat) * std::cos(lon); },
         [](double lon, double) { return std::sin(lon); }},
        // source at the south pole, sink at the north: chi = -a sin(lat), divergence 2 sin(lat) / a
        {"source/sink, poles", 0, 0., z, [](double, double) { return 0.; },
         [](double, double lat) { return -std::cos(lat); }},
        // source/sink on the equator: chi = a cos(lat) cos(lon), divergence -2 cos(lat) cos(lon) / a
        {"source/sink, equator", 1, 0., -s, [](double lon, double) { return -std::sin(lon); },
         [](double lon, double lat) { return -std::sin(lat) * std::cos(lon); }},
    };
}

//-----------------------------------------------------------------------------

CASE("inverse transforms: spherical harmonics, regular and reduced Gaussian grids, global and cropped") {
    const auto h  = harmonics();
    const int nb  = int(h.size());
    const auto sp = harmonic_spectra(h);
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        for (const auto& gridname : gaussian_grids) {
            const std::vector<bool> crops{false, true};
            for (bool cropped : crops) {
                const Grid global(gridname);
                const Trans trans(global, cropped ? europe() : global.domain(), T, c.config);
                const auto gp  = invtrans(trans, sp, nb);
                const auto ref = harmonic_fields(trans.grid(), h);
                double worst   = 0.;
                for (int f = 0; f < nb; ++f) {
                    worst = std::max(worst, max_relative_difference(field(gp, f, nb), field(ref, f, nb)));
                }
                Log::info() << c.name << " " << gridname << (cropped ? " cropped" : "") << ": " << worst << std::endl;
                EXPECT(worst < c.tolerance);
            }
        }
    }
}

CASE("inverse transforms: every m up to the truncation (m = T), scalars alone and with winds") {
    // the harmonics of the highest zonal wavenumbers (T10: closed forms), the same whether winds are transformed too
    const int Tm = 10;
    std::vector<Harmonic> h;
    for (int m = Tm - 2; m <= Tm; ++m) {
        for (int n = m; n <= Tm; ++n) {
            for (int imag = 0; imag < 2; ++imag) {
                h.push_back({m, n, imag});
            }
        }
    }
    const int nb = int(h.size());
    std::vector<double> sp(nb_spectral(Tm, nb), 0.);
    for (int f = 0; f < nb; ++f) {
        sp[spectral_index(Tm, h[f].m, h[f].n, h[f].imag, f, nb)] = 1.;
    }
    const std::vector<double> zero(nb_spectral(Tm, 1), 0.);
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        const Trans trans(Grid("F16"), Tm, c.config);
        const size_t ngp = size_t(trans.grid().size());
        const auto ref   = harmonic_fields(trans.grid(), h);
        const auto alone = invtrans(trans, sp, nb);
        std::vector<double> with_winds((nb + 2) * ngp);
        trans.invtrans(nb, sp.data(), 1, zero.data(), zero.data(), with_winds.data());
        const std::vector<double> scalars(with_winds.begin() + long(2 * ngp), with_winds.end());
        double worst = 0.;
        for (int f = 0; f < nb; ++f) {
            worst = std::max({worst, max_relative_difference(field(alone, f, nb), field(ref, f, nb)),
                              max_relative_difference(field(scalars, f, nb), field(ref, f, nb))});
        }
        Log::info() << c.name << ": " << worst << std::endl;
        EXPECT(worst < c.tolerance);
    }
}

CASE("direct transforms: the coefficients of spherical harmonics (Gaussian quadrature)") {
    const auto h   = harmonics();
    const int nb   = int(h.size());
    const auto ref = harmonic_spectra(h);
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        for (const auto& gridname : gaussian_grids) {
            const Trans trans(Grid(gridname), T, c.config);
            const auto sp = dirtrans(trans, harmonic_fields(trans.grid(), h), nb);
            double worst  = 0.;
            for (size_t i = 0; i < sp.size(); ++i) {
                worst = std::max(worst, std::abs(sp[i] - ref[i]));
            }
            Log::info() << c.name << " " << gridname << ": " << worst << std::endl;
            EXPECT(worst < c.tolerance);
        }
    }
}

CASE("grids not starting at longitude 0: inverse and direct transforms at their longitudes") {
    // (the FFTs sample from longitude 0: the Fourier coefficients of such rows are rotated)
    const auto h  = harmonics();
    const int nb  = int(h.size());
    const auto sp = harmonic_spectra(h);
    const StructuredGrid gaussian(StructuredGrid::XSpace(grid::LinearSpacing(3.75, 363.75, 96, false)),
                                  StructuredGrid::YSpace(grid::GaussianSpacing(48)));
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        for (const Grid& grid : std::vector<Grid>{Grid("S64x32"), gaussian}) {  // (S64x32: no pole rows)
            const Trans trans(grid, T, c.config);
            EXPECT(max_relative_difference(invtrans(trans, sp, nb), harmonic_fields(grid, h)) < c.tolerance);
        }

        const Trans trans(gaussian, T, c.config);
        const auto coefficients = dirtrans(trans, harmonic_fields(gaussian, h), nb);
        double worst            = 0.;
        for (size_t i = 0; i < coefficients.size(); ++i) {
            worst = std::max(worst, std::abs(coefficients[i] - sp[i]));
        }
        EXPECT(worst < c.tolerance);
    }
}

CASE("reduced grids whose rows do not start at longitude 0: inverse and direct transforms at their longitudes") {
    // (as above, each row with its own first longitude)
    const auto h  = harmonics();
    const int nb  = int(h.size());
    const auto sp = harmonic_spectra(h);

    // an octahedral grid turned by one degree: Gaussian latitudes, so also transformed directly
    const StructuredGrid octahedral("O24");
    std::vector<int> nx;
    for (const auto n : octahedral.nx()) {
        nx.push_back(int(n));
    }
    const StructuredGrid turned(StructuredGrid::XSpace({1., 361.}, nx, false),
                                StructuredGrid::YSpace(grid::GaussianSpacing(48)));

    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        const Trans trans(turned, T, c.config);
        EXPECT(max_relative_difference(invtrans(trans, sp, nb), harmonic_fields(turned, h)) < c.tolerance);

        const auto coefficients = dirtrans(trans, harmonic_fields(turned, h), nb);
        double worst            = 0.;
        for (size_t i = 0; i < coefficients.size(); ++i) {
            worst = std::max(worst, std::abs(coefficients[i] - sp[i]));
        }
        EXPECT(worst < c.tolerance);
    }
}

CASE("HEALPix grids (rows starting at half a spacing, or at 45 degrees): inverse transforms at their points") {
    // (the rows nearest the poles have 4 points: harmonics of m <= 1 are resolved on every row)
    std::vector<Harmonic> h;
    for (const auto& x : harmonics()) {
        if (x.m <= 1) {
            h.push_back(x);
        }
    }
    const int nb  = int(h.size());
    const auto sp = harmonic_spectra(h);

    const Grid healpix("H8");
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        const Trans trans(healpix, T, c.config);
        EXPECT(max_relative_difference(invtrans(trans, sp, nb), harmonic_fields(healpix, h)) < c.tolerance);
    }
}

CASE("winds: rotational and divergent flows of degree 1, inverse (global and cropped) and direct") {
    const auto f = flows();
    const int nb = int(f.size());
    std::vector<double> vor(nb_spectral(T, nb), 0.);
    std::vector<double> div(vor.size(), 0.);
    for (int k = 0; k < nb; ++k) {
        vor[spectral_index(T, f[k].m, 1, 0, k, nb)] = f[k].vorticity;
        div[spectral_index(T, f[k].m, 1, 0, k, nb)] = f[k].divergence;
    }
    auto winds = [&](const Grid& grid) {  // u of each flow, then v of each flow
        std::vector<double> gp;
        const std::vector<bool> vs{false, true};
        for (bool v : vs) {
            for (const auto& x : f) {
                for (const auto p : grid.lonlat()) {
                    gp.push_back((v ? x.v : x.u)(radians(p.lon()), radians(p.lat())));
                }
            }
        }
        return gp;
    };
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        for (const auto& gridname : gaussian_grids) {
            const std::vector<bool> crops{false, true};
            for (bool cropped : crops) {
                const Grid global(gridname);
                const Trans trans(global, cropped ? europe() : global.domain(), T, c.config);
                const auto gp  = invtrans_winds(trans, vor, div, nb);
                const auto ref = winds(trans.grid());
                const double worst = max_relative_difference(gp, ref);  // (winds of amplitude 1)
                Log::info() << c.name << " " << gridname << (cropped ? " cropped" : "") << " inverse: " << worst
                            << std::endl;
                EXPECT(worst < c.tolerance);
                if (not cropped) {
                    const auto vordiv2 = dirtrans_winds(trans, ref, nb);
                    const auto& vor2   = vordiv2.first;
                    const auto& div2   = vordiv2.second;
                    // relative to the coefficients (2 / (a sqrt(3)) and 1 / (a sqrt(3/2)))
                    const double scale = std::max(max_abs(vor), max_abs(div));
                    double err         = 0.;
                    for (size_t i = 0; i < vor.size(); ++i) {
                        err = std::max({err, std::abs(vor2[i] - vor[i]), std::abs(div2[i] - div[i])});
                    }
                    Log::info() << c.name << " " << gridname << " direct: " << err / scale << std::endl;
                    EXPECT(err / scale < c.tolerance);
                }
            }
        }
    }
}

CASE("round trips: spectral -> grid -> spectral, exact on regular Gaussian grids (scalars and winds)") {
    const int Tr = 31;
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        const Trans trans(Grid("F32"), Tr, c.config);
        const auto sp = random_spectra(Tr, 3);
        EXPECT(max_relative_difference(dirtrans(trans, invtrans(trans, sp, 3), 3), sp) < c.tolerance);

        const auto vor          = random_spectra(Tr, 2, 2, true);
        const auto div          = random_spectra(Tr, 2, 3, true);
        const auto vordiv2      = dirtrans_winds(trans, invtrans_winds(trans, vor, div, 2), 2);
        const auto& vor2        = vordiv2.first;
        const auto& div2        = vordiv2.second;
        // (errors relative to the largest coefficient, amplified by a / n from vorticity/divergence to u, v)
        const double err = std::max(max_relative_difference(vor2, vor), max_relative_difference(div2, div));
        Log::info() << c.name << " winds: " << err << std::endl;
        EXPECT(err < 10. * c.tolerance);
    }
}

CASE("linear, field by field: many fields (scalars with winds) at once as each on its own") {
    const int Tr        = 63;
    const int nb_scalar = 21;
    const int nb_pairs  = 3;
    const size_t nsp    = nb_spectral(Tr, 1);
    auto one = [nsp](const std::vector<double>& sp, int f, int nb) {  // field f of nb interleaved
        std::vector<double> x(nsp);
        for (size_t i = 0; i < nsp; ++i) {
            x[i] = sp[size_t(f) + size_t(nb) * i];
        }
        return x;
    };
    const auto sp  = random_spectra(Tr, nb_scalar, 1);
    const auto vor = random_spectra(Tr, nb_pairs, 2, true);
    const auto div = random_spectra(Tr, nb_pairs, 3, true);
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        const std::vector<std::string> gridnames{"F64", "O64"};
        for (const std::string& gridname : gridnames) {
            const Trans trans(Grid(gridname), Tr, c.config);
            const size_t ngp = size_t(trans.grid().size());

            // inverse: winds (u of each pair, then v), then scalars, in one call
            std::vector<double> gp((2 * nb_pairs + nb_scalar) * ngp);
            trans.invtrans(nb_scalar, sp.data(), nb_pairs, vor.data(), div.data(), gp.data());
            std::vector<double> ref;
            for (int component = 0; component < 2; ++component) {
                for (int k = 0; k < nb_pairs; ++k) {
                    const auto uv = invtrans_winds(trans, one(vor, k, nb_pairs), one(div, k, nb_pairs), 1);
                    ref.insert(ref.end(), uv.begin() + long(component * ngp), uv.begin() + long((component + 1) * ngp));
                }
            }
            for (int f = 0; f < nb_scalar; ++f) {
                const auto x = invtrans(trans, one(sp, f, nb_scalar), 1);
                ref.insert(ref.end(), x.begin(), x.end());
            }
            const double inv = max_relative_difference(gp, ref);

            // direct: scalars
            const auto gps = std::vector<double>(gp.begin() + long(2 * nb_pairs * ngp), gp.end());
            const auto all = dirtrans(trans, gps, nb_scalar);
            double dir     = 0.;
            for (int f = 0; f < nb_scalar; ++f) {
                const auto x = dirtrans(trans, field(gps, f, nb_scalar), 1);
                dir          = std::max(dir, max_relative_difference(one(all, f, nb_scalar), x));
            }
            Log::info() << c.name << " " << gridname << ": inverse " << inv << ", direct " << dir << std::endl;
            EXPECT(inv < c.tolerance);
            EXPECT(dir < c.tolerance);
        }
    }
}

CASE("cropped grids: the global transform at the points of the domain") {
    const auto sp = random_spectra(T, 2);
    for (const auto& c : configurations()) {
        const InstructionSetScope simd(c.simd);
        // (also a grid with pole rows, of an odd number of latitudes)
        std::vector<std::string> gridnames = gaussian_grids;
        gridnames.emplace_back("L64x33");
        for (const auto& gridname : gridnames) {
            const std::vector<Domain> domains{europe(), southern_africa()};
            for (const Domain& domain : domains) {
                const Grid global(gridname);
                const Trans whole(global, T, c.config);
                const Trans crop(global, domain, T, c.config);
                const auto gp_global = invtrans(whole, sp, 2);
                const auto gp_crop   = invtrans(crop, sp, 2);

                // the global points by (latitude, longitude in [0, 360)), in micro-degrees
                auto key = [](PointLonLat p) {
                    const double lon = std::fmod(std::fmod(p.lon(), 360.) + 360., 360.);
                    return std::make_pair(std::llround(p.lat() * 1.e6), std::llround(lon * 1.e6) % 360000000);
                };
                std::map<std::pair<long long, long long>, size_t> index;
                size_t i = 0;
                for (const auto p : global.lonlat()) {
                    index[key(p)] = i++;
                }
                const size_t ng = size_t(global.size());
                const size_t nc = size_t(crop.grid().size());
                std::vector<double> ref;
                for (int f = 0; f < 2; ++f) {
                    for (const auto p : crop.grid().lonlat()) {
                        ATLAS_ASSERT(index.count(key(p)) == 1);
                        ref.push_back(gp_global[ng * size_t(f) + index[key(p)]]);
                    }
                }
                ATLAS_ASSERT(ref.size() == 2 * nc);
                const double err = max_relative_difference(gp_crop, ref);
                Log::info() << c.name << " " << gridname << ": " << err << std::endl;
                EXPECT(err < c.tolerance);
            }
        }
    }
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas

int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
