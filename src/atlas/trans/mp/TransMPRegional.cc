/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/trans/mp/TransMPRegional.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>
#include <type_traits>

#include "atlas/grid/StructuredGrid.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"
#include "atlas/trans/mp/TransMPLegendre.h"
#include "atlas/util/Constants.h"
#include "atlas/util/Earth.h"

namespace atlas::trans::mp {

using namespace detail;

// --------------------------------------------------------------------------------------------------------------------

TransMP::Regional::Regional(const TransMP& trans, const eckit::Configuration& config):
    trans_(trans), config_(config) {
    // Direct transforms of cropped grids: "" (none, refused), "fill" or "least_squares"
    const auto method = config.getString("regional_dirtrans", "");
    if (not method.empty() && method != "fill" && method != "least_squares") {
        ATLAS_THROW_EXCEPTION("TransMP: regional_dirtrans \"" << method
                                                              << "\" is not one of the supported: fill, least_squares");
    }
    method_ = method == "fill" ? Method::fill : method == "least_squares" ? Method::least_squares : Method::none;

    fill_width_ = config.getDouble("fill_width", 720. / std::max(trans_.truncation_, 1));
    if (not(fill_width_ > 0.)) {
        ATLAS_THROW_EXCEPTION("TransMP: fill_width " << fill_width_ << " is not > 0 (degrees)");
    }

    lambda_ = config.getDouble("least_squares_lambda", 1.e-6);
    ATLAS_ASSERT_MSG(lambda_ >= 0., "TransMP: least_squares_lambda " + std::to_string(lambda_) + " is not >= 0");

    // relative residual of the normal equations: above where each precision levels off (fp64 1e-8, fp32 3e-7); looser
    // tolerances stop the fits of winds early (T1279, a crop of O1280: 3 to 8 times less accurate with 1e-5, 1e-4)
    tolerance_ = config.getDouble("least_squares_tolerance", trans_.precision_ == Precision::fp32 ? 2.e-6 : 1.e-6);
    ATLAS_ASSERT_MSG(tolerance_ >= 0.,
                     "TransMP: least_squares_tolerance " + std::to_string(tolerance_) + " is not >= 0");

    max_iterations_ = config.getInt("least_squares_max_iterations", 100);
    ATLAS_ASSERT_MSG(max_iterations_ >= 0, "TransMP: least_squares_max_iterations " +
                                               std::to_string(max_iterations_) + " is not >= 0");

    // Direct transforms of fields with missing values (NaN): "throw" (default) or "least_squares"
    const auto missing = config.getString("missing_values", "throw");
    if (missing != "throw" && missing != "least_squares") {
        ATLAS_THROW_EXCEPTION("TransMP: missing_values \"" << missing
                                                           << "\" is not one of the supported: throw, least_squares");
    }
    missing_values_least_squares_ = missing == "least_squares";
}

const TransMP& TransMP::Regional::global_transform() const {
    std::call_once(global_once_, [this] {
        ATLAS_TRACE("TransMP: global transform (regional_dirtrans)");
        util::Config config(config_);
        config.set("write_legendre", "");
        config.set("export_legendre", false);
        global_.reset(new TransMP(trans_.geometry_->global, trans_.truncation_, config));
    });
    return *global_;
}

// --------------------------------------------------------------------------------------------------------------------

// Cropped grids, "fill": the fields on the global grid (area points as given, the others from the nearest point of
// the area, tapered to the area mean, winds to zero), transformed by the global transform. The area of a cropped
// structured grid is its rows (consecutive global latitudes) by a longitude window per row, and the rows of both
// grids have uniform spacing, so per global row (index arithmetic, no search):
// - its points within the window of the area row nearest in latitude: that row's point nearest in longitude, tapered
//   by the latitude distance only (one taper per row)
// - its points beyond either end of the window (the flanks): that end's point, tapered by the (haversine) distance,
//   in steps of the row spacing, up to fill_width_
// - the others, and rows farther than fill_width_ in latitude: the mean
// (not the geodesic nearest point near the corners, which a smooth extension does not need)
template <typename IOValue>
void TransMP::Regional::fill(const IOValue* const gp_fields[],
                             const SpectralFields<SpectralOutput<IOValue>>& spectra) const {
    ATLAS_TRACE("TransMP::dirtrans (regional_dirtrans fill)");
    const Geometry& geometry = *trans_.geometry_;
    const StructuredGrid g(trans_.grid_);
    const StructuredGrid gs(geometry.global);
    const idx_t jlatMin               = geometry.jlatMin;
    const std::vector<double>& weight = geometry.gaussian_weights();
    const idx_t ny    = g.ny();
    const idx_t nyG   = gs.ny();
    const double d2r  = util::Constants::degreesToRadians();
    const double w    = fill_width_ * d2r;
    const double s2w  = std::sin(w / 2.) * std::sin(w / 2.);
    const int nb_wind = 2 * int(spectra.vorticity.size());
    const int nb      = nb_wind + int(spectra.scalars.size());

    const std::vector<size_t> offset  = row_offsets(g);   // of each area row in the area fields
    const std::vector<size_t> offsetG = row_offsets(gs);  // of each global row

    // area means of the scalars, each point weighted by its share of the sphere (the Gaussian weight of its latitude
    // over the global row's points), in fp64
    std::vector<double> means(static_cast<size_t>(nb), 0.);
    double total = 0.;
    for (idx_t jr = 0; jr < ny; ++jr) {
        const idx_t jg  = jr + jlatMin;
        const double wr = weight[jg < nyG / 2 ? jg : nyG - 1 - jg] / double(gs.nx(jg));
        total += wr * double(g.nx(jr));
        for (int f = nb_wind; f < nb; ++f) {
            double sum = 0.;
            for (size_t i = offset[jr]; i < offset[jr + 1]; ++i) {
                sum += static_cast<double>(gp_fields[f][i]);
            }
            means[f] += wr * sum;
        }
    }
    for (auto& m : means) {
        m /= total;
    }

    PooledBuffer<IOValue> filled(offsetG.back() * size_t(nb));
    std::vector<IOValue*> out(static_cast<size_t>(nb));
    std::vector<const IOValue*> fields(static_cast<size_t>(nb));
    for (int f = 0; f < nb; ++f) {
        out[f]    = filled.data() + offsetG.back() * size_t(f);
        fields[f] = out[f];
    }
    auto mean = [&](size_t i0, size_t i1) {
        for (int f = 0; f < nb; ++f) {
            std::fill(out[f] + i0, out[f] + i1, static_cast<IOValue>(means[f]));
        }
    };

    auto taper = [&](double s2) {  // of the haversine sin^2(d/2)
        const double angle = 2. * std::asin(std::min(1., std::sqrt(s2)));
        return angle < w ? 0.5 * (1. + std::cos(M_PI * angle / w)) : 0.;
    };
    auto set = [&](size_t ig, size_t ip, double t) {
        for (int f = 0; f < nb; ++f) {
            out[f][ig] = static_cast<IOValue>(means[f] + t * (static_cast<double>(gp_fields[f][ip]) - means[f]));
        }
    };

    for (idx_t jg = 0; jg < nyG; ++jg) {
        const size_t og = offsetG[jg];
        mean(og, offsetG[jg + 1]);
        const idx_t jr     = std::clamp<idx_t>(jg - jlatMin, 0, ny - 1);  // the area row nearest in latitude
        const double sn    = std::sin((gs.y(jg) - g.y(jr)) * d2r / 2.);
        const double s2lat = sn * sn;
        if (s2lat >= s2w) {
            continue;
        }
        const double c   = std::cos(gs.y(jg) * d2r) * std::cos(g.y(jr) * d2r);
        const idx_t nxg  = gs.nx(jg);
        const double dxg = 360. / double(nxg);
        const idx_t nxr  = g.nx(jr);
        const double x0r = g.x(0, jr);
        const double dxr = nxr > 1 ? g.x(1, jr) - x0r : 360.;
        const double span = double(nxr - 1) * dxr;
        const size_t ir0  = offset[jr];
        const double t_in = taper(s2lat);

        // the first global point at or after the window start (circular), at delta (degrees) from it
        double base = std::fmod(gs.x(0, jg) - x0r, 360.);
        base        = base < 0. ? base + 360. : base;  // window start to the row's first point
        idx_t is    = base > 0. ? idx_t(std::ceil((360. - base) / dxg - 1.e-9)) % nxg : 0;
        double delta = std::fmod(base + double(is) * dxg, 360.);
        delta        = delta > 360. - 1.e-9 ? 0. : delta;
        auto global_index = [&](long i) { return og + size_t(((i % nxg) + nxg) % nxg); };

        if (span + dxr >= 360. - 1.e-9) {  // (a whole row)
            for (idx_t j = 0; j < nxg; ++j) {
                const long ir = std::lround((delta + double(j) * dxg) / dxr) % nxr;
                set(global_index(is + j), ir0 + eckit::into_unsigned(ir), t_in);
            }
            continue;
        }

        const idx_t n_in = delta <= span ? idx_t(std::floor((span - delta) / dxg + 1.e-9)) + 1 : 0;
        for (idx_t j = 0; j < n_in; ++j) {
            const idx_t ir = std::clamp<idx_t>(idx_t(std::lround((delta + double(j) * dxg) / dxr)), 0, nxr - 1);
            set(global_index(is + j), ir0 + eckit::into_unsigned(ir), t_in);
        }
        // flanks: beyond the window's end (right) and before its start (left), until fill_width_ or they meet
        const double right0 = delta + double(n_in) * dxg - span;  // first right point, from the end
        const double left0  = dxg - delta;                         // first left point, from the start
        auto flank = [&](double d0, idx_t nmax, auto&& index, size_t ip) {  // points set
            idx_t k = 0;
            for (double t; k < nmax && (t = taper(s2lat + c * std::pow(std::sin((d0 + double(k) * dxg) * d2r / 2.), 2))) > 0.;
                 ++k) {
                set(index(k), ip, t);
            }
            return k;
        };
        const idx_t nright = flank(right0, nxg - n_in, [&](idx_t k) { return global_index(is + n_in + k); },
                                   ir0 + eckit::into_unsigned(nxr - 1));
        flank(left0, nxg - n_in - nright, [&](idx_t k) { return global_index(is - 1 - k); }, ir0);
    }
    global_transform().dirtrans_fields(fields.data(), spectra, Direction::direct);
}

// The diagonals of the least squares problems, per coefficient of a field: the regularisation, and the diagonal of the
// normal equations (the Jacobi preconditioner), of scalars and of vorticity/divergence
TransMP::Regional::Diagonals TransMP::Regional::diagonals() const {
    const Geometry& geometry = *trans_.geometry_;
    const Legendre& legendre = *trans_.legendre_;
    const int T              = trans_.truncation_;
    const size_t nsp         = 2 * legendre_size(eckit::into_unsigned(T));
    Diagonals d;

    // regularisation per coefficient: lambda N (1 + (n (n + 1) / (T (T + 1)))^2), N the number of points of the
    // global grid (A^T A is about N times the area's concentration operator, eigenvalues in [0, 1]: lambda bounds its
    // condition number, as coefficients barely present in the area are held by the regularisation only); winds scaled
    // by a^2 / (n (n + 1)) (as their stream function/velocity potential)
    const double a2 = util::Earth::radius() * util::Earth::radius();
    const double TT = double(T) * double(T + 1);
    d.regularisation.assign(nsp, 0.);
    d.regularisation_wind.assign(nsp, 0.);
    for (int m = 0; m <= T; m++) {
        for (int n = m; n <= T; n++) {
            const size_t k  = 2 * spectral_index(T, m, n);
            const double nn = double(n) * double(n + 1);
            const double r  = lambda_ * double(geometry.global.size()) * (1. + (nn / TT) * (nn / TT));
            d.regularisation[k] = d.regularisation[k + 1] = r;
            d.regularisation_wind[k] = d.regularisation_wind[k + 1] = r * a2 / std::max(nn, 1.);  // (n = 0: r = 0)
        }
    }

    // diagonal of A^T A (scalars): per (m, n), sum over the area's latitudes of P_n^m(lat)^2 c^2 (sum over its
    // longitudes of cos^2 (real part), sin^2 (imaginary part) of m lon), c = 1 for m = 0 and 2 otherwise
    d.diagonal.assign(nsp, 0.);
    d.diagonal_wind.assign(nsp, 0.);
    {
        const StructuredGrid& g = trans_.structured_;
        const int nlats = int(g.ny());
        // the polynomials of m at a latitude, symmetric and antisymmetric in descending n (as the tables)
        std::vector<double> sym(num_n(T + 1, 0, true));
        std::vector<double> asym(num_n(T + 1, 0, false));
        auto polynomial = [&](int jm, int jn) { return ((jn - jm) % 2 == 0 ? sym : asym)[size_t((T + 1 - jn) / 2)]; };
        for (int jlat = 0; jlat < nlats; ++jlat) {
            // its Legendre latitude (as the inverse Legendre transform merges the hemispheres)
            const bool north = jlat < geometry.nlatsNH;
            const int L      = north ? geometry.nlatsLegReduced - geometry.nlatsNH + jlat
                                     : geometry.nlatsLegReduced - geometry.nlatsSH + (nlats - 1 - jlat);
            const idx_t nx    = g.nx(jlat);
            const double lon0 = g.x(0, jlat) * util::Constants::degreesToRadians();
            const double dlon = nx > 1 ? (g.x(1, jlat) - g.x(0, jlat)) * util::Constants::degreesToRadians() : 0.;
            for (int m = 0; m <= T; m++) {
                // sum of cos(2 m lon) over the latitude's longitudes (Dirichlet kernel)
                const double t0 = 2. * m * lon0;
                const double dt = 2. * m * dlon;
                const double sh = std::sin(dt / 2.);
                const double S  = std::abs(sh) < 1.e-12 ? double(nx) * std::cos(t0)
                                                        : std::sin(double(nx) * dt / 2.) / sh *
                                                             std::cos(t0 + double(nx - 1) * dt / 2.);
                const double c2 = m == 0 ? 1. : 4.;
                if (L >= 0) {
                    legendre.polynomials(m, L, sym.data(), asym.data());
                }
                for (int n = m; n <= T; n++) {
                    const double P2 = L >= 0 ? polynomial(m, n) * polynomial(m, n) : 0.;
                    const size_t k  = 2 * spectral_index(T, m, n);
                    d.diagonal[k] += P2 * c2 * (double(nx) + S) / 2.;
                    d.diagonal[k + 1] += m == 0 ? 0. : P2 * c2 * (double(nx) - S) / 2.;
                }
            }
        }
        for (int m = 0; m <= T; m++) {
            for (int n = m; n <= T; n++) {
                const size_t k  = 2 * spectral_index(T, m, n);
                const double nn = std::max(double(n) * double(n + 1), 1.);
                for (size_t i = k; i < k + 2; ++i) {
                    d.diagonal_wind[i] = d.diagonal[i] * a2 / nn + d.regularisation_wind[i];
                    d.diagonal[i] += d.regularisation[i];
                    d.diagonal[i]      = d.diagonal[i] > 0. ? d.diagonal[i] : 1.;
                    d.diagonal_wind[i] = d.diagonal_wind[i] > 0. ? d.diagonal_wind[i] : 1.;
                }
            }
        }
    }
    return d;
}

// Cropped grids, "least_squares": per scalar field and per vorticity/divergence pair, conjugate gradients on the
// normal equations (A^T A + lambda N L^T L) s = A^T g, from the "fill" coefficients; A is this (cropped) transform's
// invtrans and A^T its adjoint. All the fields are transformed together, each with its own step lengths.
// Preconditioned by the diagonal of the normal equations (Jacobi): of A^T A for scalars, from the polynomials at the
// area's latitudes and the sums of cos^2, sin^2 (m lon) over its longitudes (closed form); for winds, scaled as from
// stream function/velocity potential (a^2 / (n (n + 1))). Area coefficients' norms differ by orders of magnitude
// (wavenumbers barely present in the area), which slows plain conjugate gradients
template <typename IOValue>
void TransMP::Regional::least_squares(const IOValue* const gp_fields[],
                                      const SpectralFields<SpectralOutput<IOValue>>& spectra, const bool mask) const {
    ATLAS_TRACE(mask ? "TransMP::dirtrans (missing_values least_squares)"
                     : "TransMP::dirtrans (regional_dirtrans least_squares)");
    const int T                = trans_.truncation_;
    const int nb_vordiv        = int(spectra.vorticity.size());
    const int nb_scalar_fields = int(spectra.scalars.size());
    const int nb_fields        = 2 * nb_vordiv + nb_scalar_fields;  // spectral (vorticity, divergence, scalars)
    const int nb_problems      = nb_vordiv + nb_scalar_fields;
    const size_t nsp           = 2 * legendre_size(eckit::into_unsigned(T));
    const size_t ngp           = eckit::into_unsigned(trans_.grid_.size());
    auto problem_of = [nb_vordiv](int jfld) { return jfld < 2 * nb_vordiv ? jfld % nb_vordiv : jfld - nb_vordiv; };

    // the fields of a spectral vector (fp64): vorticity of each pair, divergence of each pair, scalars; to read (of a
    // const vector) or to write
    auto fields = [&](auto* v) {
        using Field = std::conditional_t<std::is_const_v<std::remove_pointer_t<decltype(v)>>, SpectralField<double>,
                                         SpectralOutput<double>>;
        SpectralFields<Field> f;
        for (int i = 0; i < nb_vordiv; ++i) {
            f.vorticity.push_back({v + nsp * size_t(i), 1, T});
            f.divergence.push_back({v + nsp * size_t(nb_vordiv + i), 1, T});
        }
        for (int i = 0; i < nb_scalar_fields; ++i) {
            f.scalars.push_back({v + nsp * size_t(2 * nb_vordiv + i), 1, T});
        }
        return f;
    };

    const Diagonals d = diagonals();

    auto precondition = [&](const std::vector<double>& r, std::vector<double>& z) {
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            const auto& diagonal = jfld < 2 * nb_vordiv ? d.diagonal_wind : d.diagonal;
            for (size_t i = 0; i < nsp; ++i) {
                z[nsp * size_t(jfld) + i] = r[nsp * size_t(jfld) + i] / diagonal[i];
            }
        }
    };

    PooledBuffer<double> gp(ngp * size_t(nb_fields));
    std::vector<double*> gp_ptrs(static_cast<size_t>(nb_fields));
    for (int jfld = 0; jfld < nb_fields; ++jfld) {
        gp_ptrs[jfld] = gp.data() + ngp * size_t(jfld);
    }
    const std::vector<const double*> gp_cptrs(gp_ptrs.begin(), gp_ptrs.end());

    auto adjoint = [&](double* out) {
        trans_.dirtrans_fields(gp_cptrs.data(), fields(out), Direction::adjoint);
    };
    // missing points (mask): of each scalar, of each wind pair (u or v), not fitted (A: invtrans, then zeroed there)
    std::vector<std::vector<size_t>> missing(static_cast<size_t>(nb_fields));
    if (mask) {
        for (int i = 0; i < nb_vordiv; ++i) {
            const IOValue* u = gp_fields[i];
            const IOValue* v = gp_fields[nb_vordiv + i];
            for (size_t j = 0; j < ngp; ++j) {
                if (std::isnan(u[j]) || std::isnan(v[j])) {
                    missing[i].push_back(j);
                }
            }
            missing[nb_vordiv + i] = missing[i];
        }
        for (int jfld = 2 * nb_vordiv; jfld < nb_fields; ++jfld) {
            const IOValue* g = gp_fields[jfld];
            for (size_t j = 0; j < ngp; ++j) {
                if (std::isnan(g[j])) {
                    missing[jfld].push_back(j);
                }
            }
        }
    }
    auto zero_missing = [&] {
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            for (size_t j : missing[jfld]) {
                gp_ptrs[jfld][j] = 0.;
            }
        }
    };

    auto normal = [&](const double* v, double* out) {  // (A^T A + regularisation) v
        trans_.invtrans_fields(fields(v), gp_ptrs.data());
        zero_missing();
        adjoint(out);
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            const auto& reg = jfld < 2 * nb_vordiv ? d.regularisation_wind : d.regularisation;
            for (size_t i = 0; i < nsp; ++i) {
                out[nsp * size_t(jfld) + i] += reg[i] * v[nsp * size_t(jfld) + i];
            }
        }
    };
    auto dot = [&](const std::vector<double>& x, const std::vector<double>& y) {  // per problem
        std::vector<double> d(size_t(nb_problems), 0.);
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            double s = 0.;
            for (size_t i = nsp * size_t(jfld), e = i + nsp; i < e; ++i) {
                s += x[i] * y[i];
            }
            d[problem_of(jfld)] += s;
        }
        return d;
    };

    // right-hand side A^T g (the grid points in fp64)
    const size_t size = nsp * size_t(nb_fields);
    std::vector<double> b(size), x(size), r(size), z(size), p(size), q(size);
    for (int jfld = 0; jfld < nb_fields; ++jfld) {
        std::transform(gp_fields[jfld], gp_fields[jfld] + ngp, gp_ptrs[jfld],
                       [](IOValue v) { return static_cast<double>(v); });
    }

    // scalars: their mean (of the points not missing) removed, added to the (0, 0) coefficient after; regularised
    // with it, the fit would rather hold the mean over the area only, an edge ringing into the area
    std::vector<double> means(static_cast<size_t>(nb_fields), 0.);
    for (int jfld = 2 * nb_vordiv; jfld < nb_fields; ++jfld) {
        double* g    = gp_ptrs[jfld];
        double sum   = 0.;
        size_t count = 0;
        for (size_t j = 0; j < ngp; ++j) {
            if (not std::isnan(g[j])) {
                sum += g[j];
                ++count;
            }
        }
        means[jfld] = count > 0 ? sum / double(count) : 0.;
        std::for_each(g, g + ngp, [&](double& v) { v -= means[jfld]; });
    }
    zero_missing();
    adjoint(b.data());

    // start: "fill" (cropped grids) or the direct transform (global), from the grid points still in gp, the missing
    // ones set to their field's mean (of the points not missing; winds: zero)
    for (int jfld = 2 * nb_vordiv; jfld < nb_fields && mask; ++jfld) {
        const size_t n = ngp - missing[jfld].size();
        const double s = std::accumulate(gp_ptrs[jfld], gp_ptrs[jfld] + ngp, 0.);  // (missing points are zero)
        for (size_t j : missing[jfld]) {
            gp_ptrs[jfld][j] = n > 0 ? s / double(n) : 0.;
        }
    }
    {
        const auto f = fields(x.data());
        if (trans_.grid_.domain().global()) {
            trans_.dirtrans_fields(gp_cptrs.data(), f, Direction::direct);
        }
        else {
            fill(gp_cptrs.data(), f);
        }
    }
    normal(x.data(), q.data());
    for (size_t i = 0; i < size; ++i) {
        r[i] = b[i] - q[i];
    }
    precondition(r, z);
    p                        = z;
    std::vector<double> rz   = dot(r, z);
    std::vector<double> rr   = dot(r, r);
    std::vector<double> bb   = dot(b, b);
    std::vector<bool> active(static_cast<size_t>(nb_problems));
    auto converged = [&](int i) { return rr[i] <= tolerance_ * tolerance_ * bb[i]; };
    for (int i = 0; i < nb_problems; ++i) {
        active[i] = not converged(i);
    }

    int iterations = 0;
    for (; iterations < max_iterations_ && std::count(active.begin(), active.end(), true) > 0;
         ++iterations) {
        normal(p.data(), q.data());
        const std::vector<double> pq = dot(p, q);
        std::vector<double> alpha(size_t(nb_problems), 0.);
        for (int i = 0; i < nb_problems; ++i) {
            alpha[i] = active[i] && pq[i] > 0. ? rz[i] / (pq[i] > 0. ? pq[i] : 1.) : 0.;  // (no division by 0)
        }
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            const double a = alpha[problem_of(jfld)];
            for (size_t i = nsp * size_t(jfld), e = i + nsp; i < e; ++i) {
                x[i] += a * p[i];
                r[i] -= a * q[i];
            }
        }
        precondition(r, z);
        rr                               = dot(r, r);
        const std::vector<double> rz_new = dot(r, z);
        std::vector<double> beta(size_t(nb_problems), 0.);
        for (int i = 0; i < nb_problems; ++i) {
            beta[i]   = active[i] && rz[i] > 0. ? rz_new[i] / (rz[i] > 0. ? rz[i] : 1.) : 0.;
            rz[i]     = rz_new[i];
            active[i] = active[i] && pq[i] > 0. && not converged(i);
        }
        for (int jfld = 0; jfld < nb_fields; ++jfld) {
            const int i    = problem_of(jfld);
            const double c = beta[i];
            for (size_t j = nsp * size_t(jfld), e = j + nsp; j < e; ++j) {
                p[j] = active[i] ? z[j] + c * p[j] : 0.;
            }
        }
    }
    double worst = 0.;
    for (int i = 0; i < nb_problems; ++i) {
        worst = std::max(worst, bb[i] > 0. ? std::sqrt(rr[i] / (bb[i] > 0. ? bb[i] : 1.)) : 0.);
    }
    Log::debug() << "TransMP::dirtrans least_squares: " << iterations << " iterations, relative residual " << worst
                 << std::endl;

    for (int i = 0; i < nb_vordiv; ++i) {
        for (size_t k = 0; k < nsp; ++k) {
            spectra.vorticity[i][k]  = static_cast<IOValue>(x[nsp * size_t(i) + k]);
            spectra.divergence[i][k] = static_cast<IOValue>(x[nsp * size_t(nb_vordiv + i) + k]);
        }
    }
    for (int i = 0; i < nb_scalar_fields; ++i) {
        x[nsp * size_t(2 * nb_vordiv + i)] += means[size_t(2 * nb_vordiv + i)];
        for (size_t k = 0; k < nsp; ++k) {
            spectra.scalars[i][k] = static_cast<IOValue>(x[nsp * size_t(2 * nb_vordiv + i) + k]);
        }
    }
}

template void TransMP::Regional::fill<double>(const double* const[],
                                              const SpectralFields<SpectralOutput<double>>&) const;
template void TransMP::Regional::least_squares<double>(const double* const[],
                                                       const SpectralFields<SpectralOutput<double>>&, bool) const;

}  // namespace atlas::trans::mp
