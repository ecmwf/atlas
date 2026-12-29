/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

// The "mp" backend's interfaces, around the transforms tested in the other test_trans_mp_*:
// - Field and FieldSet versions, as the array versions
// - one pointer per field, and the adjoint of scalars with winds, as the other array versions
// - what is not implemented
// - accessors

#include <algorithm>
#include <random>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/grid.h"
#include "atlas/option.h"
#include "atlas/parallel/omp/omp.h"
#include "atlas/trans/Trans.h"
#include "atlas/trans/mp/TransMP.h"

#include "tests/AtlasTestEnvironment.h"
#include "tests/trans/TransMPTestTools.h"


namespace atlas {
namespace test {

//-----------------------------------------------------------------------------

using trans::Trans;

constexpr int T = 15;

size_t nb_spectral(int nb_fields) {
    return size_t((T + 1) * (T + 2) * nb_fields);
}

std::vector<double> random_values(size_t size, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1., 1.);
    std::vector<double> values(size);
    for (auto& v : values) {
        v = dist(gen);
    }
    return values;
}

Field make_field(const std::vector<double>& values, const array::ArrayShape& shape) {
    Field field("field", array::make_datatype<double>(), shape);
    std::copy(values.begin(), values.end(), field.array().host_data<double>());
    return field;
}

std::vector<double> values(const Field& field) {
    const auto* data = field.array().host_data<double>();
    return {data, data + field.size()};
}

util::Config mp(const std::string& precision = "fp64") {
    return option::type("mp") | util::Config("legendre_precision", precision);
}

//-----------------------------------------------------------------------------

CASE("Field and FieldSet versions, as the array versions") {
    const Trans trans(Grid("O16"), T, mp());
    const auto N = size_t(trans.grid().size());

    const auto sp = random_values(nb_spectral(1), 1);
    const auto vo = random_values(nb_spectral(1), 2);
    const auto di = random_values(nb_spectral(1), 3);

    std::vector<double> gp(N);
    std::vector<double> wind(2 * N);
    trans.invtrans(1, sp.data(), gp.data());
    trans.invtrans(1, vo.data(), di.data(), wind.data());

    SECTION("scalar") {
        Field gpfield("gp", array::make_datatype<double>(), array::make_shape(N));
        trans.invtrans(make_field(sp, array::make_shape(sp.size())), gpfield);
        EXPECT(values(gpfield) == gp);
    }

    SECTION("scalars") {
        FieldSet spfields;
        FieldSet gpfields;
        for (int i = 0; i < 2; ++i) {
            spfields.add(make_field(sp, array::make_shape(sp.size())));
            gpfields.add(Field("gp" + std::to_string(i), array::make_datatype<double>(), array::make_shape(N)));
        }
        trans.invtrans(spfields, gpfields);
        EXPECT(values(gpfields[0]) == gp);
        EXPECT(values(gpfields[1]) == gp);
    }

    SECTION("winds, (component, point)") {
        Field windfield("wind", array::make_datatype<double>(), array::make_shape(2, N));
        trans.invtrans_vordiv2wind(make_field(vo, array::make_shape(vo.size())),
                                   make_field(di, array::make_shape(di.size())), windfield);
        EXPECT(values(windfield) == wind);
    }

    SECTION("winds, (point, component)") {
        Field windfield("wind", array::make_datatype<double>(), array::make_shape(N, 2));
        trans.invtrans_vordiv2wind(make_field(vo, array::make_shape(vo.size())),
                                   make_field(di, array::make_shape(di.size())), windfield);
        const auto uv = array::make_view<double, 2>(windfield);
        for (size_t j = 0; j < N; ++j) {
            EXPECT(uv(j, 0) == wind[j]);
            EXPECT(uv(j, 1) == wind[N + j]);
        }
    }

    SECTION("outputs of other sizes or shapes: rejected") {
        Field small("gp", array::make_datatype<double>(), array::make_shape(N - 1));
        EXPECT_THROWS(trans.invtrans(make_field(sp, array::make_shape(sp.size())), small));

        Field wind3("wind", array::make_datatype<double>(), array::make_shape(3, N));
        EXPECT_THROWS(trans.invtrans_vordiv2wind(make_field(vo, array::make_shape(vo.size())),
                                                 make_field(di, array::make_shape(di.size())), wind3));
        Field spvo = make_field(vo, array::make_shape(vo.size()));
        Field spdi = make_field(di, array::make_shape(di.size()));
        EXPECT_THROWS(trans.dirtrans_wind2vordiv(wind3, spvo, spdi));
    }
}

//-----------------------------------------------------------------------------

CASE("one pointer per field, and the adjoint of scalars with winds, as the other array versions") {
    const Trans trans(Grid("O16"), T, mp());
    const auto N = size_t(trans.grid().size());

    SECTION("direct transform of scalars, one pointer per field") {
        const auto gp = random_values(2 * N, 4);  // two fields, one after the other

        std::vector<double> interleaved(nb_spectral(2));
        trans.dirtrans(2, gp.data(), interleaved.data());

        std::vector<double> sp0(nb_spectral(1));
        std::vector<double> sp1(nb_spectral(1));
        const double* const gp_fields[] = {gp.data(), gp.data() + N};
        double* const sp_fields[]       = {sp0.data(), sp1.data()};
        trans.dirtrans(2, gp_fields, sp_fields);

        for (size_t i = 0; i < nb_spectral(1); ++i) {
            EXPECT(sp0[i] == interleaved[2 * i]);
            EXPECT(sp1[i] == interleaved[2 * i + 1]);
        }
    }

    SECTION("adjoint of scalars with winds, as of each") {
        const auto gp = random_values(3 * N, 5);  // u, v, then the scalar

        std::vector<double> vo(nb_spectral(1));
        std::vector<double> di(nb_spectral(1));
        std::vector<double> sp(nb_spectral(1));
        trans.invtrans_adj(1, gp.data(), 1, vo.data(), di.data(), sp.data());

        std::vector<double> vo_ref(nb_spectral(1));
        std::vector<double> di_ref(nb_spectral(1));
        std::vector<double> sp_ref(nb_spectral(1));
        trans.invtrans_adj(1, gp.data(), vo_ref.data(), di_ref.data());
        trans.invtrans_adj(1, gp.data() + 2 * N, sp_ref.data());

        // the same products in another blocking of the fields: equal to rounding (bit-identical unless the compiler
        // reorders the sums, as icpx's default -fp-model=fast does)
        EXPECT(max_relative_difference(vo, vo_ref) < 1.e-14);
        EXPECT(max_relative_difference(di, di_ref) < 1.e-14);
        EXPECT(max_relative_difference(sp, sp_ref) < 1.e-14);
    }
}

CASE("one pointer per field, the other backends: one output per field") {
    // (TransImpl's interlacing, as "local" and "ifs" use it): options adding outputs ("ifs") rejected
    const Trans local(Grid("O16"), T, option::type("local"));
    const auto N = size_t(local.grid().size());

    std::vector<double> sp(nb_spectral(1), 0.);
    std::vector<double> gp(N);
    const double* const sp_fields[] = {sp.data()};
    double* const gp_fields[]       = {gp.data()};
    EXPECT_NO_THROW(local.invtrans(1, sp_fields, gp_fields));
    EXPECT_THROWS(local.invtrans(1, sp_fields, gp_fields, util::Config("scalar_derivatives", true)));
    EXPECT_THROWS(local.invtrans(1, sp_fields, gp_fields, util::Config("vorticity_divergence_fields", true)));
}

//-----------------------------------------------------------------------------

CASE("not implemented: gradients, adjoints of Fields") {
    const Trans trans(Grid("O16"), T, mp());

    Field sp("sp", array::make_datatype<double>(), array::make_shape(nb_spectral(1)));
    Field gp("gp", array::make_datatype<double>(), array::make_shape(trans.grid().size()));
    Field wind("wind", array::make_datatype<double>(), array::make_shape(2, trans.grid().size()));
    FieldSet sps;
    FieldSet gps;
    sps.add(sp);
    gps.add(gp);

    EXPECT_THROWS(trans.invtrans_grad(sp, gp));
    EXPECT_THROWS(trans.invtrans_grad(sps, gps));
    EXPECT_THROWS(trans.invtrans_grad_adj(gp, sp));
    EXPECT_THROWS(trans.invtrans_grad_adj(gps, sps));
    EXPECT_THROWS(trans.invtrans_adj(gp, sp));
    EXPECT_THROWS(trans.invtrans_adj(gps, sps));
    EXPECT_THROWS(trans.invtrans_vordiv2wind_adj(wind, sp, sp));
    EXPECT_THROWS(trans.dirtrans_adj(sp, gp));
    EXPECT_THROWS(trans.dirtrans_adj(sps, gps));
    EXPECT_THROWS(trans.dirtrans_wind2vordiv_adj(sp, sp, wind));
}

//-----------------------------------------------------------------------------

CASE("threads of OpenMP: the same results whatever their number") {
    // (one thread in builds without OpenMP)
    const int threads = atlas_omp_get_max_threads();

    const std::vector<std::string> gridnames{"O32", "F32", "F48", "H8"};
    for (const std::string& gridname : gridnames) {
        const std::vector<std::string> precisions{"fp64", "fp32"};
        for (const std::string& precision : precisions) {
            const Trans trans(Grid(gridname), T, mp(precision));
            const bool gaussian = gridname != "H8";

            // scalars (few: the kernels; many: BLAS) and winds, inverse and direct
            auto results = [&](int nb_threads) {
                atlas_omp_set_num_threads(nb_threads);

                std::vector<std::vector<double>> r;
                const std::vector<int> nb_fields_list{1, 9};
                for (const int nb_fields : nb_fields_list) {
                    r.push_back(invtrans(trans, random_spectra(T, nb_fields), nb_fields));
                    if (gaussian) {
                        r.push_back(dirtrans(trans, r.back(), nb_fields));
                    }
                }

                r.push_back(invtrans_winds(trans, random_spectra(T, 2, 2, true), random_spectra(T, 2, 3, true), 2));
                if (gaussian) {
                    const auto vordiv = dirtrans_winds(trans, r.back(), 2);
                    r.push_back(vordiv.first);
                    r.push_back(vordiv.second);
                }
                return r;
            };

            const auto one = results(1);
            EXPECT(results(2) == one);
            EXPECT(results(3) == one);
            EXPECT(results(8) == one);
        }
    }

    // unstructured grids: points shared between threads
    {
        const Grid points = UnstructuredGrid(std::vector<PointXY>{{0., 0.}, {90., 45.}, {180., -30.}, {270., 80.}});
        const Trans trans(points, T, mp());
        const auto sp = random_spectra(T, 2);

        atlas_omp_set_num_threads(1);
        const auto one = invtrans(trans, sp, 2);

        atlas_omp_set_num_threads(3);
        EXPECT(invtrans(trans, sp, 2) == one);
    }

    atlas_omp_set_num_threads(threads);
}

CASE("no fields: nothing to transform") {
    const Trans trans(Grid("O16"), T, mp());
    std::vector<double> none;
    EXPECT_NO_THROW(trans.invtrans(0, none.data(), none.data()));
    EXPECT_NO_THROW(trans.dirtrans(0, none.data(), none.data()));
}

CASE("constructed as such, with and without a domain or a cache") {
    const Grid grid("O16");
    const auto sp  = random_spectra(T, 1);
    const auto ref = invtrans(Trans(grid, T, mp()), sp, 1);

    auto transformed = [&](const trans::mp::TransMP& trans) {
        std::vector<double> gp(size_t(trans.grid().size()));
        trans.invtrans(1, sp.data(), gp.data());
        return gp;
    };
    EXPECT(transformed(trans::mp::TransMP(grid, T)) == ref);
    EXPECT(transformed(trans::mp::TransMP(grid, grid.domain(), T)) == ref);
    EXPECT(transformed(trans::mp::TransMP(trans::Cache(), grid, T)) == ref);
}

CASE("accessors") {
    const std::vector<std::string> precisions{"fp64", "fp32"};
    for (const std::string& precision : precisions) {
        const Trans trans(Grid("O16"), T, mp(precision));
        const auto* impl = dynamic_cast<const trans::mp::TransMP*>(trans.get());
        ASSERT(impl != nullptr);

        EXPECT(impl->precision() == (precision == "fp64" ? trans::mp::TransMP::Precision::fp64
                                                         : trans::mp::TransMP::Precision::fp32));
        EXPECT(impl->nb_spectral_coefficients_global() == nb_spectral(1));
    }
}

//-----------------------------------------------------------------------------

}  // namespace test
}  // namespace atlas


int main(int argc, char** argv) {
    return atlas::test::run(argc, argv);
}
