// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/// detail::convert, the body of every result's, limits', gains' and spec's as<U>() (#296): one
/// struct with a member of each kind converts each by its rule, double to float and float to
/// double, at compile time and at run time; detail::member_count counts by braces, a base as one
/// member, and never forms the braces that would instantiate KalmanNoise's required initializers.

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/filters/fir.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/toolbox/bounds.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {

/// A member of each kind as<U>() meets: each converts by its rule.
template<typename T>
struct EveryMember {
    T                                                                scalar{};                                    ///< T: static_cast
    damp::type_identity_t<T>                                         same_scalar{};                               ///< T spelled through an alias: static_cast
    Matrix<2, 2, T>                                                  gain{};                                      ///< as<U>()
    Bounds<2, T>                                                     box{};                                       ///< as<U>(): an unbounded end stays one
    damp::array<damp::complex<T>, 3>                                 poles{};                                     ///< element by element, complex<T> to complex<U>
    damp::array<T, 2>                                                taps{};                                      ///< element by element
    design::PIDGains<T>                                              nested{};                                    ///< as<U>(), itself detail::convert
    damp::array<design::LeadLagGains<T>, 2>                          sections{};                                  ///< element by element through as<U>()
    [[no_unique_address]] detail::Off<detail::OffSlot::design_point> off{};                                       ///< copied
    design::DesignStatus                                             status{design::DesignStatus::not_converged}; ///< copied
    size_t                                                           index{0};                                    ///< copied
    bool                                                             flag{false};                                 ///< copied
    design::Harmonics<2>                                             option{{1, 5}};                              ///< copied, its C array with it

    template<typename U>
    [[nodiscard]] constexpr EveryMember<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(detail::member_count<EveryMember<double>> == 13);
static_assert(detail::member_count<EveryMember<float>> == 13);

template<typename T>
[[nodiscard]] constexpr EveryMember<T> filled() {
    EveryMember<T> m{};
    m.scalar = static_cast<T>(0.1);
    m.same_scalar = static_cast<T>(-2.7);
    m.gain = Matrix{{static_cast<T>(1.1), T{2}}, {T{3}, static_cast<T>(0.3)}};
    m.box = Bounds<2, T>{.lower = ColVec{static_cast<T>(-1.5), -damp::numeric_limits<T>::max()}, .upper = ColVec{static_cast<T>(1.5), damp::numeric_limits<T>::max()}};
    m.poles = {damp::complex<T>{T{0.5}, static_cast<T>(-0.2)}, damp::complex<T>{static_cast<T>(0.1), T{0}}, damp::complex<T>{static_cast<T>(-0.3), static_cast<T>(0.7)}};
    m.taps = {static_cast<T>(0.9), static_cast<T>(-0.4)};
    m.nested = design::PIDGains<T>{.Kp = static_cast<T>(1.3), .Ki = static_cast<T>(0.6), .Kd = static_cast<T>(0.05), .tracking_time = T{2}, .b = T{0.5}, .c = T{0}, .Tf = static_cast<T>(0.01)};
    m.sections = {design::LeadLagGains<T>{T{2}, static_cast<T>(0.3), T{3}}, design::LeadLagGains<T>{T{1}, T{1}, static_cast<T>(7.1)}};
    m.status = design::DesignStatus::ok;
    m.index = 7;
    m.flag = true;
    m.option = design::Harmonics<2>{{3, 9}};
    return m;
}

/// Every member of @p from converted to U, checked against its rule.
template<typename T, typename U>
[[nodiscard]] constexpr bool converts_each() {
    constexpr EveryMember<T> from = filled<T>();
    const EveryMember<U>     to = from.template as<U>();
    static_assert(damp::is_same_v<decltype(to.poles), damp::array<damp::complex<U>, 3>>);
    static_assert(damp::is_same_v<decltype(to.sections), damp::array<design::LeadLagGains<U>, 2>>);
    static_assert(damp::is_same_v<decltype(to.off), detail::Off<detail::OffSlot::design_point>>);
    bool ok = to.scalar == static_cast<U>(from.scalar) && to.same_scalar == static_cast<U>(from.same_scalar);
    for (size_t i = 0; i < 2; ++i) {
        for (size_t j = 0; j < 2; ++j) {
            ok = ok && to.gain(i, j) == static_cast<U>(from.gain(i, j));
        }
        ok = ok && to.taps[i] == static_cast<U>(from.taps[i]);
        ok = ok && to.sections[i].K == static_cast<U>(from.sections[i].K) && to.sections[i].z == static_cast<U>(from.sections[i].z)
          && to.sections[i].p == static_cast<U>(from.sections[i].p);
    }
    // The finite ends are cast; the unbounded ones stay unbounded in U, as Bounds::as reads them.
    ok = ok && to.box.lower(0) == static_cast<U>(from.box.lower(0)) && to.box.upper(0) == static_cast<U>(from.box.upper(0));
    ok = ok && to.box.lower(1) == -damp::numeric_limits<U>::max() && to.box.upper(1) == damp::numeric_limits<U>::max();
    for (size_t i = 0; i < 3; ++i) {
        ok = ok && to.poles[i].real() == static_cast<U>(from.poles[i].real()) && to.poles[i].imag() == static_cast<U>(from.poles[i].imag());
    }
    ok = ok && to.nested.Kp == static_cast<U>(from.nested.Kp) && to.nested.Ki == static_cast<U>(from.nested.Ki) && to.nested.Kd == static_cast<U>(from.nested.Kd)
      && to.nested.tracking_time == static_cast<U>(from.nested.tracking_time) && to.nested.b == static_cast<U>(from.nested.b)
      && to.nested.c == static_cast<U>(from.nested.c) && to.nested.Tf == static_cast<U>(from.nested.Tf);
    ok = ok && to.status == design::DesignStatus::ok && to.index == 7 && to.flag && to.option.orders[0] == 3 && to.option.orders[1] == 9;
    return ok;
}

static_assert(converts_each<double, float>());
static_assert(converts_each<float, double>());
static_assert(converts_each<double, double>());

// A base counts as one member.
struct WithBase : mat::EigenResult<2, double> {
    double more{};
};
static_assert(detail::member_count<WithBase> == 2);
// KalmanNoise's fields are required: braces that leave one out do not compile. Counted from the
// top, its braces always give both, so its required initializers are never instantiated.
static_assert(detail::member_count<design::KalmanNoise<2, 1, double>> == 2);
static_assert(design::KalmanNoise<1, 1, double>{.Q = Matrix<1, 1, double>{0.25}, .R = Matrix<1, 1, double>{0.5}}.as<float>().R(0, 0) == 0.5f);
// Every result struct of the linear algebra converts.
static_assert([] {
    constexpr Matrix<2, 2> A{{2.0, 0.5}, {0.5, 1.0}};
    const auto             near = [](float a, double b) { return damp::abs(static_cast<double>(a) - b) < 1e-6; };
    const auto             eig = mat::compute_eigenvalues(A);
    const auto             svd = mat::svd(A);
    const auto             values = mat::singular_values(A);
    const auto             ldlt = mat::ldlt(A);
    const auto             qr = mat::qr_decompose(A);
    const auto             full = mat::full_qr(A);
    const auto             kernel = mat::null_space(Matrix<1, 2>{{1.0, 0.0}});
    return eig.as<float>().success && near(eig.as<float>().values[0].real(), eig.values[0].real()) && svd.as<float>().success && near(svd.as<float>().singular_U(0, 0), svd.singular_U(0, 0))
        && values.as<float>().success && near(values.as<float>().singular_values[1], values.singular_values[1]) && near(ldlt->as<float>().d[0], ldlt->d[0]) && ldlt->as<float>().perm[1] == ldlt->perm[1]
        && near(qr.as<float>().R(0, 1), qr.R(0, 1)) && near(full.as<float>().Q(1, 0), full.Q(1, 0)) && kernel->as<float>().dim == 1;
}());
// A const U converts to its unqualified type, as the results a runtime of a const scalar reads.
static_assert(damp::is_same_v<decltype(design::FirResult<4, double>{}.as<const float>()), design::FirResult<4, float>>);
// A struct whose scalar is not T converts on its own scalar: a repetitive law on a complex signal.
static_assert(design::RepetitiveConfig<damp::complex<double>, 1>{.gain = 0.5, .q_side = {0.25}}.as<damp::complex<float>>().q_side[0] == 0.25f);

} // namespace

TEST_SUITE("detail::convert") {
    TEST_CASE("each member kind converts by its rule, double to float and float to double") {
        CHECK(converts_each<double, float>());
        CHECK(converts_each<float, double>());
    }

    TEST_CASE("a float result through double and back is unchanged") {
        const EveryMember<float> f = filled<float>();
        const EveryMember<float> back = f.as<double>().as<float>();
        CHECK(back.scalar == f.scalar);
        CHECK(back.gain == f.gain);
        CHECK(back.box.lower(1) == f.box.lower(1));
        CHECK(back.box.upper(1) == f.box.upper(1));
        CHECK(back.poles[2].imag() == f.poles[2].imag());
        CHECK(back.nested.Tf == f.nested.Tf);
        CHECK(back.sections[1].p == f.sections[1].p);
    }
}
