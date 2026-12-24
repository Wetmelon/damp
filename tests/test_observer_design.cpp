// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::observer: the filter design call, its gain spec positional (a noise, error poles or a gain
// given), with the filter designs' options, on the Kalman design's model and runtime.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/placed_filter.hpp" // IWYU pragma: keep (design::detail::place_filter_gain)
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/law.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

using Cplx = damp::complex<double>;

constexpr double kTs = 0.01;

/// A double integrator: position read, the input a force.
constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};

/// The same plant sampled at kTs.
constexpr auto kCartD = *discretize(kCart, kTs);

/// Two lags: a bias on the reading is observable here (on the double integrator it is one mode with the position).
constexpr StateSpace kLags{.A = Matrix{{-1.0, 0.5}, {0.0, -2.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};

/// A three-state, two-input, two-output plant.
constexpr StateSpace kTwoInput{
    .A = Matrix{{0.0, 1.0, 0.0}, {0.0, -0.5, 1.0}, {0.0, 0.0, -2.0}},
    .B = Matrix{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}},
    .C = Matrix{{1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}},
};

constexpr design::LQRCost<2, 1> kWeights{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = {0.1}};

/// Two designs of the same result type, cv aside.
template<typename A, typename B>
inline constexpr bool same_type = std::is_same_v<std::remove_cvref_t<A>, std::remove_cvref_t<B>>;

/// Every pole of @p want is an eigenvalue of @p A, to @p tol, each claimed once.
template<size_t N>
bool has_spectrum(const Matrix<N, N>& A, const std::array<Cplx, N>& want, double tol) {
    const auto ev = mat::compute_eigenvalues(A);
    if (!ev.success) {
        return false;
    }
    std::array<bool, N> claimed{};
    for (size_t i = 0; i < N; ++i) {
        size_t best = N;
        double best_d = 0.0;
        for (size_t j = 0; j < N; ++j) {
            const double d = (Cplx(ev.values[j]) - want[i]).abs();
            if (!claimed[j] && (best == N || d < best_d)) {
                best = j;
                best_d = d;
            }
        }
        if (best == N || !(best_d <= tol)) {
            return false;
        }
        claimed[best] = true;
    }
    return true;
}

/// ‖Π (A − pᵢ I)‖ relative to ‖A‖^N: zero when the poles are A's characteristic roots with their
/// multiplicities (Cayley–Hamilton), however defective; real or conjugate-paired poles.
template<size_t N>
double characteristic_residual(const Matrix<N, N>& A, const std::array<Cplx, N>& poles) {
    Matrix<N, N> re = Matrix<N, N>::identity(); // the real part of the running product
    Matrix<N, N> im{};                          // and its imaginary part
    for (size_t i = 0; i < N; ++i) {
        const Matrix<N, N> shifted = A - (Matrix<N, N>::identity() * poles[i].real());
        const Matrix<N, N> nre = (re * shifted) + (im * poles[i].imag());
        const Matrix<N, N> nim = (im * shifted) - (re * poles[i].imag());
        re = nre;
        im = nim;
    }
    const double scale = std::pow(1.0 + A.norm(), static_cast<double>(N));
    return (re.norm() + im.norm()) / scale;
}

/// The poles mapped to z = e^{s·Ts}.
template<size_t N>
std::array<Cplx, N> to_z(const std::array<Cplx, N>& s, double Ts) {
    std::array<Cplx, N> z{};
    for (size_t i = 0; i < N; ++i) {
        z[i] = design::detail::pole_s_to_z(s[i], Ts);
    }
    return z;
}

/// The error dynamics of the current-form filter a design runs: (I − M·C)·A on its model.
template<typename Filter>
auto error_dynamics(const Filter& kf) {
    constexpr size_t NXK = decltype(kf.sys.A)::rows();
    return Matrix<NXK, NXK>((Matrix<NXK, NXK>::identity() - (kf.M * kf.sys.C)) * kf.sys.A);
}

/// The poles in a function template: ObserverPoles deduces its count there as at namespace scope.
template<typename T>
constexpr auto observer_in_template(T wo) {
    return design::observer(kCart, kTs, design::ObserverPoles{-wo, -1.2 * wo, -1.4 * wo}, design::InputDisturbance{});
}

/// A constexpr placed filter on [x; d], deployed on its constants.
constexpr auto kObserved = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});

} // namespace

TEST_SUITE("design::observer: the placed filter") {
    TEST_CASE("it is state_feedback's placed filter, on the Kalman design's model, the placed kind in its type") {
        //! With a disturbance model: the filter of state_feedback with ObserverPoles, the same model and type.
        const auto res = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});
        REQUIRE(res.success);
        const auto law = design::state_feedback(kCart, kTs, design::Poles{-8.0, -12.0}, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});
        REQUIRE(law.success);
        static_assert(same_type<decltype(res), decltype(law.estimator)>);
        CHECK((res.M - law.estimator.M).norm() <= 1e-10 * law.estimator.M.norm()); // M reaches 250: the placement's rounding grows with it
        CHECK((res.L - law.estimator.L).norm() <= 1e-10 * law.estimator.L.norm());
        CHECK((res.sys.A - law.estimator.sys.A).norm() <= 1e-15 * res.sys.A.norm());
        CHECK((res.sys.C - law.estimator.sys.C).norm() <= 1e-15 * res.sys.C.norm());
        const auto kf = design::kalman(kCart, kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01}, design::InputDisturbance{.walk = 1.0});
        static_assert(same_type<decltype(res.sys), decltype(kf.sys)>);   // design::kalman's model
        static_assert(!decltype(res)::kKalman && decltype(kf)::kKalman); // the kinds apart
        CHECK((res.sys.A - kf.sys.A).norm() <= 1e-15 * res.sys.A.norm());
        CHECK((res.sys.G - kf.sys.G).norm() == 0.0);                                                                             // G = I, written
        static_assert(std::is_empty_v<decltype(res.P)> && std::is_empty_v<decltype(res.Q)> && std::is_empty_v<decltype(res.R)>); // no noise: no covariance
        static_assert(sizeof(res) < sizeof(kf));

        //! Without options: the placement on the ZOH model (place_filter_gain), its poles mapped to z.
        const auto plain = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0});
        const auto bare = design::detail::place_filter_gain(kCartD.A, kCartD.C, design::detail::PlacedPoles<2, double>{.poles = design::detail::poles_s_to_z(damp::array<Cplx, 2>{Cplx{-30.0, 0.0}, Cplx{-35.0, 0.0}}, kTs)});
        REQUIRE(plain.success);
        REQUIRE(bare.success);
        CHECK((plain.M - bare.M).norm() <= 1e-12 * bare.M.norm());
        CHECK((plain.L - bare.L).norm() <= 1e-12 * bare.L.norm());
        CHECK((plain.sys.A - kCartD.A).norm() <= 1e-15 * kCartD.A.norm());
        CHECK((plain.sys.B - kCartD.B).norm() <= 1e-15 * kCartD.B.norm());
        static_assert(same_type<decltype(plain.sys), decltype(design::kalman(kCart, kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01}).sys)>);

        //! A discrete plant: z-plane poles, the same placement on it.
        const auto discrete = design::observer(kCartD, design::ObserverPoles{0.6, 0.65});
        const auto discrete_bare = design::detail::place_filter_gain(kCartD.A, kCartD.C, design::detail::PlacedPoles<2, double>{.poles = {Cplx{0.6, 0.0}, Cplx{0.65, 0.0}}});
        REQUIRE(discrete.success);
        CHECK((discrete.M - discrete_bare.M).norm() <= 1e-12 * discrete_bare.M.norm());
        CHECK(discrete.sys.Ts == kTs);
    }

    TEST_CASE("the error poles are where they are placed: s-plane on the sampled form, z-plane on a discrete plant") {
        const auto res = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});
        REQUIRE(res.success);
        CHECK(has_spectrum(error_dynamics(res), to_z(std::array<Cplx, 3>{Cplx{-30.0, 0.0}, Cplx{-35.0, 0.0}, Cplx{-40.0, 0.0}}, kTs), 1e-10));
        CHECK((res.L - (res.sys.A * res.M)).norm() <= 1e-15 * res.L.norm() + 1e-15); // L = A·M

        //! A conjugate pair.
        const auto pair = design::observer(kCart, kTs, design::ObserverPoles{damp::complex{-30.0, 20.0}, damp::complex{-30.0, -20.0}});
        REQUIRE(pair.success);
        CHECK(has_spectrum(error_dynamics(pair), to_z(std::array<Cplx, 2>{Cplx{-30.0, 20.0}, Cplx{-30.0, -20.0}}, kTs), 1e-12));

        //! z-plane on a discrete plant, with a bias on the reading.
        const auto lags_d = *discretize(kLags, kTs);
        const auto biased = design::observer(lags_d, design::ObserverPoles{0.6, 0.65, 0.7}, design::OutputDisturbance{});
        REQUIRE(biased.success);
        CHECK(has_spectrum(error_dynamics(biased), {Cplx{0.6, 0.0}, Cplx{0.65, 0.0}, Cplx{0.7, 0.0}}, 1e-8)); // M reaches 475 on modes near z = 1: the placement's rounding

        //! Two readings: the multi-output placement.
        const auto two = design::observer(kTwoInput, kTs, design::ObserverPoles{-20.0, -25.0, -30.0});
        REQUIRE(two.success);
        CHECK(has_spectrum(error_dynamics(two), to_z(std::array<Cplx, 3>{Cplx{-20.0, 0.0}, Cplx{-25.0, 0.0}, Cplx{-30.0, 0.0}}, kTs), 1e-12));
    }

    TEST_CASE("ObserverPoles: the count and the scalar from the list, a list in another scalar converted") {
        const auto spelled = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});
        const auto single = design::observer(kCart, kTs, design::ObserverPoles{-30.0f, -35.0f, -40.0f}, design::InputDisturbance{});
        static_assert(same_type<decltype(spelled), decltype(single)>);    // the plant's scalar
        CHECK((spelled.M - single.M).norm() <= 1e-10 * spelled.M.norm()); // -35.0f and -40.0f are exact, so the same poles
        const auto discrete = design::observer(kCartD, design::ObserverPoles{0.6, 0.65});
        static_assert(same_type<decltype(discrete), design::ObserverResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double, design::kind::ObserverPoles>>);
        CHECK(discrete.success);

        //! In a function template, at compile time.
        constexpr double wo = 30.0;
        constexpr auto   in_template = observer_in_template(wo);
        static_assert(in_template.success);
        const auto at_run_time = design::observer(kCart, kTs, design::ObserverPoles{-wo, -1.2 * wo, -1.4 * wo}, design::InputDisturbance{});
        CHECK((in_template.M - at_run_time.M).norm() <= 1e-10 * at_run_time.M.norm());
    }

    TEST_CASE("delays: the delay states' error poles at 0, M with no rows on the input's") {
        const auto zp = to_z(std::array<Cplx, 2>{Cplx{-30.0, 0.0}, Cplx{-35.0, 0.0}}, kTs);
        //! An InputDelay: its delay states hold the inputs sent, which the readings do not correct.
        const auto in = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0}, design::InputDelay<2>{0.015});
        REQUIRE(in.success);
        CHECK(characteristic_residual(error_dynamics(in), {zp[0], zp[1], Cplx{}, Cplx{}}) <= 1e-12);
        CHECK(in.M(2, 0) == 0.0);
        CHECK(in.M(3, 0) == 0.0);
        const auto in_law = design::state_feedback(kCart, kTs, kWeights, design::ObserverPoles{-30.0, -35.0}, design::InputDelay<2>{0.015});
        static_assert(same_type<decltype(in), decltype(in_law.estimator)>);
        CHECK((in.M - in_law.estimator.M).norm() <= 1e-12 * in.M.norm());

        //! With an InputDisturbance d rides through the delay states: they take d's correction.
        const auto zd = to_z(std::array<Cplx, 3>{Cplx{-30.0, 0.0}, Cplx{-35.0, 0.0}, Cplx{-40.0, 0.0}}, kTs);
        const auto of = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{}, design::InputDelay<2>{0.015});
        REQUIRE(of.success);
        CHECK(characteristic_residual(error_dynamics(of), {zd[0], zd[1], zd[2], Cplx{}, Cplx{}}) <= 1e-12);
        CHECK(of.M(2, 0) == doctest::Approx(of.M(4, 0)).epsilon(1e-12));
        CHECK(of.M(3, 0) == doctest::Approx(of.M(4, 0)).epsilon(1e-12));

        //! A late reading: its delay state is placed at 0 with the rest, on design::kalman's model.
        const auto late = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0}, design::OutputDelay{0.005});
        REQUIRE(late.success);
        CHECK(characteristic_residual(error_dynamics(late), {zp[0], zp[1], Cplx{}}) <= 1e-12);
        const auto late_kf = design::kalman(kCart, kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01}, design::OutputDelay{0.005});
        static_assert(same_type<decltype(late.sys), decltype(late_kf.sys)>);
        CHECK((late.sys.A - late_kf.sys.A).norm() <= 1e-15 * late.sys.A.norm());

        //! A bias on a late reading: d reaches the reading as it was when it was taken, as design::kalman's model has it.
        const auto late_bias = design::observer(kLags, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::OutputDisturbance{}, design::OutputDelay{0.005});
        const auto late_bias_kf = design::kalman(kLags, kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01}, design::OutputDisturbance{.walk = 1.0}, design::OutputDelay{0.005});
        REQUIRE(late_bias.success);
        REQUIRE(late_bias_kf.success);
        static_assert(same_type<decltype(late_bias.sys), decltype(late_bias_kf.sys)>);
        CHECK((late_bias.sys.A - late_bias_kf.sys.A).norm() <= 1e-15 * late_bias.sys.A.norm());
        CHECK((late_bias.sys.C - late_bias_kf.sys.C).norm() <= 1e-15 * late_bias.sys.C.norm());
        const auto zb = to_z(std::array<Cplx, 3>{Cplx{-30.0, 0.0}, Cplx{-35.0, 0.0}, Cplx{-40.0, 0.0}}, kTs);
        CHECK(characteristic_residual(error_dynamics(late_bias), {zb[0], zb[1], zb[2], Cplx{}}) <= 1e-12);
        //! A law's placed filter is on the same model.
        const auto late_bias_law = design::state_feedback(kLags, kTs, kWeights, design::ObserverPoles{-30.0, -35.0, -40.0}, design::OutputDisturbance{}, design::OutputDelay{0.005});
        REQUIRE(late_bias_law.success);
        CHECK((late_bias_law.estimator.sys.A - late_bias_kf.sys.A).norm() <= 1e-15 * late_bias.sys.A.norm());
        CHECK((late_bias_law.estimator.M - late_bias.M).norm() <= 1e-12 * late_bias.M.norm());
    }

    TEST_CASE("a measured disturbance: known inputs after u, the gain the same, the estimate exact under it") {
        constexpr design::MeasuredDisturbance measured{Matrix{{0.0}, {1.0}}};
        const auto                            res = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0}, measured);
        const auto                            plain = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0});
        REQUIRE(res.success);
        static_assert(decltype(res.sys.B)::cols() == 2); // [u; d]
        CHECK((res.M - plain.M).norm() <= 1e-12 * plain.M.norm());
        const auto both = *discretize(StateSpace{.A = kCart.A, .B = Matrix{{0.0, 0.0}, {1.0, 1.0}}, .C = kCart.C}, kTs);
        CHECK((res.sys.B - both.B).norm() <= 1e-15);
        CHECK(res.sys.D(0, 1) == 0.0);
        const auto kf = design::kalman(kCart, kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01}, measured);
        static_assert(same_type<decltype(res.sys), decltype(kf.sys)>);
        CHECK((res.sys.B - kf.sys.B).norm() <= 1e-15);

        //! The observer predicts with [u; d], the d the plant held over the period: its error decays at the poles.
        FixedGainObserver obs{res};
        static_assert(std::is_same_v<decltype(obs), FixedGainObserver<ObserverShape{.nx = 2, .nu = 2, .ny = 1}, double>>);
        ColVec    x{0.2, -0.1};
        ColVec<2> held{};
        double    worst = 0.0;
        for (int k = 0; k < 300; ++k) {
            const auto xhat = obs.step(kCart.C * x, held);
            if (k >= 200) {
                worst = std::max(worst, (xhat - x).norm() / (1.0 + x.norm()));
            }
            const double t = static_cast<double>(k);
            const ColVec ud{std::sin(0.05 * t), 0.7 + (0.3 * std::cos(0.02 * t))};
            x = (both.A * x) + (both.B * ud);
            held = ud;
        }
        CHECK(worst <= 1e-9);
    }

    TEST_CASE("it deploys on FixedGainObserver and on Law<kRes, float>::Tunable of a constexpr design") {
        static_assert(kObserved.success);
        FixedGainObserver obs{kObserved};
        static_assert(std::is_same_v<decltype(obs), FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, double>>);
        static_assert(std::is_same_v<Law<kObserved, float>::Dense, FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, float>>);

        //! A load at the input the observer is not told of, the command taking most of it back so the state stays near 0.
        static constinit Law<kObserved, float>::Tunable law;
        FixedGainObserver                               held{kObserved.as<float>()};
        ColVec                                          x{0.0, 0.0};
        ColVec                                          x_read{0.0, 0.0};
        constexpr double                                load = 0.5;
        double                                          apart = 0.0;
        double                                          u_held = 0.0; // the input the plant held over the last period
        for (int k = 0; k < 400; ++k) {
            const ColVec y{static_cast<float>(x[0])};
            const ColVec uf{static_cast<float>(u_held)};
            static_cast<void>(obs.step(ColVec{x[0]}, ColVec{u_held}));
            const auto a = law.step(y, uf);
            const auto b = held.step(y, uf);
            apart = std::max(apart, static_cast<double>((a - b).norm()) / (1.0 + static_cast<double>(b.norm())));
            x_read = x;
            u_held = -load + (0.3 * std::sin(0.03 * static_cast<double>(k)));
            x = (kCartD.A * x) + (kCartD.B * ColVec{u_held + load});
        }
        CHECK(apart <= 1e-4); // the same arithmetic in float, the zeros of the constants skipped
        CHECK(obs.disturbance_estimate() == doctest::Approx(load).epsilon(1e-9));
        CHECK(obs.state_estimate()[0] == doctest::Approx(x_read[0]).epsilon(1e-9));
        CHECK(law.disturbance_estimate() == doctest::Approx(load).epsilon(1e-2)); // float: the reading's rounding over Ts²/2
    }

    TEST_CASE("refusals at run time: a pole that is not finite, an unobservable mode, a plant in the other domain") {
        //! Not finite: NaN, and −∞ in the s-plane, which z = e^{s·Ts} would map to a finite 0.
        for (const double bad : {runtime_nan(), -runtime_inf()}) {
            CHECK(design::observer(kCart, kTs, design::ObserverPoles{-30.0, bad}).status == design::DesignStatus::invalid_parameter);
            CHECK(design::observer(kCart, kTs, design::ObserverPoles{bad, -35.0, -40.0}, design::InputDisturbance{}).status == design::DesignStatus::invalid_parameter);
            CHECK(design::observer(kCartD, design::ObserverPoles{0.6, bad}).status == design::DesignStatus::invalid_parameter);
            CHECK(design::observer(kCart, kTs, design::ObserverPoles{bad, -35.0}, design::InputDelay{0.004}).status == design::DesignStatus::invalid_parameter);
        }
        //! A mode the reading does not see.
        constexpr StateSpace split{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        CHECK(design::observer(split, kTs, design::ObserverPoles{-30.0, -35.0}).status == design::DesignStatus::not_placeable);
        //! A bias on the double integrator's reading is one mode with the position.
        CHECK(design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::OutputDisturbance{}).status == design::DesignStatus::not_placeable);
        //! The discrete form takes a discrete plant, the sampled one a continuous plant and a usable Ts.
        CHECK(design::observer(kCart, design::ObserverPoles{0.6, 0.65}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::observer(kCartD, kTs, design::ObserverPoles{-30.0, -35.0}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::observer(kCart, 0.0, design::ObserverPoles{-30.0, -35.0}).status == design::DesignStatus::invalid_sample_time);
        //! A failed design deploys as an open-loop predictor, valid() false.
        const FixedGainObserver refused{design::observer(split, kTs, design::ObserverPoles{-30.0, -35.0})};
        CHECK_FALSE(refused.valid());

        //! At compile time (each one a static_assert):
        //!   design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0}, design::InputDisturbance{});        // observer_pole_count<3, 2>
        //!   design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0});      // observer_pole_count<2, 3>
        //!   design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0}, design::KalmanNoise{...});         // the gain spec is the argument, not an option
        //!   design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0}, design::ObserverPoles{...});       // the same
        //!   design::observer(kCart, kTs, design::ObserverGain{.M = Matrix<3, 1>{}});        // observer_gain_size: one row per state of the model
        //!   design::observer(kCart, kTs);                                                    // no gain spec
        //!   design::kalman(kCart, kTs, design::ObserverPoles{-30.0, -35.0});                 // kalman takes a KalmanNoise: poles are design::observer's
        //!   design::observer(kCartD, design::ObserverPoles{0.6, 0.65}, design::OutputDelay{0.005});                     // a delay is sampled with the plant
        //!   design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0}, design::IntegralAction{.Q = 1.0}); // an option of a type this design does not take
        //!   design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::CustomDisturbance{...}); // not on the plant's states and outputs
    }
}

namespace {

/// A double integrator with a noise input on the velocity: the process noise has one input, so a
/// KalmanNoise on it would take a plain list of two numbers too.
constexpr StateSpace kOneNoise{
    .A = Matrix{{0.0, 1.0}, {0.0, 0.0}},
    .B = Matrix{{0.0}, {1.0}},
    .C = Matrix{{1.0, 0.0}},
    .D = Matrix{{0.0}},
    .G = Matrix{{0.0}, {1.0}},
    .H = Matrix{{1.0}},
};

/// A first-order lag: one state, one reading.
constexpr StateSpace kLag{.A = Matrix{{-2.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}, .D = Matrix{{0.0}}};

constexpr auto kKalmanCart = design::observer(kCart, kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01});
constexpr auto kPlacedCart = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0});
constexpr auto kGivenCart = design::observer(kCart, kTs, design::ObserverGain{.M = kPlacedCart.M});

/// Two lists of poles are the same set, to @p tol, each claimed once.
template<size_t N, typename T>
bool same_poles(const damp::array<damp::complex<T>, N>& a, const damp::array<damp::complex<T>, N>& b, double tol) {
    std::array<bool, N> claimed{};
    for (size_t i = 0; i < N; ++i) {
        const Cplx want{static_cast<double>(b[i].real()), static_cast<double>(b[i].imag())};
        size_t     best = N;
        double     best_d = 0.0;
        for (size_t j = 0; j < N; ++j) {
            const double d = (Cplx{static_cast<double>(a[j].real()), static_cast<double>(a[j].imag())} - want).abs();
            if (!claimed[j] && (best == N || d < best_d)) {
                best = j;
                best_d = d;
            }
        }
        if (best == N || !(best_d <= tol)) {
            return false;
        }
        claimed[best] = true;
    }
    return true;
}

} // namespace

TEST_SUITE("design::observer: one call for every filter gain") {
    TEST_CASE("KalmanNoise is design::kalman's design; ObserverPoles the poles; ObserverGain a gain") {
        //! The noise: design::kalman's result, under either name (a constant and a run-time
        //! design to the rounding of the two evaluations).
        const auto kf = design::kalman(kCart, kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01});
        static_assert(same_type<decltype(kKalmanCart), decltype(kf)>);
        static_assert(same_type<decltype(kf), design::KalmanResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>>);
        static_assert(same_type<design::KalmanResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>, design::ObserverResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double, design::kind::KalmanNoise>>);
        CHECK((kKalmanCart.M - kf.M).norm() <= 1e-12 * kf.M.norm());
        CHECK((kKalmanCart.P - kf.P).norm() <= 1e-12 * kf.P.norm());
        const auto named = design::observer(kCart, kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01});
        CHECK((named.M - kf.M).norm() <= 1e-12 * kf.M.norm());
        const auto discrete = design::observer(kCartD, design::KalmanNoise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = 0.01});
        const auto discrete_kf = design::kalman(kCartD, design::KalmanNoise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = 0.01});
        CHECK((discrete.M - discrete_kf.M).norm() <= 1e-12 * discrete_kf.M.norm());

        //! The error poles of every kind: eig((I − M·C)·A), inside the unit circle.
        CHECK(kf.is_stable());
        CHECK(has_spectrum(error_dynamics(kf), {Cplx(kf.e[0]), Cplx(kf.e[1])}, 1e-12));
        CHECK(kPlacedCart.is_stable());
        CHECK(kGivenCart.is_stable());

        //! A plant whose process noise has one input: ObserverPoles places the filter, a KalmanNoise of one input designs it.
        const auto poles = design::observer(kOneNoise, kTs, design::ObserverPoles{-30.0, -35.0});
        const auto noise = design::observer(kOneNoise, kTs, design::KalmanNoise{.Q = 1.0, .R = 0.01});
        REQUIRE(poles.success);
        REQUIRE(noise.success);
        static_assert(!decltype(poles)::kKalman && decltype(noise)::kKalman);
        CHECK(has_spectrum(error_dynamics(poles), to_z(std::array<Cplx, 2>{Cplx{-30.0, 0.0}, Cplx{-35.0, 0.0}}, kTs), 1e-12));

        //! One state: ObserverPoles of one pole, or a KalmanNoise of scalars.
        const auto lag_pole = design::observer(kLag, kTs, design::ObserverPoles{-30.0});
        const auto lag_noise = design::observer(kLag, kTs, design::KalmanNoise{.Q = 1.0, .R = 0.01});
        REQUIRE(lag_pole.success);
        REQUIRE(lag_noise.success);
        CHECK(lag_pole.e[0].real() == doctest::Approx(std::exp(-30.0 * kTs)).epsilon(1e-12));
    }

    TEST_CASE("a given gain: checked on the filter's model, its error poles the result's, refused when not finite or not stable") {
        static_assert(kGivenCart.success);
        static_assert(same_type<decltype(kGivenCart), design::ObserverResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double, design::kind::ObserverGain>>);
        CHECK(kGivenCart.M == kPlacedCart.M);
        CHECK(within_ulps(kGivenCart.L, kGivenCart.sys.A * kGivenCart.M)); // constant-evaluated, and A·M at run time: to rounding
        CHECK(same_poles(kGivenCart.e, kPlacedCart.e, 1e-12));
        CHECK(has_spectrum(error_dynamics(kGivenCart), to_z(std::array<Cplx, 2>{Cplx{-30.0, 0.0}, Cplx{-35.0, 0.0}}, kTs), 1e-12));

        //! On a model with delay states and a disturbance: one row per state of it, every state's poles checked.
        const auto placed = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{}, design::InputDelay<2>{0.015});
        const auto given = design::observer(kCart, kTs, design::ObserverGain{.M = placed.M}, design::InputDisturbance{}, design::InputDelay<2>{0.015});
        REQUIRE(given.success);
        static_assert(same_type<decltype(given.sys), decltype(placed.sys)>);
        const auto zd = to_z(std::array<Cplx, 3>{Cplx{-30.0, 0.0}, Cplx{-35.0, 0.0}, Cplx{-40.0, 0.0}}, kTs);
        CHECK(characteristic_residual(error_dynamics(given), {zd[0], zd[1], zd[2], Cplx{}, Cplx{}}) <= 1e-12);
        CHECK(same_poles(given.e, placed.e, 1e-6)); // two poles at 0, an eigensolver's rounding on the defective block

        //! A gain in another scalar converts; the discrete form takes one too.
        const auto single = design::observer(kCart, kTs, design::ObserverGain{.M = kPlacedCart.M.as<float>()});
        static_assert(same_type<decltype(single), decltype(kGivenCart)>);
        REQUIRE(single.success);
        const auto discrete = design::observer(kCartD, design::ObserverGain{.M = kPlacedCart.M});
        CHECK(discrete.success);

        //! Refused: an entry that is not finite; error dynamics that are not Schur stable (no
        //! correction leaves the double integrator's poles at z = 1); a gain that makes them grow.
        for (const double bad : {runtime_nan(), -runtime_inf()}) {
            auto M = kPlacedCart.M;
            M(1, 0) = bad;
            CHECK(design::observer(kCart, kTs, design::ObserverGain{.M = M}).status == design::DesignStatus::invalid_parameter);
        }
        const auto none = design::observer(kCart, kTs, design::ObserverGain{.M = Matrix<2, 1>{}});
        CHECK(none.status == design::DesignStatus::not_stabilizable);
        CHECK_FALSE(none.is_stable());
        CHECK(design::observer(kCart, kTs, design::ObserverGain{.M = Matrix{{2.5}, {0.0}}}).status == design::DesignStatus::not_stabilizable);
        CHECK(design::observer(kCartD, kTs, design::ObserverGain{.M = kPlacedCart.M}).status == design::DesignStatus::invalid_sample_time);
    }

    TEST_CASE("a law's filter takes an ObserverGain as it takes ObserverPoles: design::state_feedback and design::mpc") {
        const auto placed = design::state_feedback(kCart, kTs, kWeights, design::ObserverPoles{-30.0, -35.0});
        const auto given = design::state_feedback(kCart, kTs, kWeights, design::ObserverGain{.M = kPlacedCart.M});
        REQUIRE(given.success);
        static_assert(same_type<decltype(given.estimator), decltype(kGivenCart)>);
        CHECK((given.K - placed.K).norm() <= 1e-12 * placed.K.norm());
        CHECK(given.estimator.M == kPlacedCart.M);
        LQG lqg{given};
        CHECK(lqg.valid());
        CHECK(lqg.estimator.gains() == kPlacedCart.M);

        //! With a disturbance model: LQG on the given gain.
        const auto of_placed = design::observer(kCart, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});
        const auto of = design::state_feedback(kCart, kTs, kWeights, design::ObserverGain{.M = of_placed.M}, design::InputDisturbance{});
        REQUIRE(of.success);
        LQG lqg_dist{of};
        CHECK(lqg_dist.valid());

        //! An MPC's filter.
        const auto mpc = design::mpc<10, 2>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = 1.0}, design::ObserverGain{.M = kPlacedCart.M});
        REQUIRE(mpc.success);
        CHECK(mpc.estimator.M == kPlacedCart.M);
        MPC law{mpc};
        CHECK(law.valid());

        //! The target takes the same pack and ignores the filter spec, whatever its kind.
        const auto target = design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{}, design::ObserverGain{.M = kPlacedCart.M});
        const auto target_poles = design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{}, design::ObserverPoles{-30.0, -35.0});
        const auto target_alone = design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{});
        CHECK(target.success);
        CHECK((target.target_y_ref - target_alone.target_y_ref).norm() <= 1e-12 * target_alone.target_y_ref.norm());
        CHECK((target_poles.target_y_ref - target_alone.target_y_ref).norm() <= 1e-12 * target_alone.target_y_ref.norm());

        //! An unstable gain refuses the law, as a refused filter does.
        CHECK(design::state_feedback(kCart, kTs, kWeights, design::ObserverGain{.M = Matrix<2, 1>{}}).status == design::DesignStatus::not_stabilizable);
    }

    TEST_CASE("the kind is in the type: the noise and P only for a Kalman gain, Law::Recursive only on it") {
        //! The noise slots of a placed or given gain are empty, no storage.
        static_assert(std::is_empty_v<decltype(kPlacedCart.Q)> && std::is_empty_v<decltype(kGivenCart.P)>);
        static_assert(sizeof(kPlacedCart) < sizeof(kKalmanCart));
        static_assert(sizeof(kPlacedCart) == sizeof(kGivenCart));
        //! The recursive filter of a Kalman design, on its constants; for the others a name that does
        //! not compile where it is used, and says why (detail::NoRecursiveFilter).
        static_assert(std::is_same_v<Law<kKalmanCart, float>::Recursive, KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float, damp::detail::ConstantKalman<damp::detail::law_named<kKalmanCart, float>(), float>>>);
        static_assert(std::is_same_v<Law<kPlacedCart, float>::Recursive, damp::detail::NoRecursiveFilter<damp::detail::law_named<kPlacedCart, float>()>>);
        static_assert(std::is_same_v<Law<kGivenCart, float>::Recursive, damp::detail::NoRecursiveFilter<damp::detail::law_named<kGivenCart, float>()>>);
        //! The same three spellings for every kind, the same estimate.
        Law<kGivenCart, double>::Tunable  law;
        Law<kGivenCart, double>           folded;
        Law<kGivenCart, double>::Dense    dense{kGivenCart};
        Law<kPlacedCart, double>::Tunable placed;
        double                            worst = 0.0;
        for (int k = 0; k < 500; ++k) {
            const ColVec<1> u{std::sin(0.01 * k)};
            const ColVec<1> y{0.3 * std::cos(0.02 * k)};
            const auto      a = law.step(y, u);
            const auto      b = folded.step(y, u);
            const auto      c = dense.step(y, u);
            const auto      d = placed.step(y, u);
            worst = std::max({worst, (a - c).norm(), (b - c).norm(), (d - c).norm()});
        }
        CHECK(worst <= 1e-10);
    }
}

namespace {

constexpr double kTick = 1e-3; ///< [s] The control tick: predict() runs every tick
constexpr int    kEvery = 8;   ///< An encoder reading every 8 ticks

/// The axis: θ, ω under a force u and a load the observer estimates (an InputDisturbance).
constexpr StateSpace kAxis{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}, .D = Matrix{{0.0}}};

/// The gain for a reading every kEvery ticks: the error poles placed for that interval.
constexpr auto kAtReading = design::observer(kAxis, kEvery* kTick, design::ObserverPoles{-40.0, -45.0, -50.0}, design::InputDisturbance{});

/// That gain on the tick's model: predict() carries θ̂, ω̂ and d̂ one tick, update() corrects them at a reading.
constexpr auto kEncoder = design::observer(kAxis, kTick, design::ObserverGain{.M = kAtReading.M}, design::InputDisturbance{});

/// The steady-state Kalman design at the tick: its recursive filter takes readings at any interval.
constexpr auto kEncoderKalman = design::observer(kAxis, kTick, design::KalmanNoise{.Q = Matrix{{0.0, 0.0}, {0.0, 1.0}}, .R = 1e-8}, design::InputDisturbance{.walk = 10.0});

/// A force that keeps the axis moving: a 3 Hz sine, less most of the load.
double force_at(int k) {
    return (2.0 * std::sin(2.0 * 3.14159265358979323846 * 3.0 * k * kTick)) - 0.5;
}

} // namespace

TEST_SUITE("design::observer: an encoder read at a fraction of the tick rate") {
    TEST_CASE("the error at each reading contracts at the poles placed for the reading interval") {
        static_assert(kAtReading.success && kEncoder.success);
        //! Between readings the model runs kEvery ticks: A_tick^N = A_reading, so the error from
        //! reading to reading is (I − M·C)·A_tick^N, the placed poles.
        Matrix<3, 3> AN = Matrix<3, 3>::identity();
        for (int i = 0; i < kEvery; ++i) {
            AN = AN * kEncoder.sys.A;
        }
        const Matrix<3, 3> per_reading = (Matrix<3, 3>::identity() - (kEncoder.M * kEncoder.sys.C)) * AN;
        CHECK(has_spectrum(per_reading, to_z(std::array<Cplx, 3>{Cplx{-40.0, 0.0}, Cplx{-45.0, 0.0}, Cplx{-50.0, 0.0}}, kEvery * kTick), 1e-9));
    }

    TEST_CASE_TEMPLATE("predict() every tick, update() per reading: θ̂ moves with ω̂ between readings, no jump at one", T, float, double) {
        static constinit typename Law<kEncoder, T>::Tunable encoder;
        using C1 = ColVec<1, T>;
        //! The truth: the same double integrator, under a load the observer is not told of.
        constexpr double load = 0.5;
        ColVec<2>        x{0.3, -1.0};
        const auto       axis = *discretize(kAxis, kTick);
        double           worst_tick = 0.0; // |θ̂ − θ| at every tick, readings or not, once settled
        double           worst_jump = 0.0; // the correction to θ̂ at a reading
        double           stale = 0.0;      // what a θ held from the last reading is off by before the next
        double           held = x[0];
        for (int k = 0; k < 6000; ++k) {
            if (k % kEvery == 0) {
                const T before = encoder.state_estimate()[0];
                encoder.update(C1{static_cast<T>(x[0])});
                REQUIRE(encoder.last_status() == UpdateStatus::ok);
                held = x[0];
                if (k >= 3000) {
                    worst_jump = std::max(worst_jump, std::abs(static_cast<double>(encoder.state_estimate()[0] - before)));
                }
            }
            if (k >= 3000) {
                worst_tick = std::max(worst_tick, std::abs(static_cast<double>(encoder.state_estimate()[0]) - x[0]));
                stale = std::max(stale, std::abs(held - x[0]));
            }
            encoder.predict(C1{static_cast<T>(force_at(k))});
            x = (axis.A * x) + (axis.B * ColVec<1>{force_at(k) + load});
        }
        //! θ̂ follows θ at every tick to the scalar's rounding, and a reading's correction is as
        //! small, where a θ held from the last reading is off by ω over up to 7 ticks.
        const double rounding = std::is_same_v<T, float> ? 1e-4 : 1e-9;
        CHECK(worst_tick <= rounding);
        CHECK(worst_jump <= rounding);
        CHECK(stale > 1e-3);
        CHECK(static_cast<double>(encoder.disturbance_estimate()) == doctest::Approx(load).epsilon(std::is_same_v<T, float> ? 1e-2 : 1e-6));
    }

    TEST_CASE("readings at no fixed interval: the recursive Kalman filter sizes each gain from the time since the last") {
        static_assert(kEncoderKalman.success);
        Law<kEncoderKalman, double>::Recursive filter;
        constexpr double                       load = 0.5;
        ColVec<2>                              x{0.3, -1.0};
        const auto                             axis = *discretize(kAxis, kTick);
        int                                    next = 0;
        double                                 grown = 0.0;
        double                                 worst = 0.0;
        for (int k = 0; k < 6000; ++k) {
            if (k == next) {
                grown = std::max(grown, filter.covariance()(0, 0));
                filter.update(ColVec<1>{x[0]});
                REQUIRE(filter.last_status() == UpdateStatus::ok);
                next = k + 3 + ((k * 7) % 11); // 3 to 13 ticks apart
            }
            if (k >= 3000) {
                worst = std::max(worst, std::abs(filter.state()[0] - x[0]));
            }
            filter.predict(ColVec<1>{force_at(k)});
            x = (axis.A * x) + (axis.B * ColVec<1>{force_at(k) + load});
        }
        CHECK(grown > 0.0);   // P grew over the predict-only ticks
        CHECK(worst <= 1e-6); // θ̂ follows θ between readings at any interval

        //! The filter on [x; d] reads them apart, as FixedGainObserver does: the plant's estimate, then d̂.
        static_assert(std::is_same_v<decltype(KalmanFilter{kEncoderKalman}), KalmanFilter<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, double>>);
        static_assert(std::is_same_v<decltype(filter.state_estimate()), ColVec<2>> && std::is_same_v<decltype(filter.disturbance_estimate()), double>);
        CHECK(filter.state_estimate()[1] == filter.state()[1]);
        CHECK(filter.disturbance_estimate() == filter.state()[2]);
        CHECK(filter.disturbance_estimate() == doctest::Approx(load).epsilon(1e-6));
        static_assert(std::is_same_v<decltype(KalmanFilter{kKalmanCart}.disturbance_estimate()), ColVec<0>>); // no disturbance model: no entries
    }
}
