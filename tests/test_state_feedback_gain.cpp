// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::state_feedback with Gain{.K} in the weights' slot: the gain given, checked on the law's
// model, with every option, on the LQ runtimes.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/complex.hpp"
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

constexpr double kTs = 0.01;

/// A double integrator: position read, the input a force.
constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};

/// The same plant sampled at kTs.
constexpr auto kCartD = *discretize(kCart, kTs);

/// A three-state, two-input plant: two rows of K, and two delay states per period of delay.
constexpr StateSpace kTwoInput{
    .A = Matrix{{0.0, 1.0, 0.0}, {0.0, -0.5, 1.0}, {0.0, 0.0, -2.0}},
    .B = Matrix{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}},
    .C = Matrix{{1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}},
};

constexpr design::LQRCost<2, 1>  kWeights{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = {0.1}};
constexpr design::KalmanNoise    kNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01};
constexpr design::ActuatorLimits kLimits{.lower = {-2.0}, .upper = {2.0}};

/// A constexpr LQ design and the same law, its gain given.
constexpr auto kLq = design::state_feedback(kCartD, kWeights);
constexpr auto kGiven = design::state_feedback(kCartD, design::Gain{.K = kLq.K});

/// Two designs of the same result type, cv aside.
template<typename A, typename B>
inline constexpr bool same_type = std::is_same_v<std::remove_cvref_t<A>, std::remove_cvref_t<B>>;

/// Two lists of poles are the same set, to @p tol, each claimed once.
template<size_t N, typename T>
bool same_poles(const damp::array<damp::complex<T>, N>& a, const damp::array<damp::complex<T>, N>& b, double tol) {
    std::array<bool, N> claimed{};
    for (size_t i = 0; i < N; ++i) {
        size_t best = N;
        double best_d = 0.0;
        for (size_t j = 0; j < N; ++j) {
            const double dr = static_cast<double>(a[j].real()) - static_cast<double>(b[i].real());
            const double di = static_cast<double>(a[j].imag()) - static_cast<double>(b[i].imag());
            const double d = std::hypot(dr, di);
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

/// How far apart two commands are, in units of the rounding of the larger: ε·max(1, |a|, |b|).
template<typename T>
double ulps_apart(T a, T b) {
    const T scale = std::max({T{1}, std::abs(a), std::abs(b)});
    return static_cast<double>(std::abs(a - b) / (std::numeric_limits<T>::epsilon() * scale));
}

/**
 * The widest gap, in ulps, between the commands of two laws run side by side on the discrete
 * @p plant from the state @p s: each tick reads the plant as @p tick says, and the plant takes the
 * first law's command.
 */
template<typename LawA, typename LawB, size_t NS, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Tick>
double widest_gap(LawA& a, LawB& b, const StateSpace<NS, NU, NY, T, NW, NV>& plant, ColVec<NS, T> s, Tick tick, int ticks) {
    double widest = 0.0;
    for (int k = 0; k < ticks; ++k) {
        const ColVec<NU, T> ua = tick(a, s, k);
        const ColVec<NU, T> ub = tick(b, s, k);
        for (size_t i = 0; i < NU; ++i) {
            widest = std::max(widest, ulps_apart(ua(i), ub(i)));
        }
        s = (plant.A * s) + (plant.B * ua);
    }
    return widest;
}

/// The reference the runs follow: a step past what the limits reach, then a step back.
template<typename T>
T reference(int k) {
    return (k < 300) ? T{1} : static_cast<T>(-0.5);
}

/// A law on the measured state of the cart, its first two states (the rest the plant's delay states).
constexpr auto kRegulate = [](auto& law, const auto& s, int) { return law.step(ColVec{s(0), s(1)}); };

/// A law on the cart's state holding r.
constexpr auto kTrackState = [](auto& law, const auto& s, int k) {
    using T = std::remove_cvref_t<decltype(s(0))>;
    return law.step(ColVec{reference<T>(k)}, ColVec{s(0), s(1)});
};

/// A law on the cart's position reading holding r.
constexpr auto kTrackReading = [](auto& law, const auto& s, int k) {
    using T = std::remove_cvref_t<decltype(s(0))>;
    return law.step(ColVec{reference<T>(k)}, ColVec{s(0)});
};

} // namespace

TEST_SUITE("State feedback given: Gain{.K}") {
    TEST_CASE("Gain deduces its size and scalar from K: a Matrix literal, a matrix of another scalar, a scalar for one by one") {
        static_assert(std::is_same_v<decltype(design::Gain{.K = Matrix{{1.0, 2.0}}}), design::Gain<1, 2, double>>);
        static_assert(std::is_same_v<decltype(design::Gain{.K = Matrix{{1.0f, 2.0f}, {3.0f, 4.0f}}}), design::Gain<2, 2, float>>);
        static_assert(std::is_same_v<decltype(design::Gain{.K = 2.0}), design::Gain<1, 1, double>>);
        static_assert(design::GainSpec<design::Gain<1, 2>>);
        //! K in float on a double plant: the double design's type.
        const auto single = design::state_feedback(kCartD, design::Gain{.K = kLq.K.as<float>()});
        static_assert(same_type<decltype(single), decltype(kLq)>);
        CHECK(single.success);
        //! One state: a scalar gain.
        constexpr StateSpace lag{.A = Matrix{{0.9}}, .B = Matrix{{0.1}}, .C = Matrix{{1.0}}, .Ts = kTs};
        const auto           scalar = design::state_feedback(lag, design::Gain{.K = 2.0});
        REQUIRE(scalar.success);
        CHECK(scalar.e[0].real() == doctest::Approx(0.7).epsilon(1e-14));
    }

    TEST_CASE("a Gain of an LQ design's K rebuilds its law: the same type, K, closed-loop poles and commands, in double and float") {
        static_assert(kGiven.success);
        static_assert(same_type<decltype(kGiven), decltype(kLq)>);
        CHECK(kGiven.K == kLq.K);
        CHECK(kGiven.S.norm() == 0.0); // no Riccati equation
        CHECK(kGiven.Ts == kLq.Ts);
        CHECK(same_poles(kGiven.e, kLq.e, 1e-12));
        CHECK(kGiven.is_stable());

        //! The sampled form with limits: the same law, clamped the same way.
        const auto lq = design::state_feedback(kCart, kTs, kWeights, kLimits);
        const auto given = design::state_feedback(kCart, kTs, design::Gain{.K = lq.K}, kLimits);
        REQUIRE(given.success);
        static_assert(same_type<decltype(given), decltype(lq)>);
        CHECK(given.limits.actuator.upper(0) == 2.0);
        LQR a{lq};
        LQR b{given};
        CHECK(widest_gap(a, b, kCartD, ColVec{1.5, 0.0}, kRegulate, 600) <= 4.0);
        LQR af{lq.as<float>()};
        LQR bf{given.as<float>()};
        CHECK(widest_gap(af, bf, kCartD.as<float>(), ColVec{1.5f, 0.0f}, kRegulate, 600) <= 4.0);

        //! Designed in float: the plant, the LQ gain and the given one.
        const auto                             cart_f = kCart.as<float>();
        const design::LQRCost<2, 1, float>     w_f{.Q = kWeights.Q.as<float>(), .R = kWeights.R.as<float>()};
        const design::ActuatorLimits<1, float> limits_f{.lower = {-2.0f}, .upper = {2.0f}};
        const auto                             lq_f = design::state_feedback(cart_f, 0.01f, w_f, limits_f);
        const auto                             given_f = design::state_feedback(cart_f, 0.01f, design::Gain{.K = lq_f.K}, limits_f);
        REQUIRE(lq_f.success);
        REQUIRE(given_f.success);
        CHECK(same_poles(given_f.e, lq_f.e, 1e-5));
        LQR a_f{lq_f};
        LQR b_f{given_f};
        CHECK(widest_gap(a_f, b_f, discretize(cart_f, 0.01f).value(), ColVec{1.5f, 0.0f}, kRegulate, 600) <= 4.0);

        //! A constexpr design deploys on constants as the LQ one does.
        static constinit Law<kGiven, float>::Tunable law;
        static constinit Law<kLq, float>::Tunable    ref;
        CHECK(widest_gap(law, ref, kCartD.as<float>(), ColVec{0.3f, -0.1f}, kRegulate, 200) <= 4.0);
    }

    TEST_CASE("with an IntegralAction K covers the integrators, its last columns, and the anti-windup map is formed from it") {
        const design::IntegralAction integral{.Q = 80.0};
        const design::AntiWindup     unwind{.tracking_time = 0.05};
        const auto                   lq = design::state_feedback(kCart, kTs, kWeights, integral, unwind, kLimits);
        const auto                   given = design::state_feedback(kCart, kTs, design::Gain{.K = lq.K}, integral, unwind, kLimits);
        REQUIRE(lq.success);
        REQUIRE(given.success);
        static_assert(same_type<decltype(given), decltype(lq)>);
        static_assert(decltype(given.K)::cols() == 3); // [x; ξ]
        CHECK(given.integral_gain() == lq.integral_gain());
        CHECK((given.integral.unwind - lq.integral.unwind).norm() <= 4.0 * std::numeric_limits<double>::epsilon() * lq.integral.unwind.norm());
        CHECK(given.tracking_time == lq.tracking_time);
        CHECK(same_poles(given.e, lq.e, 1e-12));

        //! r steps past what the limits reach, so the integrator meets the clamp and unwinds.
        LQI a{lq};
        LQI b{given};
        CHECK(widest_gap(a, b, kCartD, ColVec{0.0, 0.0}, kTrackState, 600) <= 64.0); // the anti-windup map formed twice: to its rounding, which the integrator carries
        LQI af{lq.as<float>()};
        LQI bf{given.as<float>()};
        CHECK(widest_gap(af, bf, kCartD.as<float>(), ColVec{0.0f, 0.0f}, kTrackState, 600) <= 64.0);
    }

    TEST_CASE("with a filter: the gain given, the filter designed from the options: LQG, LQGI and LQG with a disturbance model") {
        //! LQG holding the position at r through the target.
        const auto lqg = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}}, kLimits);
        const auto given = design::state_feedback(kCart, kTs, design::Gain{.K = lqg.K}, kNoise, design::TrackedOutputs{{0}}, kLimits);
        REQUIRE(given.success);
        static_assert(same_type<decltype(given), decltype(lqg)>);
        CHECK(within_ulps(given.estimator.M, lqg.estimator.M, 64.0)); // two instantiations of one filter design: to rounding
        CHECK(within_ulps(given.target.target_y_ref, lqg.target.target_y_ref, 64.0));
        LQG a{lqg};
        LQG b{given};
        CHECK(widest_gap(a, b, kCartD, ColVec{0.2, 0.0}, kTrackReading, 600) <= 64.0); // the filter designed twice: to its rounding, which the loop carries
        LQG af{lqg.as<float>()};
        LQG bf{given.as<float>()};
        CHECK(widest_gap(af, bf, kCartD.as<float>(), ColVec{0.2f, 0.0f}, kTrackReading, 600) <= 64.0);

        //! LQGI: K on [x; ξ], the filter's estimate of x.
        const design::IntegralAction integral{.Q = 80.0};
        const auto                   lqgi = design::state_feedback(kCart, kTs, kWeights, kNoise, integral, kLimits);
        const auto                   given_i = design::state_feedback(kCart, kTs, design::Gain{.K = lqgi.K}, kNoise, integral, kLimits);
        REQUIRE(given_i.success);
        static_assert(same_type<decltype(given_i), decltype(lqgi)>);
        LQGI ai{lqgi};
        LQGI bi{given_i};
        CHECK(widest_gap(ai, bi, kCartD, ColVec{0.0, 0.0}, kTrackReading, 600) <= 64.0); // 16 at x86-64-v3
        LQGI ai_f{lqgi.as<float>()};
        LQGI bi_f{given_i.as<float>()};
        CHECK(widest_gap(ai_f, bi_f, kCartD.as<float>(), ColVec{0.0f, 0.0f}, kTrackReading, 600) <= 64.0);

        //! LQG with a disturbance model: K on x alone, the disturbance's states none; the target cancels d̂.
        const design::KalmanNoise of_noise{.Q = Matrix<2, 2>::identity(), .R = 0.01};
        const auto                lqg_dist = design::state_feedback(kCart, kTs, kWeights, of_noise, design::InputDisturbance{.walk = 1.0});
        const auto                given_of = design::state_feedback(kCart, kTs, design::Gain{.K = lqg_dist.K}, of_noise, design::InputDisturbance{.walk = 1.0});
        REQUIRE(given_of.success);
        static_assert(same_type<decltype(given_of), decltype(lqg_dist)>);
        static_assert(decltype(given_of.K)::cols() == 2);
        LQG ao{lqg_dist};
        LQG bo{given_of};
        CHECK(widest_gap(ao, bo, kCartD, ColVec{0.0, 0.0}, kTrackReading, 600) <= 64.0);
    }

    TEST_CASE("with an InputDelay K covers the delay states, between the plant's and the integrators' columns") {
        //! An LQI on a plant whose input arrives 1.5 periods late: K on [x; v(k−1); v(k−2); ξ].
        const design::IntegralAction integral{.Q = 1.0};
        const auto                   lqi = design::state_feedback(kCart, kTs, kWeights, integral, design::InputDelay<2>{0.015}, kLimits);
        const auto                   given = design::state_feedback(kCart, kTs, design::Gain{.K = lqi.K}, integral, design::InputDelay<2>{0.015}, kLimits);
        REQUIRE(lqi.success);
        REQUIRE(given.success);
        static_assert(same_type<decltype(given), decltype(lqi)>);
        static_assert(decltype(given.K)::cols() == 5);
        CHECK(given.delay_gain() == lqi.delay_gain());
        CHECK(same_poles(given.e, lqi.e, 1e-10));
        //! The plant is the delayed model; the law reads its first two states and holds the rest itself.
        const auto delayed = discretize(kCart, kTs, design::InputDelay<2>{0.015}).value();
        LQI        a{lqi};
        LQI        b{given};
        CHECK(widest_gap(a, b, delayed, ColVec<4>{}, kTrackState, 600) <= 64.0);
        LQI af{lqi.as<float>()};
        LQI bf{given.as<float>()};
        CHECK(widest_gap(af, bf, delayed.as<float>(), ColVec<4, float>{}, kTrackState, 600) <= 64.0);

        //! Two inputs, one period of delay: two rows, three plant columns, then two delay states.
        const design::LQRCost<3, 2> w2{.Q = Matrix<3, 3>::identity(), .R = Matrix<2, 2>::identity()};
        const auto                  two = design::state_feedback(kTwoInput, kTs, w2, design::InputDelay{0.004});
        const auto                  two_given = design::state_feedback(kTwoInput, kTs, design::Gain{.K = two.K}, design::InputDelay{0.004});
        REQUIRE(two_given.success);
        static_assert(same_type<decltype(two_given), decltype(two)>);
        static_assert(decltype(two_given.K)::rows() == 2 && decltype(two_given.K)::cols() == 5);
        CHECK(same_poles(two_given.e, two.e, 1e-10));

        //! A late reading: the filter carries its delay state, the gain reads none of it.
        const auto late = design::state_feedback(kCart, kTs, kWeights, kNoise, design::OutputDelay{0.005});
        const auto late_given = design::state_feedback(kCart, kTs, design::Gain{.K = late.K}, kNoise, design::OutputDelay{0.005});
        REQUIRE(late_given.success);
        static_assert(same_type<decltype(late_given), decltype(late)>);
        static_assert(decltype(late_given.K)::cols() == 2);
        CHECK(within_ulps(late_given.estimator.M, late.estimator.M, 64.0)); // two instantiations of one filter design: to rounding
    }

    TEST_CASE("the gain is checked on the law's model: an unstable loop is refused with not_stabilizable, a non-finite K with invalid_parameter") {
        //! A gain that pushes the cart away, and none at all (both poles at z = 1, on the circle).
        const auto away = design::state_feedback(kCartD, design::Gain{.K = Matrix{{-1.0, 0.0}}});
        CHECK(away.status == design::DesignStatus::not_stabilizable);
        CHECK_FALSE(away.success);
        CHECK_FALSE(away.is_stable());
        CHECK(design::state_feedback(kCart, kTs, design::Gain{.K = Matrix<1, 2>{}}).status == design::DesignStatus::not_stabilizable);

        //! The integrators are in the loop: the LQR's gain with no action on ξ leaves it at z = 1.
        const auto lqr = design::state_feedback(kCart, kTs, kWeights);
        const auto lqi_unacted = design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{lqr.K(0, 0), lqr.K(0, 1), 0.0}}}, design::IntegralAction{.Q = 1.0});
        CHECK(lqi_unacted.status == design::DesignStatus::not_stabilizable);

        //! The delay states are in the loop: a gain fast enough for the plant without the delay, with
        //! no action on the commands still on their way, is unstable with it.
        const auto fast = design::detail::place(kCart, {-150.0, -160.0}, kTs);
        REQUIRE(fast.success);
        CHECK(design::state_feedback(kCart, kTs, design::Gain{.K = fast.K}).success);
        const Matrix<1, 4> blind{{fast.K(0, 0), fast.K(0, 1), 0.0, 0.0}};
        CHECK(design::state_feedback(kCart, kTs, design::Gain{.K = blind}, design::InputDelay<2>{0.015}).status == design::DesignStatus::not_stabilizable);

        //! Not finite: NaN and ±∞, from their bits at run time.
        for (const double bad : {runtime_nan(), runtime_inf(), -runtime_inf()}) {
            Matrix<1, 2> K = kLq.K;
            K(0, 1) = bad;
            CHECK(design::state_feedback(kCartD, design::Gain{.K = K}).status == design::DesignStatus::invalid_parameter);
            CHECK(design::state_feedback(kCart, kTs, design::Gain{.K = K}, kNoise).status == design::DesignStatus::invalid_parameter);
            CHECK(design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{K(0, 0), K(0, 1), 1.0}}}, design::IntegralAction{.Q = 1.0}).status == design::DesignStatus::invalid_parameter);
        }
        const float nan_f = runtime_nan<float>();
        CHECK(design::state_feedback(kCartD.as<float>(), design::Gain{.K = Matrix{{nan_f, 1.0f}}}).status == design::DesignStatus::invalid_parameter);

        //! A continuous plant without Ts: the continuous gain, checked Hurwitz, its poles in the s-plane.
        const auto hurwitz = design::state_feedback(kCart, design::Gain{.K = Matrix{{4.0, 4.0}}});
        REQUIRE(hurwitz.success);
        CHECK(hurwitz.Ts == 0.0);
        CHECK(same_poles(hurwitz.e, damp::array<damp::complex<double>, 2>{damp::complex<double>{-2.0, 0.0}, damp::complex<double>{-2.0, 0.0}}, 1e-6)); // s² + 4s + 4
        CHECK(design::state_feedback(kCart, design::Gain{.K = Matrix{{-4.0, 4.0}}}).status == design::DesignStatus::not_stabilizable);

        //! The plant's own refusals come first, as for the other weights.
        CHECK(design::state_feedback(kCart, 0.0, design::Gain{.K = kLq.K}).status == design::DesignStatus::invalid_sample_time);

        //! At compile time (each one a static_assert):
        //!   design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{1.0}}});                                     // controller_gain_size<1, 2, 1, 1>
        //!   design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{1.0, 2.0}}}, design::IntegralAction{.Q = 1.0}); // controller_gain_size<1, 3, 1, 2>
        //!   design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{1.0, 2.0}}}, design::InputDelay<2>{0.015});          // controller_gain_size<1, 4, 1, 2>
        //!   design::state_feedback(kCart, kTs, kWeights, design::Gain{.K = Matrix{{1.0, 2.0}}});                      // the weights given twice
    }
}
