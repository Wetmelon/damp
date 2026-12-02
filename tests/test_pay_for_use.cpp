// Copyright Paul GuÃ©nette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Pay only for what you use (#221): on a `constexpr` design's Law<kRes, T> and its ::Constant, an
// option the design leaves out is structure. A limit it leaves out (InputLimits, InputRateLimits, a
// PID's or PR's AntiWindup::limits, an LQ law's IntegralAction::limits and DemandLimit) holds no RAM
// and no code; limits() reads it back unbounded, and set_limits refuses to add it, false and
// nothing changed. ::Dense holds every limit. The design of a Law and a ::Constant is checked where
// they are declared, so valid() is true with no flag. checks/pay_for_use.cpp holds the code side.

#include <cmath>
#include <numbers>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/composition.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kPi = std::numbers::pi;

constexpr design::InputLimits<1>     kBox{.lower = {-1.0}, .upper = {1.0}};
constexpr design::InputRateLimits<1> kRate{.lower = {-50.0}, .upper = {50.0}};

inline constexpr auto kPidBare = design::pid(design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001);
inline constexpr auto kPidBox = design::pid(design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001, kBox);
inline constexpr auto kPidAll = design::pid(design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001, kBox, kRate, design::AntiWindup{.limits = {.lower = -0.5, .upper = 0.5}});
inline constexpr auto kPrBare = design::pr({.Kp = 1.0, .Ki = 50.0, .w0 = 2.0 * kPi * 50.0, .wc = 5.0}, 1e-4);
inline constexpr auto kLeadLagBare = design::lead_lag({.phase_max = 0.6, .wc = 20.0, .dc_gain_boost = 10.0}, 1e-3);
inline constexpr auto kSmcBare = design::smc({.lambda = 10.0, .k = 5.0, .b0 = 1.0}, 0.01);
inline constexpr auto kStsmcBare = design::stsmc({.disturbance_bound = 2.0, .lambda = 5.0}, 1e-3);
inline constexpr auto kAdrcBare = design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 2.0}, 1e-3);
inline constexpr auto kEscBare = design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * kPi * 40.0, .gain = 60.0, .lp_omega = 2.0 * kPi * 8.0}, 1e-3);

constexpr StateSpace<2, 1, 1>      kCart{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr design::LQRWeights<2, 1> kWeights{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0};
inline constexpr auto              kLqrBare = design::state_feedback(kCart, 0.01, kWeights);
inline constexpr auto              kLqrBox = design::state_feedback(kCart, 0.01, kWeights, kBox);
inline constexpr auto              kLqiBare = design::state_feedback(kCart, 0.01, kWeights, design::IntegralAction{.Q = 80.0});

/**
 * @brief A SISO law of a design that gives no limit: limits() reads them unbounded, set_limits takes
 *        them back unbounded and refuses a bounded input or move limit, nothing changed
 */
template<typename L>
void refuses_left_out(L& law) {
    auto lim = law.limits();
    using T = std::remove_cvref_t<decltype(lim.input.upper(0))>;
    constexpr T max = damp::numeric_limits<T>::max();
    CHECK(lim.input.upper(0) == max);
    CHECK(lim.input.lower(0) == -max);
    CHECK(law.set_limits(lim)); // unbounded again: nothing added
    auto boxed = lim;
    boxed.input = {.lower = T{-1}, .upper = T{1}};
    CHECK_FALSE(law.set_limits(boxed));
    if constexpr (requires { lim.input_rate; }) {
        auto moved = lim;
        moved.input_rate = {.lower = T{-5}, .upper = T{5}};
        CHECK_FALSE(law.set_limits(moved));
    }
    CHECK(law.limits().input.upper(0) == max);
}

/** @brief The ::Dense of the same design takes the limit its Law refuses. */
template<typename D>
void dense_takes(D dense) {
    auto lim = dense.limits();
    using T = std::remove_cvref_t<decltype(lim.input.upper(0))>;
    lim.input = {.lower = T{-1}, .upper = T{1}};
    REQUIRE(dense.set_limits(lim));
    CHECK(dense.limits().input.upper(0) == T{1});
}

} // namespace

TEST_SUITE("Pay for what you use") {
    TEST_CASE("a limit a design leaves out holds no RAM on its Law and ::Constant, and ::Dense holds every limit") {
        static_assert(sizeof(Law<kPidBare, float>) < sizeof(Law<kPidBox, float>));
        static_assert(sizeof(Law<kPidBox, float>) < sizeof(Law<kPidAll, float>));
        static_assert(sizeof(Law<kPidBare, float>::Constant) < sizeof(Law<kPidBox, float>::Constant));
        static_assert(sizeof(Law<kPidAll, float>) < sizeof(Law<kPidAll, float>::Dense));
        static_assert(sizeof(Law<kPidBare, float>::Dense) == sizeof(Law<kPidAll, float>::Dense)); // the dense runtime holds every limit
        static_assert(sizeof(Law<kLqrBare, float>) < sizeof(Law<kLqrBox, float>));
        static_assert(sizeof(Law<kLqrBare, float>::Constant) < sizeof(Law<kLqrBox, float>::Constant));
        //! The flag valid() reads takes no room on a checked design's law.
        static_assert(std::is_empty_v<detail::Validity<true>> && !std::is_empty_v<detail::Validity<false>>);
        static_assert(!Law<kPidBare, float>::holds_input_limit && !Law<kPidBare, float>::holds_move_limit);
        static_assert(Law<kPidAll, float>::holds_input_limit && Law<kPidAll, float>::holds_move_limit);
        static_assert(Law<kPidBare, float>::Dense::holds_input_limit && Law<kPidBare, float>::Dense::holds_move_limit);
    }

    TEST_CASE_TEMPLATE("every SISO law's Law and ::Constant refuse a limit their design left out; ::Dense takes it", T, float, double) {
        {
            Law<kPidBare, T>                    law;
            typename Law<kPidBare, T>::Constant constant;
            refuses_left_out(law);
            refuses_left_out(constant);
            auto integral = law.limits();
            integral.integral = {.lower = T{-1}, .upper = T{1}};
            CHECK_FALSE(law.set_limits(integral));
            CHECK_FALSE(constant.set_limits(integral));
            CHECK(law.valid());
            CHECK(constant.valid());
            dense_takes(typename Law<kPidBare, T>::Dense{kPidBare});
        }
        {
            Law<kPrBare, T> law;
            refuses_left_out(law);
            auto resonant = law.limits();
            resonant.resonant = {.lower = T{-1}, .upper = T{1}};
            CHECK_FALSE(law.set_limits(resonant));
            dense_takes(typename Law<kPrBare, T>::Dense{kPrBare});
        }
        {
            Law<kLeadLagBare, T> law;
            refuses_left_out(law);
            dense_takes(typename Law<kLeadLagBare, T>::Dense{kLeadLagBare});
        }
        {
            Law<kSmcBare, T>                    law;
            typename Law<kSmcBare, T>::Constant constant;
            refuses_left_out(law);
            refuses_left_out(constant);
            dense_takes(typename Law<kSmcBare, T>::Dense{kSmcBare});
        }
        {
            Law<kStsmcBare, T> law;
            refuses_left_out(law);
            dense_takes(typename Law<kStsmcBare, T>::Dense{kStsmcBare});
        }
        {
            Law<kAdrcBare, T> law;
            refuses_left_out(law);
            CHECK(law.valid());
            dense_takes(typename Law<kAdrcBare, T>::Dense{kAdrcBare});
        }
        {
            Law<kEscBare, T> law;
            refuses_left_out(law);
            dense_takes(typename Law<kEscBare, T>::Dense{kEscBare});
        }
    }

    TEST_CASE_TEMPLATE("a limit the design gives is held and moved at run time, on Law and ::Constant", T, float, double) {
        Law<kPidAll, T>                    law;
        typename Law<kPidAll, T>::Constant constant;
        auto                               lim = law.limits();
        CHECK(lim.input.upper(0) == T{1});
        CHECK(lim.integral.upper(0) == static_cast<T>(0.5));
        CHECK(lim.input_rate.upper(0) == T{50});
        lim.input = {.lower = static_cast<T>(-0.25), .upper = static_cast<T>(0.25)};
        lim.input_rate = {.lower = T{-1000}, .upper = T{1000}};
        REQUIRE(law.set_limits(lim));
        REQUIRE(constant.set_limits(lim));
        CHECK(law.step(T{10}, T{0}) == static_cast<T>(0.25));
        CHECK(constant.step(T{10}, T{0}) == static_cast<T>(0.25));
    }

    TEST_CASE_TEMPLATE("a law with a limit left out runs the commands of its ::Dense", T, float, double) {
        //! The bare PID holds no clamp; its ::Dense clamps into unbounded boxes, which never bind.
        Law<kPidBare, T>                    law;
        typename Law<kPidBare, T>::Constant constant;
        typename Law<kPidBare, T>::Dense    dense{kPidBare};
        for (int k = 0; k < 400; ++k) {
            const T r = static_cast<T>(damp::sin(0.02 * k));
            const T y = static_cast<T>(0.3 * damp::sin(0.05 * k));
            const T a = law.step(r, y);
            const T b = constant.step(r, y);
            const T c = dense.step(r, y);
            CHECK(within_ulps(a, c, T{64}, T{1}));
            CHECK(within_ulps(b, c, T{64}, T{1}));
        }
    }

    TEST_CASE_TEMPLATE("an LQ law's Law and ::Constant refuse the input and integrator limits their design left out", T, float, double) {
        Law<kLqrBare, T>                    lqr;
        typename Law<kLqrBare, T>::Constant constant;
        Law<kLqiBare, T>                    lqi;
        constexpr T                         max = damp::numeric_limits<T>::max();
        CHECK(lqr.limits().input.upper(0) == max);
        CHECK(lqr.valid());
        CHECK(constant.valid());
        auto lim = lqr.limits();
        REQUIRE(lqr.set_limits(lim)); // unbounded again: nothing added
        lim.input = {.lower = T{-1}, .upper = T{1}};
        CHECK_FALSE(lqr.set_limits(lim));
        CHECK_FALSE(constant.set_limits(lim));
        CHECK(lqr.limits().input.upper(0) == max);
        typename Law<kLqrBare, T>::Dense dense{kLqrBare.template as<T>()};
        CHECK(dense.set_limits(lim));
        auto integral = lqi.limits();
        integral.integral = {.lower = T{-1}, .upper = T{1}};
        CHECK_FALSE(lqi.set_limits(integral));
        //! A DemandLimit the design leaves out is a constant of the type: another is refused.
        auto demand = lqr.limits();
        demand.demand = DemandLimit{.state = 1, .outer = {0}, .lower = static_cast<T>(-0.3), .upper = static_cast<T>(0.3)};
        CHECK_FALSE(lqr.set_limits(demand));
        CHECK(dense.set_limits(demand));
        //! The Law with an InputLimits moves it.
        Law<kLqrBox, T> boxed;
        auto            moved = boxed.limits();
        moved.input = {.lower = static_cast<T>(-0.5), .upper = static_cast<T>(0.5)};
        REQUIRE(boxed.set_limits(moved));
        CHECK(boxed.limits().input.upper(0) == static_cast<T>(0.5));
    }

    TEST_CASE("a Cascade reads its inner law's move a tick, and over an inner law without limits checks none") {
        using PI = PIController<double>;
        static_assert(!detail::holds_move_limit_v<Law<kPidBare, double>> && !detail::holds_input_limit_v<Law<kPidBare, double>>);
        static_assert(detail::holds_move_limit_v<PI> && detail::holds_input_limit_v<PI>);
        //! The inner law's move a tick is the one formed where its limit was set.
        const PI slewed{design::pid(design::Parallel{.Kp = 10.0}, 0.01, design::InputRateLimits{.lower = {-1.0}, .upper = {1.0}})};
        CHECK(within_ulps(slewed.input_move().upper(0), 0.01));
        CHECK(slewed.input_move().lower(0) == -slewed.input_move().upper(0));
        //! An outer PI over an inner Law with no limit: the cascade checks none, and nothing holds the outer law.
        const PI                                   outer{design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 0.01)};
        Cascade<PI, Law<kPidBare, double>, double> free{outer, Law<kPidBare, double>{}};
        for (int k = 0; k < 20; ++k) {
            static_cast<void>(free.step(1.0, 0.0, 0.0));
        }
        CHECK(free.outer().integral() > 1.0); // 20 ticks of Káµ¢Â·T_sÂ·1, never held
    }

    TEST_CASE("PIDController: a back_calculate after a measured tick that did not run gives nothing back") {
        auto pid = PIController<double>{design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, kBox)};
        static_cast<void>(pid.step(0.1, 0.0)); // inside the limits: the tick added Káµ¢Â·T_sÂ·0.1 to the integral
        const double held = pid.integral();
        REQUIRE(held > 0.0);
        static_cast<void>(pid.step(10.0, 0.0, -1.0)); // no period: the state holds
        pid.back_calculate(-1.0);
        CHECK(pid.integral() == held);
    }
}
