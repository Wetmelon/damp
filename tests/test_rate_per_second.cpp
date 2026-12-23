// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// An ActuatorRateLimits is a rate in u's units per second (#198), on the LQ laws, the MPC and the SISO
// laws alike: each runtime bounds a tick's move by the rate times the tick's period, T_s on a
// fixed-rate tick and the measured dt on PIDController::step(r, y, dt). detail::move_bound forms
// each product: an unbounded end stays unbounded over any period, and no product overflows. The
// oracle for each law is its old per-tick clamp, the rate times T_s, applied outside the same law
// without the option and told with back_calculate.

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "damp/toolbox/conditioning.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

/// A cart: x = [position, speed], continuous, the force in.
constexpr StateSpace<2, 1, 1> kCart{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};

constexpr design::LQRCost<2, 1> kWeights{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0};

/// The double integrator sampled at 0.1 s, as test_mpc.cpp's.
constexpr double     kMpcTs = 0.1;
constexpr StateSpace kDoubleIntegrator{.A = {{1.0, kMpcTs}, {0.0, 1.0}}, .B = {{0.5 * kMpcTs * kMpcTs}, {kMpcTs}}, .C = {{1.0, 0.0}}, .Ts = kMpcTs};

/// One step of the double integrator under @p u.
ColVec<2> integrator_step(const ColVec<2>& x, double u) {
    return ColVec<2>{x(0) + (kMpcTs * x(1)) + (0.5 * kMpcTs * kMpcTs * u), x(1) + (kMpcTs * u)};
}

/// An ActuatorRateLimits of ±@p rate per second.
template<typename T>
constexpr design::ActuatorRateLimits<1, T> per_second(T rate) {
    return {.lower = {-rate}, .upper = {rate}};
}

} // namespace

TEST_SUITE("ActuatorRateLimits per second") {
    TEST_CASE_TEMPLATE("move_bound is the rate times the period; an unbounded end stays one, no product overflows, no period allows no move", T, float, double) {
        constexpr T max = damp::numeric_limits<T>::max();
        static_assert(detail::move_bound(T{20}, T{0.5}) == T{10});
        CHECK(detail::move_bound(T{20}, static_cast<T>(0.01)) == T{20} * static_cast<T>(0.01));
        CHECK(detail::move_bound(T{-20}, static_cast<T>(0.01)) == T{-20} * static_cast<T>(0.01));
        //! ∓max(), an end left out, over a tiny period (a large 1/T_s) and a huge one: unbounded still.
        for (const T h : {static_cast<T>(1e-30), static_cast<T>(1e-6), T{1}, static_cast<T>(1e6), static_cast<T>(1e30), max}) {
            CHECK(detail::move_bound(max, h) == max);
            CHECK(detail::move_bound(-max, h) == -max);
            CHECK(detail::move_bound(max / T{4}, h) == max / T{4}); // at the threshold Bounds::as reads as unbounded
        }
        //! A finite rate whose product would pass max()/4: unbounded, never an Inf.
        const T big = max / T{8};
        CHECK(detail::move_bound(big, T{1e6}) == max);
        CHECK(detail::move_bound(-big, T{1e6}) == -max);
        CHECK(detail::move_bound(T{1}, max) == max);
        CHECK(detail::move_bound(big, T{1}) == big); // past one second only can the product grow
        CHECK(damp::isfinite(detail::move_bound(T{3}, static_cast<T>(1e30))));
        CHECK(within_ulps(detail::move_bound(T{3}, static_cast<T>(1e30)), static_cast<T>(3e30)));
        //! A period that is not finite and positive allows no move; an unbounded end stays one.
        for (const T h : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>(), T{0}, T{-1}}) {
            CHECK(detail::move_bound(T{5}, h) == T{0});
            CHECK(detail::move_bound(T{-5}, h) == T{0});
            CHECK(detail::move_bound(max, h) == max);
        }
        const Bounds<2, T> rate{.lower = ColVec<2, T>{T{-4}, -max}, .upper = ColVec<2, T>{T{2}, max}};
        const Bounds<2, T> moves = detail::move_box(rate, T{0.5});
        CHECK(moves.lower(0) == T{-2});
        CHECK(moves.upper(0) == T{1});
        CHECK(moves.lower(1) == -max);
        CHECK(moves.upper(1) == max);
    }

    TEST_CASE_TEMPLATE("an LQR moves at most the rate times T_s a tick: its old per-tick clamp, and a law's at another T_s", T, float, double) {
        constexpr double Ts = 0.01;
        constexpr double per_tick = 0.02;
        const auto       rated_res = design::state_feedback(kCart, Ts, kWeights, per_second(per_tick / Ts)); // 2 a second
        const auto       free_res = design::state_feedback(kCart, Ts, kWeights);
        REQUIRE(rated_res.success);
        REQUIRE(free_res.success);
        CHECK(rated_res.limits.actuator_rate.upper(0) == per_tick / Ts); // per second, as given
        LQR          law{damp::as<T>(rated_res)};
        LQR          free{damp::as<T>(free_res)};
        const auto   d = discretize(kCart, Ts).value();
        const auto   A = damp::as<T>(d.A);
        const auto   B = damp::as<T>(d.B);
        const T      step = static_cast<T>(per_tick);
        ColVec<2, T> xa{T{3}, T{-1}};
        ColVec<2, T> xb = xa;
        T            prev{0};
        T            worst{0};
        int          bound = 0;
        for (int k = 0; k < 2000; ++k) {
            law.update(xa);
            free.update(xb);
            const T ua = law.control();
            const T asked = free.control();
            const T ub = damp::clamp(asked, prev - step, prev + step); // the old per-tick clamp, by hand
            free.back_calculate(ColVec<1, T>{ub});
            bound += (ub != asked) ? 1 : 0;
            CHECK(damp::abs(ua - prev) <= step * (T{1} + (T{16} * eps<T>())) + (T{4} * eps<T>() * damp::abs(prev)));
            worst = damp::max(worst, damp::abs(ua - ub));
            prev = ua;
            xa = ColVec<2, T>((A * xa) + (B * ColVec<1, T>{ua}));
            xb = ColVec<2, T>((A * xb) + (B * ColVec<1, T>{ub}));
        }
        CHECK(bound > 50);                  // the far start drives the move onto its limit
        CHECK(worst <= T{1024} * eps<T>()); // the same law, to rounding

        //! A design at 0.02 s: the same rate, twice the move a tick. A law that runs at 0.01 s refuses it (#716).
        constexpr double slow = 0.02;
        const auto       slow_res = damp::as<T>(design::state_feedback(kCart, slow, kWeights, per_second(per_tick / Ts)));
        CHECK_FALSE(law.set_gains(slow_res));
        CHECK(law.sample_time() == static_cast<T>(Ts));
        LQR slower{slow_res};
        CHECK(slower.limits().actuator_rate.upper(0) == static_cast<T>(per_tick / Ts));
        slower.update(ColVec<2, T>{T{-100}, T{0}});
        CHECK(within_ulps(slower.control(), static_cast<T>(per_tick / Ts) * static_cast<T>(slow)));

        //! A rate set at run time moves over the law's period, and reads back as it was set.
        auto lim = slower.limits();
        lim.actuator_rate.upper(0) = static_cast<T>(0.7);
        REQUIRE(slower.set_limits(lim));
        CHECK(slower.limits().actuator_rate.upper(0) == static_cast<T>(0.7));
        slower.reset();
        slower.update(ColVec<2, T>{T{-100}, T{0}});
        CHECK(within_ulps(slower.control(), static_cast<T>(0.7) * static_cast<T>(slow)));
    }

    TEST_CASE_TEMPLATE("a fixed-rate tick reads the move formed once at T_s: step(r, y) is step(r, y, T_s), which forms it each tick, through a set_limits", T, float, double) {
        //! A PI, whose increment Kᵢ·T_s is the same on both ticks, so only where the move is formed differs.
        const T    Ts = static_cast<T>(0.01);
        const auto res = design::pid(design::Parallel{.Kp = T{2}, .Ki = T{5}}, Ts, design::ActuatorLimits<1, T>{.lower = {T{-3}}, .upper = {T{3}}}, per_second(T{2}));
        auto       fixed = PIController<T>{res};
        auto       measured = PIController<T>{res};
        int        bound = 0;
        for (int k = 0; k < 600; ++k) {
            if (k == 300) {
                auto lim = fixed.limits();
                lim.actuator_rate = {.lower = static_cast<T>(-0.75), .upper = static_cast<T>(5.5)};
                REQUIRE(fixed.set_limits(lim));
                REQUIRE(measured.set_limits(lim));
                CHECK(fixed.limits().actuator_rate.lower(0) == static_cast<T>(-0.75)); // the rate as set, not a move read back
                CHECK(fixed.limits().actuator_rate.upper(0) == static_cast<T>(5.5));
            }
            const T r = static_cast<T>(2.5 * damp::sin(0.02 * k));
            const T before = fixed.last_command();
            const T a = fixed.step(r, T{0});
            const T b = measured.step(r, T{0}, Ts);
            CHECK(within_ulps(a, b, T{4}, T{1}));
            bound += (damp::abs(a - before) >= static_cast<T>(0.0075) * (T{1} - static_cast<T>(1e-4))) ? 1 : 0;
        }
        CHECK(bound > 50); // the move limit binds, both before and after the set_limits

        //! With no fixed period (default-constructed, ticked by step(r, y, dt)), a bounded rate allows step(r, y) no move, and an unbounded one passes.
        PIController<T> free{};
        REQUIRE(free.set_gains(design::PIDGains<T>{.Kp = T{2}, .Ki = T{5}}));
        auto lim = free.limits();
        lim.actuator_rate = {.lower = T{-5}, .upper = T{5}};
        REQUIRE(free.set_limits(lim));
        CHECK(free.step(T{1}, T{0}) == T{0});
        CHECK(within_ulps(free.step(T{1}, T{0}, static_cast<T>(0.1)), static_cast<T>(0.5)));
        lim.actuator_rate = Bounds<1, T>{};
        REQUIRE(free.set_limits(lim));
        CHECK(within_ulps(free.step(T{1}, T{0}), T{2}, T{8}, T{1}));
    }

    TEST_CASE_TEMPLATE("an MPC's Δu rows are the rate times T_s; it moves at most that a tick, and set_limits rewrites the rows the same way", T, float, double) {
        design::MPCCost<double, double> w{.Qy = 1.0, .Rdu = 0.05};                                                                                                                          // named: clang deduces nothing here (llvm/llvm-project#114870)
        const auto                      res = design::mpc<20, 8>(kDoubleIntegrator, w, design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}}, per_second(2.0), design::TrackedOutputs{}); // 0.2 a tick
        REQUIRE(res.success);
        CHECK(res.limits.actuator_rate.upper(0) == 2.0);                  // per second, as given
        CHECK(res.mpc.constraints.limits.actuator_rate.lower(0) == -2.0); // the QP's copy too
        CHECK(res.mpc.scale_u(0) == 1.0);                                 // the input's range: the rows in u's units
        for (size_t i = 0; i < 8; ++i) {
            CHECK(within_ulps(res.mpc.b_bound.upper(i), 0.2)); // −2·0.1 ≤ Δu ≤ 2·0.1
            CHECK(within_ulps(res.mpc.b_bound.lower(i), -0.2));
        }
        MPC          law{damp::as<T>(res)};
        ColVec<2, T> x{};
        T            prev{0};
        int          bound = 0;
        for (int k = 0; k < 60; ++k) {
            const T u = law.step(ColVec<1, T>{T{1}}, x);
            CHECK(damp::abs(u - prev) <= static_cast<T>(0.2) * (T{1} + (T{64} * eps<T>())));
            bound += (damp::abs(u - prev) >= static_cast<T>(0.2) * (T{1} - static_cast<T>(1e-4))) ? 1 : 0;
            prev = u;
            x = ColVec<2, T>{damp::as<T>(integrator_step(damp::as<double>(x), static_cast<double>(u)))};
        }
        CHECK(bound >= 2); // the rate bound the first moves

        //! At run time, a slower rate: the rows and the clamp take it times T_s.
        auto lim = law.limits();
        lim.actuator_rate = {.lower = static_cast<T>(-0.5), .upper = static_cast<T>(0.5)}; // 0.05 a tick
        REQUIRE(law.set_limits(lim));
        CHECK(law.limits().actuator_rate.upper(0) == static_cast<T>(0.5));
        bound = 0;
        for (int k = 0; k < 60; ++k) {
            const T u = law.step(ColVec<1, T>{T{-1}}, x);
            CHECK(damp::abs(u - prev) <= static_cast<T>(0.05) * (T{1} + (T{64} * eps<T>())));
            bound += (damp::abs(u - prev) >= static_cast<T>(0.05) * (T{1} - static_cast<T>(1e-4))) ? 1 : 0;
            prev = u;
            x = ColVec<2, T>{damp::as<T>(integrator_step(damp::as<double>(x), static_cast<double>(u)))};
        }
        CHECK(bound >= 5);
    }

    TEST_CASE_TEMPLATE("PIDController::step(r, y, dt) moves at most the rate times each dt; a dt that is not finite and positive holds", T, float, double) {
        const T rate = T{5}; // a second
        auto    pid = PIDController<T>{design::pid(design::Parallel{.Kp = T{2}, .Ki = T{5}}, static_cast<T>(0.01), per_second(rate))};
        REQUIRE(pid.valid());
        T u = T{0};
        for (const T dt : {static_cast<T>(0.01), static_cast<T>(0.002), static_cast<T>(0.05), static_cast<T>(0.02), static_cast<T>(0.001), static_cast<T>(0.3)}) {
            const T next = pid.step(T{100}, T{0}, dt); // far above: the rate binds each tick
            CAPTURE(dt);
            CHECK(within_ulps(next - u, rate * dt, T{8}, damp::abs(u)));
            u = next;
        }
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), T{0}, T{-1}}) {
            CHECK(pid.step(T{100}, T{0}, bad) == u); // holds the last command
        }
        CHECK(within_ulps(pid.step(T{100}, T{0}) - u, rate * static_cast<T>(0.01), T{8}, damp::abs(u))); // the fixed tick: T_s
        u = pid.last_command();
        CHECK(within_ulps(pid.step(T{-100}, T{0}, static_cast<T>(0.04)) - u, -rate * static_cast<T>(0.04), T{8}, damp::abs(u)));
    }

    TEST_CASE_TEMPLATE("an unbounded rate stays unbounded with a large 1/T_s or a large dt: no Inf, the free law's command", T, float, double) {
        constexpr T max = damp::numeric_limits<T>::max();
        //! T_s = 1 µs: 1/T_s = 10⁶. The default rate, ±max(), and one spelled with no end.
        auto spelled = PController<T>{design::pid(design::Parallel{.Kp = T{2}}, static_cast<T>(1e-6), design::ActuatorRateLimits<1, T>{})};
        auto free = PController<T>{design::pid(design::Parallel{.Kp = T{2}}, static_cast<T>(1e-6))};
        REQUIRE(spelled.valid());
        CHECK(spelled.limits().actuator_rate.upper(0) == max);
        CHECK(spelled.step(T{100}, T{0}) == free.step(T{100}, T{0}));
        CHECK(spelled.last_command() == T{200});
        //! A dt of 10³⁰ s: the product with ±max() is never formed.
        for (const T dt : {static_cast<T>(1e10), static_cast<T>(1e30)}) {
            CHECK(spelled.step(T{-100}, T{0}, dt) == T{-200});
            CHECK(spelled.step(T{100}, T{0}, dt) == T{200});
        }
        //! A finite rate past what max()/4 allows over that dt is unbounded too: rate·dt would overflow.
        auto huge = PController<T>{design::pid(design::Parallel{.Kp = T{2}}, static_cast<T>(1e-6), per_second(max / T{8}))};
        REQUIRE(huge.valid());
        CHECK(huge.step(T{-100}, T{0}, static_cast<T>(1e10)) == T{-200});
        CHECK(damp::isfinite(huge.step(T{100}, T{0}, static_cast<T>(1e30))));
        CHECK(huge.last_command() == T{200});

        //! An LQR at T_s = 10 s with the same rate in the law's scalar: max()/8 times 10 passes max(), so the move is unbounded.
        constexpr StateSpace<1, 1, 1> slow{.A = {{-0.05}}, .B = {{1.0}}, .C = {{1.0}}};
        const double                  big = static_cast<double>(max / T{8});
        const auto                    rated = design::state_feedback(slow, 10.0, design::LQRCost<1, 1>{.Q = 1.0, .R = 1.0}, per_second(big));
        const auto                    plain = design::state_feedback(slow, 10.0, design::LQRCost<1, 1>{.Q = 1.0, .R = 1.0});
        REQUIRE(rated.success);
        LQR a{damp::as<T>(rated)};
        LQR b{damp::as<T>(plain)};
        CHECK(a.limits().actuator_rate.upper(0) == max / T{8});
        for (const T x0 : {T{-3}, T{50}, T{0.25}}) {
            a.update(ColVec<1, T>{x0});
            b.update(ColVec<1, T>{x0});
            const T ua = a.control();
            CHECK(damp::isfinite(ua));
            CHECK(within_ulps(ua, b.control(), T{64}));
        }
    }

    TEST_CASE_TEMPLATE("a NaN or Inf rate is refused by the design and by set_limits, on an LQ law, an MPC and a PID", T, float, double) {
        const T    nan = runtime_nan<T>();
        const T    inf = runtime_inf<T>();
        const auto refused = [](const auto& res) { return !res.success && res.status == design::DesignStatus::invalid_parameter; };
        for (const T bad : {nan, inf, -inf}) {
            CHECK(refused(design::state_feedback(kCart, 0.01, kWeights, design::ActuatorRateLimits<1, T>{.upper = {bad}})));
            CHECK(refused(design::state_feedback(kCart, 0.01, kWeights, design::ActuatorRateLimits<1, T>{.lower = {bad}})));
            CHECK(design::mpc<10, 4>(kDoubleIntegrator, design::MPCCost{}, design::ActuatorRateLimits<1, T>{.upper = {bad}}, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter);
            CHECK(refused(design::pid(design::Parallel{.Kp = T{1}}, static_cast<T>(0.01), design::ActuatorRateLimits<1, T>{.lower = {bad}})));
        }

        LQR  lq{damp::as<T>(design::state_feedback(kCart, 0.01, kWeights, per_second(2.0)))};
        MPC  qp{damp::as<T>(design::mpc<10, 4>(kDoubleIntegrator, design::MPCCost{}, per_second(2.0), design::TrackedOutputs{}))};
        auto pid = PIDController<T>{design::pid(design::Parallel{.Kp = T{1}}, static_cast<T>(0.01), per_second(T{2}))};
        REQUIRE(lq.valid());
        REQUIRE(qp.valid());
        REQUIRE(pid.valid());
        for (const T bad : {nan, inf, -inf}) {
            auto l = lq.limits();
            l.actuator_rate.upper(0) = bad;
            CHECK_FALSE(lq.set_limits(l));
            auto m = qp.limits();
            m.actuator_rate.lower(0) = bad;
            CHECK_FALSE(qp.set_limits(m));
            auto p = pid.limits();
            p.actuator_rate.upper(0) = bad;
            CHECK_FALSE(pid.set_limits(p));
        }
        CHECK(lq.limits().actuator_rate.upper(0) == T{2}); // nothing changed
        CHECK(qp.limits().actuator_rate.lower(0) == T{-2});
        CHECK(pid.limits().actuator_rate.upper(0) == T{2});
    }

    TEST_CASE_TEMPLATE("a SlewLimiter's rate is per second through the same product: its default passes over any dt", T, float, double) {
        SlewLimiter<T> pass{};
        static_cast<void>(pass(T{0}, static_cast<T>(0.01)));
        CHECK(pass(static_cast<T>(1e30), T{10}) == static_cast<T>(1e30)); // max()·10 is never formed
        CHECK(pass(static_cast<T>(-1e30), static_cast<T>(1e30)) == static_cast<T>(-1e30));
        SlewLimiter<T> slewed{T{2}};
        static_cast<void>(slewed(T{0}, static_cast<T>(0.01)));
        CHECK(slewed(T{10}, static_cast<T>(0.5)) == T{1});
        CHECK(slewed(T{10}, T{2}) == T{5});
    }
}
