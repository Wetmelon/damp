// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The move limit of the SISO laws (#193): an ActuatorRateLimits among the design's options, a rate in
// u's units per second, clamps each tick's move from the input applied last tick to the rate times
// the tick's period (#198), then the ActuatorLimits the command, as on an LQ law. The cases here are
// written per tick: moves(m, Ts) is the rate m/Ts, which moves m a tick.
// The oracle is the same design without the move limit, slewed outside the law and told with
// back_calculate: the two are one law, so its memory (an integral, the resonators, the last
// section, the ESO, the super-twisting integral, a Smith predictor's models) holds against its own
// move clamp as against one reported after it. Without the report the memory winds up behind the
// clamp, and the loop overshoots.

#include <algorithm>
#include <cmath>
#include <string>

#include "damp/backend.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/composition.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "limit_checks.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kPi = 3.14159265358979323846;

/** @brief An ActuatorRateLimits that moves ±@p per_tick a tick at the period @p Ts: a rate of ±per_tick/Ts per second, in T. */
template<typename T>
constexpr design::ActuatorRateLimits<1, T> moves(T per_tick, damp::type_identity_t<T> Ts) {
    const T rate = per_tick / Ts;
    return {.lower = {-rate}, .upper = {rate}};
}

/** @brief An ActuatorLimits of ±@p bound, in T. */
template<typename T>
constexpr design::ActuatorLimits<1, T> within(T bound) {
    return {.lower = {-bound}, .upper = {bound}};
}

// Each family's law from its design, the options trailing: make(opts...) is the runtime in T.

template<typename T>
struct Pid {
    static constexpr const char* name = "PID";
    static constexpr T           Ts = static_cast<T>(0.01);
    template<typename... O>
    static PIDController<T> make(const O&... o) {
        return PIDController<T>{design::pid(design::Parallel{.Kp = T{2}, .Ki = T{5}, .Kd = static_cast<T>(0.02)}, Ts, design::DerivativeFilter{.Tf = static_cast<T>(0.02)}, o...)};
    }
};

template<typename T>
struct Pr {
    static constexpr const char* name = "PR";
    static constexpr T           Ts = static_cast<T>(1e-4);
    template<typename... O>
    static PRController<T> make(const O&... o) {
        return PRController<T>{design::pr({.Kp = T{1}, .Ki = T{50}, .frequency = T{50}, .bandwidth = T{5}}, Ts, o...)};
    }
};

template<typename T>
struct LeadLag {
    static constexpr const char* name = "lead-lag";
    static constexpr T           Ts = static_cast<T>(1e-3);
    template<typename... O>
    static LeadLagController<T, 2> make(const O&... o) {
        return LeadLagController<T, 2>{design::lead_lag({.phase_boost = T{35}, .crossover = T{20}, .dc_gain_boost = T{10}}, Ts, o...)};
    }
};

template<typename T>
struct Smc {
    static constexpr const char* name = "SMC";
    static constexpr T           Ts = static_cast<T>(0.01);
    template<typename... O>
    static SMCController<T> make(const O&... o) {
        return SMCController<T>{design::smc({.lambda = T{10}, .k = T{5}, .b0 = T{1}, .phi = static_cast<T>(0.5)}, Ts, o...)};
    }
};

template<typename T>
struct Stsmc {
    static constexpr const char* name = "STSMC";
    static constexpr T           Ts = static_cast<T>(1e-3);
    template<typename... O>
    static STSMCController<T> make(const O&... o) {
        return STSMCController<T>{design::stsmc({.disturbance_bound = T{2}, .b0 = T{1}, .lambda = T{5}}, Ts, o...)};
    }
};

template<typename T>
struct Adrc {
    static constexpr const char* name = "ADRC";
    static constexpr T           Ts = static_cast<T>(1e-3);
    /** @brief With a move limit always, unbounded where none is given, as each SISO runtime holds one: an LQ law holds it where its design gives one. */
    template<typename... O>
    static auto make(const O&... o) {
        if constexpr ((design::detail::option_count<design::kind::ActuatorRateLimits, O...> > 0)) {
            return ADRC{design::adrc<1>({.bandwidth = T{10}, .observer_bandwidth = T{50}, .b0 = T{2}}, Ts, o...)};
        } else {
            return ADRC{design::adrc<1>({.bandwidth = T{10}, .observer_bandwidth = T{50}, .b0 = T{2}}, Ts, o..., design::ActuatorRateLimits<1, T>{})};
        }
    }
};

template<typename T>
struct Smith {
    static constexpr const char* name = "Smith predictor";
    static constexpr T           Ts = static_cast<T>(0.1);
    template<typename... O>
    static SmithPredictor<10, T> make(const O&... o) {
        return SmithPredictor<10, T>{design::smith_predictor(design::FOPDT{.K = T{1}, .tau = T{2}}, Ts, design::InputDelay<10>{static_cast<T>(0.55)}, design::SIMC{.tau_c = T{1}}, o...)};
    }
};

/** @brief What a run of a rate-limited law against its oracle found. */
struct SlewRun {
    double worst = 0.0;    ///< The largest |u_law − u_oracle|, relative to 1 + |u_oracle|
    double max_move = 0.0; ///< The largest |u_k − u_{k−1}| of the law, relative to the rate
    int    on_limit = 0;   ///< Ticks whose move reached the rate
    bool   in_box = true;  ///< Every command inside the ActuatorLimits
};

/**
 * @brief @p n ticks of @p Case's law with a move limit of @p rate a tick (rate/T_s per second) and
 *        a box of ±@p bound, against the same law without the move limit, slewed outside it by
 *        @p rate a tick and told with back_calculate, on readings that do not depend on the
 *        command (open loop): the two must agree
 */
template<typename Case, typename T>
SlewRun run_against_oracle(T rate, T bound, int n) {
    auto    law = Case::make(within(bound), moves(rate, Case::Ts));
    auto    oracle = Case::make(within(bound));
    SlewRun out{};
    T       prev{0}; // both start their first move from 0
    for (int k = 0; k < n; ++k) {
        const T r = static_cast<T>(1.0 + (0.5 * std::sin(0.013 * k)));
        const T y = static_cast<T>(0.3 * std::sin(2.0 * kPi * 50.0 * 1e-4 * k)); // a ripple: PR's resonance
        const T u = law.step(r, y);
        const T asked = oracle.step(r, y);
        const T applied = std::clamp(asked, prev - rate, prev + rate);
        oracle.back_calculate(applied);
        const double move = std::abs(static_cast<double>(u) - static_cast<double>(prev));
        out.worst = std::max(out.worst, std::abs(static_cast<double>(u) - static_cast<double>(applied)) / (1.0 + std::abs(static_cast<double>(applied))));
        out.max_move = std::max(out.max_move, move / static_cast<double>(rate));
        if (move >= static_cast<double>(rate) * (1.0 - 1e-3)) {
            ++out.on_limit;
        }
        out.in_box = out.in_box && (u >= -bound) && (u <= bound);
        prev = u; // the law's and the oracle's applied input agree
    }
    return out;
}

/** @brief The limits of the law @p got equal those of @p want: the same ends, which are copies. */
template<typename Law>
bool same_limits(const Law& got, const Law& want) {
    const auto same = [](const auto& a, const auto& b) { return a.lower[0] == b.lower[0] && a.upper[0] == b.upper[0]; };
    return same(test::actuator_limits(got), test::actuator_limits(want)) && same(test::actuator_rate_limits(got), test::actuator_rate_limits(want));
}

/** @brief The move limit's contract on @p Case's law in T: back_calculate, track, set_limits and the design's refusal. */
template<typename Case, typename T>
void check_move_contract() {
    INFO(std::string(Case::name));
    const T rate = static_cast<T>(0.05); // a tick: rate/T_s per second
    const T far = T{100};                // a reference the law's unclamped command is far above its base at
    const T tol = T{16} * eps<T>();

    // The first move is from 0; a clamp after the law moves the next box to u_sat − u_ff.
    // actuator_rate_limits() reads the rate back per second, as it was given.
    auto law = Case::make(moves(rate, Case::Ts));
    REQUIRE(law.valid());
    CHECK(test::actuator_rate_limits(law).upper[0] == rate / Case::Ts);
    CHECK(test::actuator_rate_limits(law).lower[0] == -(rate / Case::Ts));
    CHECK(within_ulps(law.step(far, T{0}), rate));
    law.back_calculate(static_cast<T>(-0.3), static_cast<T>(0.1));
    const T after = law.step(far, T{0});
    INFO("after back_calculate: ", after);
    CHECK(within_ulps(std::abs(after - static_cast<T>(-0.4)), rate, T{8}, T{1})); // a whole move from it, up for most laws, down for the lead-lag, whose lead decays
    CHECK(law.last_command() == after);

    // A track hands over from u: the first move after it is from u, wherever the law's own command is.
    const T u0 = static_cast<T>(0.7);
    law.track(u0, far, T{0});
    CHECK(law.last_command() == u0);
    const T first = law.step(far, T{0});
    CHECK(std::abs(first - u0) <= rate * (T{1} + tol));
    law.track(u0, -far, T{0});
    CHECK(std::abs(law.step(-far, T{0}) - u0) <= rate * (T{1} + tol));

    // reset: the next move from 0.
    law.reset();
    CHECK(law.last_command() == T{0});
    CHECK(within_ulps(law.step(far, T{0}), rate));

    // set_limits refuses a move limit that is not a box, all or none, and moves a good one.
    const auto held = law; // its limits, which are copies
    auto       lim = test::actuator_rate_limits(law);
    lim.upper = runtime_nan<T>();
    CHECK_FALSE(test::set_limits(law, lim));
    CHECK(same_limits(law, held));
    lim = test::actuator_rate_limits(held);
    lim.lower = -runtime_inf<T>();
    CHECK_FALSE(test::set_limits(law, lim));
    CHECK(same_limits(law, held));
    lim = {.lower = static_cast<T>(0.1), .upper = static_cast<T>(-0.1)};
    CHECK_FALSE(test::set_limits(law, lim));
    CHECK(same_limits(law, held));
    lim = {.lower = static_cast<T>(-0.2) / Case::Ts, .upper = static_cast<T>(0.3) / Case::Ts};
    auto box = test::actuator_limits(law);
    box.upper = runtime_nan<T>(); // a bad box beside a good move limit: neither is taken
    CHECK_FALSE(test::set_limits(law, lim, box));
    CHECK(same_limits(law, held));
    REQUIRE(test::set_limits(law, test::actuator_limits(held), lim));
    CHECK(test::actuator_rate_limits(law).lower[0] == lim.lower[0]);
    CHECK(test::actuator_rate_limits(law).upper[0] == lim.upper[0]);
    CHECK(test::actuator_limits(law).lower[0] == test::actuator_limits(held).lower[0]);
    CHECK(test::actuator_limits(law).upper[0] == test::actuator_limits(held).upper[0]);
    law.reset();
    CHECK(within_ulps(law.step(far, T{0}), static_cast<T>(0.3)));

    // The design refuses a move limit that is not a box, as it does an ActuatorLimits.
    CHECK_FALSE(Case::make(design::ActuatorRateLimits<1, T>{.upper = {runtime_nan<T>()}}).valid());
    CHECK_FALSE(Case::make(design::ActuatorRateLimits<1, T>{.lower = {runtime_nan<T>()}}).valid());
    CHECK_FALSE(Case::make(design::ActuatorRateLimits<1, T>{.lower = {T{1}}, .upper = {T{-1}}}).valid());
    // Left out, or given with no end, it is unbounded: the command is the law's own.
    CHECK(test::actuator_rate_limits(Case::make()).upper[0] == damp::numeric_limits<T>::max());
    CHECK(test::actuator_rate_limits(Case::make(design::ActuatorRateLimits<1, T>{})).lower[0] == -damp::numeric_limits<T>::max());
}

/**
 * @brief @p Case's law in double, converted to float: its move a tick formed again at its T_s in
 *        float, a whole move from 0 on the first tick, and its rate read back as the double's
 */
template<template<typename> class Case>
void check_converted_move() {
    INFO(std::string(Case<double>::name));
    auto wide = Case<double>::make(moves(0.05, Case<double>::Ts));
    using Narrow = decltype(Case<float>::make());
    Narrow narrow{wide};
    REQUIRE(narrow.valid());
    CHECK(narrow.actuator_rate_limits().upper[0] == static_cast<float>(wide.actuator_rate_limits().upper[0]));
    CHECK(narrow.actuator_rate_limits().lower[0] == static_cast<float>(wide.actuator_rate_limits().lower[0]));
    CHECK(within_ulps(narrow.step(100.0f, 0.0f), 0.05f));
    CHECK(within_ulps(wide.step(100.0, 0.0), 0.05));
}

inline constexpr auto kSlewed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::ActuatorRateLimits{.lower = {-10.0}, .upper = {5.0}}); // 0.1 and 0.05 a tick

} // namespace

TEST_SUITE("SISO move limits") {
    TEST_CASE_TEMPLATE("each SISO law's move limit is its own law slewed outside and told with back_calculate", T, float, double) {
        //! A few ulps a tick, which a recursion near the unit circle (an integral, a resonance, a
        //! lag's slow pole, the ESO) carries on over the run, as in the contract's run of the
        //! three Law spellings.
        const double tol = 4096.0 * static_cast<double>(eps<T>());
        const int    n = 1500;
        const auto   check = [&](const SlewRun& run, const char* name) {
            CAPTURE(name);
            CHECK(run.worst <= tol);
            CHECK(run.max_move <= 1.0 + 1e-3); // never past the rate, to rounding
            CHECK(run.on_limit >= 20);         // and the clamp acts
            CHECK(run.in_box);
        };
        check(run_against_oracle<Pid<T>, T>(static_cast<T>(0.02), T{3}, n), Pid<T>::name);
        check(run_against_oracle<Pr<T>, T>(static_cast<T>(0.002), T{3}, n), Pr<T>::name);
        check(run_against_oracle<LeadLag<T>, T>(static_cast<T>(0.01), T{3}, n), LeadLag<T>::name);
        check(run_against_oracle<Smc<T>, T>(static_cast<T>(0.05), T{3}, n), Smc<T>::name);
        check(run_against_oracle<Stsmc<T>, T>(static_cast<T>(0.01), T{3}, n), Stsmc<T>::name);
        check(run_against_oracle<Adrc<T>, T>(static_cast<T>(0.05), T{3}, n), Adrc<T>::name);
        check(run_against_oracle<Smith<T>, T>(static_cast<T>(0.02), T{3}, n), Smith<T>::name);
    }

    TEST_CASE_TEMPLATE("each SISO law's move: from what back_calculate reports and what track hands over; set_limits refuses a bad box", T, float, double) {
        check_move_contract<Pid<T>, T>();
        check_move_contract<Pr<T>, T>();
        check_move_contract<LeadLag<T>, T>();
        check_move_contract<Smc<T>, T>();
        check_move_contract<Stsmc<T>, T>();
        check_move_contract<Adrc<T>, T>();
        check_move_contract<Smith<T>, T>();
    }

    TEST_CASE("each SISO law converted to another scalar forms its move a tick again, at its T_s in that scalar") {
        check_converted_move<Pid>();
        check_converted_move<Pr>();
        check_converted_move<LeadLag>();
        check_converted_move<Smc>();
        check_converted_move<Stsmc>();
        check_converted_move<Smith>(); // ADRC, an LQ law, converts as its design does: ADRC{res.as<float>()}
    }

    TEST_CASE_TEMPLATE("a PI's integral holds while its move limit binds; slewed outside and not told, it winds up and the loop overshoots", T, float, double) {
        //! y⁺ = a·y + (1 − a)·u, a first-order plant of unit gain and τ = 0.5 s at T_s = 0.01 s.
        //! The PI's first command, K_p·r = 2, is twice the input that holds r = 1: at 0.01 a tick
        //! the move limit binds for about 100 ticks, and the integral holds behind it.
        const T rate = static_cast<T>(0.01);
        const T a = static_cast<T>(std::exp(-0.02));
        auto    slewed = PIController<T>{design::pid(design::Parallel{.Kp = T{2}, .Ki = T{5}}, static_cast<T>(0.01), moves(rate, static_cast<T>(0.01)))};
        auto    blind = PIController<T>{design::pid(design::Parallel{.Kp = T{2}, .Ki = T{5}}, static_cast<T>(0.01))};
        T       y_s{0};
        T       y_b{0};
        T       u_b{0};
        T       peak_s{0};
        T       peak_b{0};
        T       held_max{0};
        for (int k = 0; k < 1000; ++k) {
            const T u_s = slewed.step(T{1}, y_s);
            if (k < 60) {
                CHECK(within_ulps(u_s, rate * static_cast<T>(k + 1), T{64}, T{1})); // the ramp
                held_max = std::max(held_max, std::abs(slewed.i_term()));
            }
            u_b = std::clamp(blind.step(T{1}, y_b), u_b - rate, u_b + rate); // a slew after the law it is not told of
            y_s = (a * y_s) + ((T{1} - a) * u_s);
            y_b = (a * y_b) + ((T{1} - a) * u_b);
            peak_s = std::max(peak_s, y_s);
            peak_b = std::max(peak_b, y_b);
        }
        CHECK(held_max <= T{64} * eps<T>()); // the integral held at 0 while the ramp bound
        CHECK(std::abs(y_s - T{1}) <= static_cast<T>(1e-3));
        CHECK(peak_s - T{1} < static_cast<T>(0.05));
        CHECK(peak_b - T{1} > static_cast<T>(0.2)); // wound up behind the slew
    }

    TEST_CASE_TEMPLATE("a super-twisting law's integral state holds while its move limit binds", T, float, double) {
        const T rate = static_cast<T>(1e-3);
        auto    law = Stsmc<T>::make(moves(rate, Stsmc<T>::Ts));
        for (int k = 0; k < 200; ++k) {
            const T u = law.step_sliding(T{-1}); // ṡ = u + d with s < 0: the law asks for more than the ramp gives
            CHECK(within_ulps(u, rate * static_cast<T>(k + 1), T{64}, T{1}));
        }
        CHECK(std::abs(law.integral_state()) <= T{64} * eps<T>()); // v gave back every step it took
    }

    TEST_CASE("PIDController: the move limit is the rate times the measured dt, and a P records the input applied") {
        auto pid = Pid<double>::make(moves(0.05, 0.01)); // 5 a second
        CHECK(within_ulps(pid.step(100.0, 0.0, 0.05), 0.25));
        CHECK(within_ulps(pid.step(100.0, 0.0, 0.001), 0.255));
        CHECK(within_ulps(pid.step(100.0, 0.0), 0.305)); // the design's T_s
        auto p = PController<double>{design::pid(design::Parallel{.Kp = 2.0}, 0.01, moves(0.05, 0.01))};
        CHECK(within_ulps(p.step(100.0, 0.0), 0.05));
        p.back_calculate(-1.0);
        CHECK(within_ulps(p.step(100.0, 0.0), -0.95));
    }

    TEST_CASE_TEMPLATE("an ActuatorRateLimits reaches the design's result, in its scalar", T, float, double) {
        const auto pid = design::pid(design::Parallel{.Kp = T{1}, .Ki = T{1}}, static_cast<T>(0.01), design::ActuatorRateLimits<1, T>{.lower = {T{-25}}, .upper = {T{25}}});
        CHECK(pid.success);
        CHECK(pid.limits.actuator_rate.upper(0) == T{25}); // per second, as given
        CHECK(damp::as<double>(pid).limits.actuator_rate.lower(0) == -25.0);
        CHECK(design::pid(design::Parallel{.Kp = T{1}}, static_cast<T>(0.01), design::ActuatorRateLimits<1, T>{.upper = {runtime_nan<T>()}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pr({.Kp = T{1}, .Ki = T{1}, .frequency = T{16}}, static_cast<T>(1e-3), design::ActuatorRateLimits<1, T>{.lower = {runtime_nan<T>()}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::lead_lag({.K = T{1}, .z = T{1}, .p = T{10}}, static_cast<T>(1e-3), design::ActuatorRateLimits<1, T>{.lower = {T{1}}, .upper = {T{-1}}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::smc({.lambda = T{1}, .k = T{1}, .b0 = T{1}}, static_cast<T>(1e-3), design::ActuatorRateLimits<1, T>{.upper = {runtime_inf<T>()}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::stsmc({.disturbance_bound = T{1}, .b0 = T{1}}, static_cast<T>(1e-3), design::ActuatorRateLimits<1, T>{.upper = {runtime_nan<T>()}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::adrc<2>({.bandwidth = T{10}, .observer_bandwidth = T{50}, .b0 = T{1}}, static_cast<T>(1e-3), design::ActuatorRateLimits<1, T>{.upper = {runtime_nan<T>()}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::smith_predictor(design::FOPDT{.K = T{1}, .tau = T{2}}, static_cast<T>(0.1), design::InputDelay<10>{static_cast<T>(0.5)}, design::SIMC{.tau_c = T{1}}, design::ActuatorRateLimits<1, T>{.upper = {runtime_nan<T>()}}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("a constexpr design's Law runs its move limit, and set_limits moves it; its Law's is the type's") {
        static_assert(kSlewed.limits.actuator_rate.lower(0) == -10.0 && kSlewed.limits.actuator_rate.upper(0) == 5.0);
        Law<kSlewed, float>::Tunable law;
        Law<kSlewed, float>          frozen;
        CHECK(within_ulps(law.step(10.0f, 0.0f), 0.05f));
        CHECK(within_ulps(frozen.step(-10.0f, 0.0f), -0.1f));
        CHECK(within_ulps(detail::Access::actuator_move(frozen).upper(0), 0.05f)); // 5 a second at T_s, a constant of the type
        auto lim = law.actuator_rate_limits();
        lim.upper = 50.0f; // 0.5 a tick
        REQUIRE(law.set_limits(lim));
        CHECK(within_ulps(law.step(10.0f, 0.0f), 0.55f));
    }
}

TEST_SUITE("SISO move limits in compositions") {
    TEST_CASE("a SwitchedController sets the move limit on every law and reads the active one's") {
        using PI = PIController<double>;
        using P = PController<double>;
        const PI                              pi{design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01)};
        const P                               p{design::pid(design::Parallel{.Kp = 2.0}, 0.01)};
        SwitchedController<PI, PI, P, double> sw{pi, pi, p};
        auto                                  lim = sw.actuator_rate_limits();
        CHECK(lim.upper[0] == damp::numeric_limits<double>::max());
        lim = {.lower = -10.0, .upper = 10.0}; // 0.1 a tick
        REQUIRE(sw.set_limits(lim));
        CHECK(sw.normal().actuator_rate_limits().upper[0] == 10.0);
        CHECK(sw.experiment().actuator_rate_limits().upper[0] == 10.0);
        CHECK(sw.backup().actuator_rate_limits().lower[0] == -10.0);
        CHECK(sw.actuator_rate_limits().upper[0] == 10.0);
        auto bad = lim;
        bad.upper = runtime_nan<double>();
        CHECK_FALSE(sw.set_limits(bad));
        CHECK(sw.backup().actuator_rate_limits().upper[0] == 10.0);

        // A law switched in tracks the last applied input: its first move is from it. The backup, a
        // P, has nothing to preload, so its own command, −20, is a move limit away.
        for (int k = 0; k < 30; ++k) {
            static_cast<void>(sw.step(10.0, 0.0));
        }
        const double before = sw.last_command();
        CHECK(within_ulps(before, 3.0, 64.0));
        sw.set_mode(SwitchMode::Backup);
        CHECK(within_ulps(sw.step(-10.0, 0.0), before - 0.1, 64.0));
    }

    TEST_CASE("a Cascade holds its outer law while the inner law's move is on its limit") {
        //! Readings held at 0, open loop: the outer PI's command, the inner P's reference, steps up
        //! and the inner command ramps at 0.01 a tick. The inner loop cannot follow, so the outer
        //! PI is told its command held at the last one that went out uncut and its integral holds.
        using PI = PIController<double>;
        const PI                outer{design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 0.01)};
        const PI                slewed_inner{design::pid(design::Parallel{.Kp = 10.0}, 0.01, moves(0.01, 0.01))};
        const PI                free_inner{design::pid(design::Parallel{.Kp = 10.0}, 0.01)};
        Cascade<PI, PI, double> held{outer, slewed_inner};
        Cascade<PI, PI, double> unheld{outer, free_inner};
        for (int k = 0; k < 50; ++k) {
            CHECK(within_ulps(held.step(1.0, 0.0, 0.0), 0.01 * (k + 1), 64.0, 1.0));
            static_cast<void>(unheld.step(1.0, 0.0, 0.0));
        }
        CHECK(std::abs(held.outer().i_term()) <= 64.0 * eps<double>());
        CHECK(unheld.outer().i_term() > 4.0);               // 50 ticks of Kᵢ·T_s·1
        CHECK(held.actuator_rate_limits().upper[0] == 1.0); // the inner law's, per second
    }

    TEST_CASE("a Smith predictor's move limit is its primary's, and back_calculate moves its primary's base") {
        auto smith = Smith<double>::make(moves(0.05, Smith<double>::Ts));
        CHECK(smith.actuator_rate_limits().upper[0] == 0.5); // per second, the primary's
        CHECK(smith.sample_time() == Smith<double>::Ts);
        CHECK(within_ulps(smith.step(100.0, 0.0), 0.05));
        smith.back_calculate(0.02);
        CHECK(within_ulps(smith.step(100.0, 0.0), 0.07));
        CHECK(within_ulps(detail::Access::commands_in_flight(smith)[detail::Access::ring_head(smith)], 0.07)); // the models run on the clamped command
    }
}
