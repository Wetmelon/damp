// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// What a law reads out beside its command (#590), on every family and on every store of a design:
// - saturated(): whether the last command is at a limit of the law's, its ActuatorLimits or its ActuatorRateLimits.
//   A law with a move limit has it only where it keeps the command it asked for (an LQ law's integrators) or the active
//   set of its last plan (an MPC): none pays a member for it.
// - i_term(): the integrators' share of an LQ law's command, a PID's i_term().

#include "damp/control.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using namespace damp::design;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;

constexpr ActuatorLimits     kBox{.lower = -1.0, .upper = 1.0};
constexpr ActuatorRateLimits kRate{.lower = -10.0, .upper = 10.0}; // 0.1 a tick

constexpr StateSpace  kPlant{.A = Matrix{{0.0, 1.0}, {0.0, -1.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr LQRCost     kCost{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0};
constexpr KalmanNoise kNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.1}}, .R = 1e-3};

// ---- the laws ---------------------------------------------------------------------------

constexpr auto kPid = pid(Parallel{.Kp = 2.0, .Ki = 4.0}, kTs, kBox);
constexpr auto kPidRate = pid(Parallel{.Kp = 2.0, .Ki = 4.0}, kTs, kBox, kRate);
constexpr auto kPidFree = pid(Parallel{.Kp = 2.0, .Ki = 4.0}, kTs);
constexpr auto kPr = pr({.Kp = 2.0, .Ki = 5.0, .frequency = 1.0, .bandwidth = 0.1}, kTs, kBox);
constexpr auto kLeadLag = lead_lag({.K = 2.0, .z = 5.0, .p = 20.0}, kTs, kBox);
constexpr auto kSmc = smc({.lambda = 10.0, .k = 5.0, .b0 = 1.0}, kTs, kBox);
constexpr auto kStsmc = stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, kTs, kBox);
constexpr auto kAdrc = adrc<2>({.bandwidth = 5.0, .observer_bandwidth = 20.0, .b0 = 1.0}, kTs, kBox);
constexpr auto kAdrcRate = adrc<2>({.bandwidth = 5.0, .observer_bandwidth = 20.0, .b0 = 1.0}, kTs, kBox, kRate);
constexpr auto kSmith = smith_predictor(FOPDT{.K = 1.0, .tau = 1.0}, kTs, InputDelay<4>{0.02}, SIMC{.tau_c = 0.1}, kBox);
constexpr auto kPrefilter = prefilter(kPid, lowpass_1st({.cutoff = 2.0}, kTs));
constexpr auto kSeries = series(kPidFree, lowpass_1st({.cutoff = 20.0}, kTs), kBox);

constexpr auto kLqr = state_feedback(kPlant, kTs, kCost, kBox);
constexpr auto kLqrRate = state_feedback(kPlant, kTs, kCost, kBox, kRate);
constexpr auto kLqi = state_feedback(kPlant, kTs, kCost, IntegralAction{.Q = 80.0}, kBox);
constexpr auto kLqiRate = state_feedback(kPlant, kTs, kCost, IntegralAction{.Q = 80.0}, kBox, kRate);
constexpr auto kLqg = state_feedback(kPlant, kTs, kCost, kNoise, TrackedOutputs{}, kBox);
constexpr auto kLqgRate = state_feedback(kPlant, kTs, kCost, kNoise, TrackedOutputs{}, kBox, kRate);
constexpr auto kLqgDist = state_feedback(kPlant, kTs, kCost, kNoise, InputDisturbance{.walk = 1.0}, kBox);
constexpr auto kLqgi = state_feedback(kPlant, kTs, kCost, kNoise, IntegralAction{.Q = 80.0}, kBox);
constexpr auto kLqgiRate = state_feedback(kPlant, kTs, kCost, kNoise, IntegralAction{.Q = 80.0}, kBox, kRate);

constexpr auto kMpc = mpc<10, 3>(kPlant, kTs, MPCCost{.Qy = 100.0, .Rdu = 0.01}, TrackedOutputs{}, kBox);
constexpr auto kMpcRate = mpc<10, 3>(kPlant, kTs, MPCCost{.Qy = 100.0, .Rdu = 0.01}, TrackedOutputs{}, kBox, kRate);
constexpr auto kMpcFilter = mpc<10, 3>(kPlant, kTs, MPCCost{.Qy = 100.0, .Rdu = 0.01}, kNoise, InputDisturbance{.walk = 1.0}, kBox, kRate);

template<typename L>
concept ReadsSaturation = requires(const L& law) { { law.saturated() } -> damp::same_as<bool>; };

template<typename L>
concept ReadsIntegral = requires(const L& law) { law.i_term(); };

// A law with a move limit that keeps no record of the command it asked for has none, and neither has an LQR that keeps no command.
static_assert(ReadsSaturation<Law<kPid, float>> && ReadsSaturation<Law<kPid, float>::Tunable> && ReadsSaturation<Law<kPidFree, float>>);
static_assert(!ReadsSaturation<Law<kPid, float>::Dense> && !ReadsSaturation<Law<kPidRate, float>> && !ReadsSaturation<Law<kPidRate, float>::Tunable>);
static_assert(!ReadsSaturation<Law<kLqr, float>> && !ReadsSaturation<Law<kLqrRate, float>> && !ReadsSaturation<Law<kLqgRate, float>>);
static_assert(ReadsSaturation<Law<kAdrc, float>::Dense> && !ReadsSaturation<Law<kAdrcRate, float>>);
static_assert(ReadsSaturation<Law<kLqiRate, float>> && ReadsSaturation<Law<kLqiRate, float>::Tunable> && ReadsSaturation<Law<kLqiRate, float>::Dense>);
static_assert(ReadsIntegral<Law<kLqi, float>> && ReadsIntegral<Law<kLqgi, float>::Dense> && !ReadsIntegral<Law<kLqr, float>> && !ReadsIntegral<Law<kLqg, float>>);

/** @brief @p check on each store of the design: Law, ::Tunable, and ::Dense. */
template<const auto& Res, typename T, typename Check>
constexpr bool on_each_store(const Check& check) {
    return check(Law<Res, T>{}) && check(typename Law<Res, T>::Tunable{}) && check(typename Law<Res, T>::Dense{damp::as<T>(Res)});
}

/** @brief The law's command at the reference @p r and a plant at rest at 0: on a reading, or on the state. */
template<typename T, typename L>
constexpr T tick(L& law, T r) {
    if constexpr (requires { law.step(r, ColVec<2, T>{}); }) {
        return law.step(r, ColVec<2, T>{});
    } else {
        return law.step(r, T{0});
    }
}

/**
 * @brief A law of the box ±1 without a move limit: false at rest and on a command inside the box, true on one the
 *        box cut, on both ends, and of the input tracked after a track
 */
struct BoxLaw {
    template<typename L>
    constexpr bool operator()(L law) const {
        if constexpr (!ReadsSaturation<L>) {
            return true; // a ::Dense SISO law
        } else {
            using T = damp::remove_cvref_t<decltype(law.last_command())>;
            bool ok = !law.saturated();
            ok = ok && damp::abs(tick(law, static_cast<T>(0.01))) < T{1} && !law.saturated();
            ok = ok && tick(law, T{1000}) == T{1} && law.saturated();
            law.reset();
            ok = ok && !law.saturated();
            ok = ok && tick(law, T{-1000}) == T{-1} && law.saturated();
            return ok;
        }
    }
};

template<const auto& Res>
constexpr bool box_law_holds() {
    return on_each_store<Res, float>(BoxLaw{}) && on_each_store<Res, double>(BoxLaw{});
}

constexpr auto kEsc = esc({.dither_amplitude = 0.05, .dither_omega = 100.0, .gain = 1e-9, .lowpass_omega = 0.0}, 1e-3, ActuatorLimits{.lower = -0.05, .upper = 0.04});
constexpr auto kLoops = cascade(pid(Parallel{.Kp = 1.0, .Ki = 1.0}, kTs), kPid);
constexpr auto kTable = schedule({0.0, 1.0}, [](double p) { return pid(Parallel{.Kp = 1.0 + p, .Ki = 2.0}, kTs, kBox); });
constexpr auto kTwo = state_feedback(
    StateSpace{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}}, kTs, LQRCost{.Q = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .R = Matrix{{1.0, 0.0}, {0.0, 1.0}}},
    IntegralAction{.Q = Matrix{{10.0, 0.0}, {0.0, 10.0}}}, IntegralLimits{.lower = {-0.5, -0.25}, .upper = {0.5, 0.25}}
);

/** @brief The measurement of a law on a plant at rest at 0: the state of one that measures it, else a reading. */
template<typename L, typename T>
constexpr auto state_or_reading() {
    if constexpr (requires(L& law) { law.step(T{0}, ColVec<2, T>{}); }) {
        return ColVec<2, T>{};
    } else {
        return T{0};
    }
}

/** @brief @p check(law) on each store of the design, a check that asserts itself. */
template<const auto& Res, typename T, typename Check>
void on_stores(const Check& check) {
    check(Law<Res, T>{});
    check(typename Law<Res, T>::Tunable{});
    check(typename Law<Res, T>::Dense{damp::as<T>(Res)});
}

} // namespace

TEST_SUITE("Law readouts") {
    TEST_CASE("saturated(): a command at an end of the law's box, on every family, at compile time and at run time") {
        static_assert(box_law_holds<kPid>() && box_law_holds<kPr>() && box_law_holds<kLeadLag>());
        static_assert(box_law_holds<kAdrc>() && box_law_holds<kLqi>() && box_law_holds<kLqgi>());
        CHECK(box_law_holds<kPid>());
        CHECK(box_law_holds<kPr>());
        CHECK(box_law_holds<kLeadLag>());
        CHECK(box_law_holds<kAdrc>());
        CHECK(box_law_holds<kSmith>());
        const auto sliding = [](auto law) { // no small command to compare: on the end where it is on the end
            using T = decltype(law.last_command());
            CHECK_FALSE(law.saturated());
            CHECK(law.step(T{1000}, T{0}) == T{1});
            CHECK(law.saturated());
            for (int k = 0; k < 5; ++k) {
                const T u = law.step(T{0}, T{0});
                CHECK(law.saturated() == (damp::abs(u) == T{1}));
            }
        };
        sliding(Law<kSmc, float>{});
        sliding(Law<kSmc, double>::Tunable{});
        sliding(Law<kStsmc, float>::Tunable{});
        sliding(Law<kStsmc, double>{});
        CHECK(box_law_holds<kSeries>());
        CHECK(box_law_holds<kLqi>());
        CHECK(box_law_holds<kLqg>());
        CHECK(box_law_holds<kLqgDist>());
        CHECK(box_law_holds<kLqgi>());
    }

    TEST_CASE_TEMPLATE("saturated(): a move limit's cut, on an LQ law with integrators and on an MPC", T, float, double) {
        const auto check = [](auto law) {
            // From rest, 0.1 a tick up to the box: cut by the move limit alone on the first 9 ticks, then by the box.
            const T up = static_cast<T>(0.1);
            T       last{0};
            for (int k = 1; k <= 12; ++k) {
                const T u = tick(law, T{1000});
                CHECK(within_ulps(u, damp::min(last + up, T{1}), T{64}, T{1}));
                CHECK(law.saturated());
                last = u;
            }
            law.reset();
            CHECK_FALSE(law.saturated());
            const T u = tick(law, static_cast<T>(1e-4)); // a move inside the limit
            CHECK(damp::abs(u) > T{0});
            CHECK(damp::abs(u) < up);
            CHECK_FALSE(law.saturated());
            law.track(static_cast<T>(0.3), T{0}, state_or_reading<decltype(law), T>());
            CHECK_FALSE(law.saturated());
        };
        on_stores<kLqiRate, T>(check);
        on_stores<kLqgiRate, T>(check);
        on_stores<kMpcRate, T>(check);
        on_stores<kMpcFilter, T>(check);
        static_assert(ReadsSaturation<Law<kMpcRate, T>>);
    }

    TEST_CASE_TEMPLATE("saturated(): an MPC's box, a switch, an extremum seeker, a cascade, and a table", T, float, double) {
        CHECK(box_law_holds<kMpc>());
        CHECK(box_law_holds<kPrefilter>());

        SwitchedController<Law<kPid, T>, Law<kPid, T>, Law<kPid, T>, T> sw{{}, {}, {}};
        static_assert(!ReadsSaturation<SwitchedController<Law<kPid, T>, Law<kPidRate, T>, Law<kPid, T>, T>>);
        CHECK(BoxLaw{}(sw));

        // The dither alone, ±0.05, is cut at the upper end, 0.04.
        Law<kEsc, T> seeker{};
        bool         reached = false;
        for (int k = 0; k < 100; ++k) {
            const T u = seeker.step(T{0});
            CHECK(seeker.saturated() == (u == static_cast<T>(0.04) || u == static_cast<T>(-0.05)));
            reached = reached || seeker.saturated();
        }
        CHECK(reached);

        Law<kLoops, T> loops{};
        CHECK_FALSE(loops.saturated());
        CHECK(loops.step(T{1000}, T{0}, T{0}) == T{1}); // the inner law's box
        CHECK(loops.saturated());
        CHECK(loops.inner().saturated());

        Law<kTable, T> table{};
        CHECK_FALSE(table.saturated());
        CHECK(table.step(T{1000}, T{0}) == T{1});
        CHECK(table.saturated());
    }

    TEST_CASE_TEMPLATE("saturated() after a back_calculate: the command's on a SISO law and an ADRC, the input reported on an LQ law", T, float, double) {
        const T    half = static_cast<T>(0.5);
        const auto check = [&](auto law, bool kept) {
            static_cast<void>(tick(law, T{1000}));
            CHECK(law.saturated());
            law.back_calculate(half); // a tighter clamp after the law
            CHECK(law.saturated() == kept);
            CHECK(law.saturated() == (law.last_command() == T{1})); // what it says, it says of last_command()
        };
        check(Law<kPid, T>{}, true);
        check(Law<kAdrc, T>{}, true);
        check(Law<kLqi, T>{}, false);
        check(Law<kLqg, T>{}, false);
        check(Law<kMpc, T>{}, false);

        Law<kLqiRate, T> rated{}; // it keeps the command it asked for: a report that cut it counts, and one that is the command does not
        const T          u = tick(rated, static_cast<T>(1e-4));
        rated.back_calculate(u);
        CHECK_FALSE(rated.saturated());
        rated.back_calculate(u / T{2});
        CHECK(rated.saturated());
    }

    TEST_CASE_TEMPLATE("i_term() on an LQ law with integral action is −K_ξ·ξ, what its IntegralLimits bound", T, float, double) {
        const auto check = [](auto law) {
            CHECK(law.i_term() == T{0});
            T sum{0}; // Ts·Σ e over the ticks before the last: ξ, at rest on a plant that does not move
            for (int k = 0; k < 5; ++k) {
                static_cast<void>(tick(law, static_cast<T>(0.01)));
                CHECK(within_ulps(law.i_term(), static_cast<T>(-kLqi.K(0, 2)) * sum, T{16}, static_cast<T>(0.01)));
                sum += static_cast<T>(kTs) * static_cast<T>(0.01);
            }
            static_assert(damp::is_same_v<decltype(law.i_term()), T>); // a number with one input, as last_command()
        };
        on_stores<kLqi, T>(check);

        // Two inputs: an entry per input, held in the limits.
        const auto two = [](auto law) {
            for (int k = 0; k < 400; ++k) {
                static_cast<void>(law.step(ColVec{T{1}, T{-1}}, ColVec<2, T>{}));
            }
            const ColVec<2, T> w = law.i_term();
            CHECK(w(0) == doctest::Approx(0.5).epsilon(1e-5));
            CHECK(w(1) == doctest::Approx(-0.25).epsilon(1e-5));
        };
        on_stores<kTwo, T>(two);
        static_assert([] {
            Law<kLqi, T> law{};
            static_cast<void>(tick(law, static_cast<T>(0.01)));
            static_cast<void>(tick(law, static_cast<T>(0.01)));
            return law.i_term() > T{0};
        }());
    }
}
