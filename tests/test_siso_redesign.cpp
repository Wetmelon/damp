// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_siso_redesign.cpp
 * @brief set_gains(res) on every SISO law (#558): a redesign in mid-run keeps the limits and the
 *        memory and runs as a law built from it, and one the law refuses changes nothing
 *
 * test_contract.cpp asserts at compile time which spellings take a redesign.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/handover.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTs = 1e-3;

// Each pair is a design and a redesign at the same period, of other gains and other limits.
constexpr design::ActuatorLimits     kBox{.lower = {-1.5}, .upper = {1.5}};
constexpr design::ActuatorLimits     kWide{.lower = {-9.0}, .upper = {9.0}};
constexpr design::ActuatorRateLimits kSlew{.lower = {-300.0}, .upper = {300.0}};

constexpr auto kPi1 = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, kBox);
constexpr auto kPi2 = design::pid(design::Parallel{.Kp = 1.0, .Ki = 30.0}, kTs, kWide);
constexpr auto kPr1 = design::pr({.Kp = 0.5, .Ki = 20.0, .frequency = 50.0, .bandwidth = 5.0}, kTs, design::Harmonics{{1, 5}}, kBox, kSlew, design::Handover{.fade_time = 0.01});
constexpr auto kPr2 = design::pr({.Kp = 0.8, .Ki = 60.0, .frequency = 49.0, .bandwidth = 3.0}, kTs, design::Harmonics{{1, 5}}, kWide, design::Handover{.fade_time = 0.05});
// The last section's pole is at z = 0, so a track() reaches the next command through the handover's fade alone.
constexpr auto kLead1 = design::lead_lag({.K = 2.0, .z = 100.0, .p = 2.0 / kTs}, kTs, kBox, kSlew, design::Handover{.fade_time = 0.01});
constexpr auto kLead2 = design::lead_lag({.K = 3.0, .z = 40.0, .p = 2.0 / kTs}, kTs, kWide, design::Handover{.fade_time = 0.05});
constexpr auto kTwo1 = design::lead_lag({.phase_boost = 35.0, .crossover = 20.0, .dc_gain_boost = 10.0}, kTs, kBox);
constexpr auto kTwo2 = design::lead_lag({.phase_boost = 50.0, .crossover = 35.0, .dc_gain_boost = 4.0}, kTs, kWide);
constexpr auto kSmc1 = design::smc({.lambda = 20.0, .k = 1.0, .b0 = 1.0, .phi = 20.0}, kTs, kBox, kSlew);
constexpr auto kSmc2 = design::smc({.lambda = 35.0, .k = 2.0, .b0 = 1.5, .phi = 30.0}, kTs, kWide);
constexpr auto kStsmc1 = design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, kTs, kBox, kSlew);
constexpr auto kStsmc2 = design::stsmc({.disturbance_bound = 6.0, .b0 = 2.0, .lambda = 9.0}, kTs, kWide);
constexpr auto kEsc1 = design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * kPi * 40.0, .gain = 60.0, .lowpass_omega = 50.0}, kTs, kBox);
constexpr auto kEsc2 = design::esc({.dither_amplitude = 0.03, .dither_omega = 2.0 * kPi * 50.0, .gain = 90.0, .lowpass_omega = 70.0}, kTs, kWide);
constexpr auto kEscTurned = design::esc({.dither_amplitude = 0.03, .dither_omega = 2.0 * kPi * 50.0, .gain = 90.0, .type = ExtremumType::Minimize, .lowpass_omega = 70.0, .u_init = 0.2, .demodulation_phase = 23.0}, kTs);
constexpr auto kRep1 = design::repetitive<32>({.frequency = 50.0, .gain = 0.5, .q = 0.95}, kTs, design::BinomialFilter{.half_width = 2}); // N = 20
constexpr auto kRep2 = design::repetitive<64>({.frequency = 40.0, .gain = 0.8, .q = 0.9, .lead = 2.0 * kTs}, kTs, design::BinomialFilter<8>{});

static_assert(kPi1.success && kPi2.success && kPr1.success && kPr2.success && kLead1.success && kLead2.success && kTwo1.success && kTwo2.success);
static_assert(kSmc1.success && kSmc2.success && kStsmc1.success && kStsmc2.success && kEsc1.success && kEsc2.success && kEscTurned.success && kRep1.success && kRep2.success);

// ---- each law's tick ------------------------------------------------------------------------

/** @brief One tick on made-up signals that reach the limits now and then; an optimizer's on its own objective, a peak at u = 0.6. */
template<typename T>
constexpr auto kTick = [](auto& law, int k) -> T {
    const auto r = static_cast<T>(std::sin(0.05 * k));
    const auto y = static_cast<T>((0.6 * std::sin(0.031 * k)) + 0.1);
    if constexpr (requires { law.input(); }) {
        const T miss = law.input() - static_cast<T>(0.6);
        return law.step(-miss * miss);
    } else if constexpr (requires { law.step(r, y); }) {
        return law.step(r, y);
    } else {
        return law.step(r - y);
    }
};

/** @brief The same tick with another source driving the plant. */
template<typename T>
constexpr auto kTrack = [](auto& law, int k) {
    const auto u = static_cast<T>(0.7);
    const auto r = static_cast<T>(std::sin(0.05 * k));
    const auto y = static_cast<T>(0.1);
    if constexpr (requires { law.input(); }) {
        law.track(u);
    } else if constexpr (requires { law.track(u, r, y); }) {
        law.track(u, r, y);
    } else {
        law.track(u, r - y);
    }
};

/** @brief The largest difference between @p a's and @p b's commands over ticks @p from to @p to, a track() among them, relative to 1 + |the command|. */
template<typename T, typename A, typename B>
double worst(A& a, B& b, int from, int to) {
    double out = 0.0;
    for (int k = from; k < to; ++k) {
        if (k == from + 20) {
            kTrack<T>(a, k);
            kTrack<T>(b, k);
            continue;
        }
        const T ua = kTick<T>(a, k);
        const T ub = kTick<T>(b, k);
        out = std::max(out, std::abs(static_cast<double>(ua) - static_cast<double>(ub)) / (1.0 + std::abs(static_cast<double>(ub))));
    }
    return out;
}

/** @brief Two objects running one law round apart by a few ulps a tick, which a resonator or an integrator carries on. */
template<typename T>
constexpr double kTol = 1024.0 * static_cast<double>(eps<T>());

// ---- what a refused redesign must leave ------------------------------------------------------

template<typename T>
std::array<T, 7> fields(const design::PIDGains<T>& g) {
    return {g.Kp, g.Ki, g.Kd, g.Tf, g.b, g.c, g.tracking_time};
}
template<typename T>
std::array<T, 5> fields(const design::PRGains<T>& g) {
    return {g.Kp, g.Ki, g.frequency, g.bandwidth, g.tracking_time};
}
template<typename T, size_t NS>
std::array<T, 3 * NS> fields(const damp::array<design::LeadLagGains<T>, NS>& g) {
    std::array<T, 3 * NS> out{};
    for (size_t i = 0; i < NS; ++i) {
        out[3 * i] = g[i].K;
        out[(3 * i) + 1] = g[i].z;
        out[(3 * i) + 2] = g[i].p;
    }
    return out;
}
template<typename T>
std::array<T, 4> fields(const design::SMCGains<T>& g) {
    return {g.lambda, g.k, g.b0, g.phi};
}
template<typename T>
std::array<T, 6> fields(const design::STSMCGains<T>& g) {
    return {g.k1, g.k2, g.b0, g.lambda, g.k_lin, g.phi};
}
template<typename T>
std::array<T, 5> fields(const design::ESCGains<T>& g) {
    return {g.dither_amplitude, g.dither_omega, g.gain, g.highpass_omega, g.lowpass_omega};
}
template<typename T, size_t M>
std::array<T, 7> fields(const design::RepetitiveGains<T, M>& g) {
    return {static_cast<T>(g.period), g.gain, g.q_filter, static_cast<T>(g.lead_samples), static_cast<T>(g.q_half), (g.q_half > 0) ? g.q_side[0] : T{0}, (g.q_half > 1) ? g.q_side[1] : T{0}};
}

/** @brief The limits of @p law as numbers: the command's box, or none. */
template<typename L>
auto limits_of(const L& law) {
    if constexpr (requires { law.actuator_limits(); }) {
        return std::array{law.actuator_limits().lower[0], law.actuator_limits().upper[0]};
    } else {
        return std::array<int, 0>{};
    }
}

/** @brief The part of @p law's memory it reports beside its last command. */
template<typename T, typename L>
T memory_of(const L& law) {
    if constexpr (requires { law.integral_state(); }) {
        return law.integral_state();
    } else if constexpr (requires { law.resonant(); }) {
        return law.resonant();
    } else if constexpr (requires { law.gradient(); }) {
        return law.optimum() + law.gradient();
    } else if constexpr (requires { law.i_term(); }) {
        return law.i_term();
    } else {
        return T{0};
    }
}

/** @brief @p bad is refused in mid-run with nothing changed: the gains, valid(), and the commands from the next on are those of the law it was not offered to. */
template<typename T, typename L, typename R>
void refuses(const L& running, const R& bad) {
    L law = running;
    L twin = running;
    CHECK_FALSE(law.set_gains(bad));
    CHECK(law.valid());
    CHECK(law.last_command() == twin.last_command());
    CHECK((fields(law.gains()) == fields(twin.gains())));
    CHECK((limits_of(law) == limits_of(twin)));
    CHECK(worst<T>(law, twin, 100, 160) <= kTol<T>);
}

/** @brief One spelling, @p at_start, of a law of the design it starts on, and the redesign @p res; @p spoil makes a gain NaN. */
template<typename T, typename Dense, typename L, typename R, typename Spoil>
void check_spelling(const L& at_start, const R& res, Spoil spoil) {
    L law = at_start;
    REQUIRE(law.valid());
    for (int k = 0; k < 100; ++k) {
        (void)kTick<T>(law, k);
    }
    const L running = law;

    // The memory stays: the law runs on as its twin given the gains alone, from the same last command.
    REQUIRE(law.set_gains(res)); // in the design's scalar, double
    CHECK(law.last_command() == running.last_command());
    CHECK(memory_of<T>(law) == memory_of<T>(running));
    CHECK((limits_of(law) == limits_of(running)));
    Dense fresh{damp::as<T>(res)};
    CHECK((fields(law.gains()) == fields(fresh.gains())));
    if constexpr (requires { law.set_gains(damp::as<T>(res).gains); }) {
        L twin = running;
        REQUIRE(twin.set_gains(damp::as<T>(res).gains));
        L      on = law;
        double off = 0.0;
        for (int k = 100; k < 200; ++k) { // no track: the fade is the design's, not the gains'
            const T a = kTick<T>(on, k);
            const T b = kTick<T>(twin, k);
            off = std::max(off, std::abs(static_cast<double>(a) - static_cast<double>(b)) / (1.0 + std::abs(static_cast<double>(b))));
        }
        CHECK(off <= kTol<T>);
    }

    // From the same memory, at rest, it is the law built from the redesign, a handover included, inside the limits it kept.
    law.reset();
    if constexpr (requires { fresh.set_limits(law.actuator_limits()); }) {
        REQUIRE(fresh.set_limits(law.actuator_limits()));
        if constexpr (requires { law.actuator_rate_limits(); }) {
            REQUIRE(fresh.set_limits(law.actuator_rate_limits()));
        }
        fresh.reset();
    }
    CHECK(worst<T>(law, fresh, 0, 100) <= kTol<T>);

    auto failed = res;
    failed.success = false;
    failed.status = design::DesignStatus::invalid_parameter;
    auto slower = res;
    slower.Ts = 2.0 * res.Ts;
    auto spoiled = res;
    spoil(spoiled, damp::test::runtime_nan<double>());
    refuses<T>(running, failed);
    refuses<T>(running, slower);
    refuses<T>(running, spoiled);
}

/** @brief The ::Tunable and the ::Dense of @p Res take @p Next, and a law with no design starts on it as one built from it. */
template<const auto& Res, const auto& Next, typename T, typename Spoil>
void check_redesign(Spoil spoil) {
    using Dense = typename Law<Res, T>::Dense;
    using NextDense = typename Law<Next, T>::Dense;
    check_spelling<T, NextDense>(typename Law<Res, T>::Tunable{}, Next, spoil);
    check_spelling<T, NextDense>(Dense{damp::as<T>(Res)}, Next, spoil);

    Dense idle{};
    REQUIRE_FALSE(idle.valid());
    auto failed = Res;
    failed.success = false;
    CHECK_FALSE(idle.set_gains(failed));
    CHECK_FALSE(idle.valid());
    REQUIRE(idle.set_gains(Res));
    CHECK(idle.valid());
    Dense built{damp::as<T>(Res)};
    CHECK((limits_of(idle) == limits_of(built)));
    CHECK(worst<T>(idle, built, 0, 100) <= kTol<T>);
}

} // namespace

TEST_SUITE("SISO redesign at run time") {
    TEST_CASE_TEMPLATE("set_gains(res) installs a redesign in mid-run on every SISO law, and refuses one with nothing changed (#558)", T, float, double) {
        check_redesign<kPi1, kPi2, T>([](auto& d, double nan) { d.gains.Kp = nan; });
        check_redesign<kPr1, kPr2, T>([](auto& d, double nan) { d.gains.Kp = nan; });
        check_redesign<kLead1, kLead2, T>([](auto& d, double nan) { d.gains[0].K = nan; });
        check_redesign<kTwo1, kTwo2, T>([](auto& d, double nan) { d.gains[1].z = nan; });
        check_redesign<kSmc1, kSmc2, T>([](auto& d, double nan) { d.gains.k = nan; });
        check_redesign<kStsmc1, kStsmc2, T>([](auto& d, double nan) { d.gains.k2 = nan; });
        check_redesign<kEsc1, kEsc2, T>([](auto& d, double nan) { d.gains.gain = nan; });
        check_redesign<kRep1, kRep2, T>([](auto& d, double nan) { d.gains.gain = nan; });
    }

    TEST_CASE_TEMPLATE("a PR law refuses a redesign at other harmonics, and takes one where it has no design (#558)", T, float, double) {
        auto other = kPr2;
        other.harmonics[1] = 7;
        typename Law<kPr1, T>::Dense law{damp::as<T>(kPr1)};
        for (int k = 0; k < 100; ++k) {
            (void)kTick<T>(law, k);
        }
        refuses<T>(law, other);
        refuses<T>(typename Law<kPr1, T>::Tunable{}, other);
        typename Law<kPr1, T>::Dense idle{};
        REQUIRE(idle.set_gains(other));
        CHECK(idle.harmonics()[1] == 7);
    }

    TEST_CASE_TEMPLATE("an extremum seeker takes a redesign's direction, demodulation phase, and starting point, its optimum kept (#558)", T, float, double) {
        typename Law<kEsc1, T>::Dense law{damp::as<T>(kEsc1)};
        for (int k = 0; k < 300; ++k) {
            (void)kTick<T>(law, k);
        }
        const T sought = law.optimum();
        REQUIRE(sought != T{0});
        REQUIRE(law.set_gains(kEscTurned));
        CHECK(law.optimum() == sought);

        typename Law<kEscTurned, T>::Dense built{damp::as<T>(kEscTurned)};
        REQUIRE(built.set_limits(law.actuator_limits(), law.optimum_limits()));
        law.reset();
        CHECK(law.optimum() == static_cast<T>(0.2));
        CHECK(worst<T>(law, built, 0, 200) <= kTol<T>);

        auto spoiled = kEscTurned; // the design's own fields are checked with its gains: all of it, or nothing
        spoiled.demodulation_phase = damp::test::runtime_nan<double>();
        refuses<T>(law, spoiled);
    }

    TEST_CASE_TEMPLATE("a ::Tunable refuses a redesign with a term its design left out, which ::Dense takes (#558)", T, float, double) {
        static constexpr auto kRelay = design::smc({.lambda = 20.0, .k = 1.0, .b0 = 1.0}, kTs);
        static constexpr auto kNoFilter = design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * kPi * 40.0, .gain = 60.0}, kTs);
        constexpr auto        kLinear = design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0, .k_lin = 1.0}, kTs);
        refuses<T>(typename Law<kRelay, T>::Tunable{}, kSmc2);
        refuses<T>(typename Law<kStsmc1, T>::Tunable{}, kLinear);
        refuses<T>(typename Law<kNoFilter, T>::Tunable{}, kEsc2);
        CHECK(typename Law<kRelay, T>::Dense{damp::as<T>(kRelay)}.set_gains(kSmc2));
        CHECK(typename Law<kStsmc1, T>::Dense{damp::as<T>(kStsmc1)}.set_gains(kLinear));
        CHECK(typename Law<kNoFilter, T>::Dense{damp::as<T>(kNoFilter)}.set_gains(kEsc2));
    }

    TEST_CASE_TEMPLATE("a repetitive controller refuses a redesign past its buffer or its filter's taps (#558)", T, float, double) {
        typename Law<kRep1, T>::Tunable law{}; // 32 samples, 2 taps a side
        for (int k = 0; k < 100; ++k) {
            (void)kTick<T>(law, k);
        }
        refuses<T>(law, design::repetitive({.frequency = 25.0}, kTs));                                          // N = 40
        refuses<T>(law, design::repetitive({.frequency = 50.0}, kTs, design::BinomialFilter{.half_width = 3})); // 3 taps
        CHECK(law.set_gains(design::repetitive({.frequency = 40.0}, kTs)));                                     // N = 25, a scalar Q
        CHECK(law.gains().period == 25);
        CHECK(law.gains().q_half == 0);
    }
}
