// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_three_level.cpp
 * @brief Tests of power::ThreeLevelLegs against the circuits of the NPC, the T-type, and the ANPC leg.
 */

#include <cmath>
#include <cstddef>
#include <cstdlib>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/modulation.hpp"
#include "damp/power/three_level.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "leg_circuit.hpp"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;
using namespace damp::test;

namespace {

constexpr double kVdc = 800.0;
constexpr double kHalf = 400.0;
constexpr double kPi = numbers::pi_v<double>;

enum class Topology : uint8_t { NPC,
                                TType,
                                ANPC };
constexpr Topology kTopologies[] = {Topology::NPC, Topology::TType, Topology::ANPC};

/// The leg's gates from its two timer channels, wired as the header's table says: T5 with S3 and T6 with S2.
Gates wired(Topology t, const ComplementaryPair& s1_s3, const ComplementaryPair& s2_s4) {
    Gates g{s1_s3.high, s2_s4.high, s1_s3.low, s2_s4.low, false, false};
    if (t == Topology::ANPC) {
        g[4] = s1_s3.low;
        g[5] = s2_s4.high;
    }
    return g;
}

LegState solve(Topology t, const Gates& g) {
    return t == Topology::NPC ? solve(kNPCLeg, g) : t == Topology::TType ? solve(kTTypeLeg, g)
                                                                         : solve(kANPCLeg, g);
}

/// The gates while the two channels rest, S1 and S2 as given.
Gates resting(Topology t, bool s1, bool s2) {
    return wired(t, ComplementaryPair{s1}, ComplementaryPair{s2});
}

/// The gates on in both states, which is what a dead time between them leaves on.
Gates common(const Gates& a, const Gates& b) {
    Gates g{};
    for (size_t k = 0; k < g.size(); ++k) {
        g[k] = a[k] && b[k];
    }
    return g;
}

/// What a leg does over one period, from the gates of its circuit.
struct LegPeriod {
    double level{};   ///< The output's average from the midpoint, over V_dc/2
    double at_mid{};  ///< The share of the period the output spends at the midpoint
    bool   shorted{}; ///< A rail was tied to another at some instant
};

LegPeriod run_period(Topology t, double d1, double d2, double i, double blanking = 0.0) {
    constexpr int     n = 2000;
    const int         wait = static_cast<int>(std::lround(blanking * n));
    LegPeriod         out{};
    ComplementaryPair s1{d1 >= 1.0};
    ComplementaryPair s2{d2 >= 1.0};
    for (int k = 0; k < 2 * n; ++k) { // the first period settles the gate driver
        const double c = carrier((static_cast<double>(k % n) + 0.5) / n);
        s1.step(d1 > c, wait);
        s2.step(d2 > c, wait);
        const LegState s = solve(t, wired(t, s1, s2));
        out.shorted = out.shorted || s.shorted;
        if (k >= n) {
            const int level = i >= 0.0 ? s.out : s.in;
            out.level += static_cast<double>(level - 1) / n;
            out.at_mid += (level == 1 ? 1.0 : 0.0) / n;
        }
    }
    return out;
}

/// The current all the legs draw out of the midpoint over a period, from their gates.
template<size_t N>
double midpoint_draw(const ColVec<2 * N>& duties, const ColVec<N>& i) {
    double draw = 0.0;
    for (size_t k = 0; k < N; ++k) {
        draw += run_period(Topology::NPC, duties[k], duties[N + k], i[k]).at_mid * i[k];
    }
    return draw;
}

/// Three phases at the phase voltage M·V_dc/2, with SVPWM's zero sequence, and the currents φ behind them.
struct Phases {
    ColVec<3> v{};
    ColVec<3> i{};
};
Phases phases_at(double theta, double M, double phi, double amps) {
    const AlphaBeta v_ab{.alpha = M * kHalf * std::cos(theta), .beta = M * kHalf * std::sin(theta)};
    const ColVec<3> v = inverse_clarke_transform(v_ab);
    const double    v0 = modulation_zero_sequence(v, v_ab, kVdc, PWMScheme::SVPWM);
    return {
        .v = ColVec{v[0] + v0, v[1] + v0, v[2] + v0},
        .i = inverse_clarke_transform(AlphaBeta{.alpha = amps * std::cos(theta - phi), .beta = amps * std::sin(theta - phi)}),
    };
}

/**
 * Runs the two capacitors of a three-phase converter's bus from a midpoint off by @p start of V_dc/2, and returns the
 * average error over the last line cycle. With @p held the load's neutral is at the midpoint, and the current loops hold
 * each leg's own voltage: they scale each command until the leg applies it from the half of the bus it uses.
 */
double midpoint_after(const NeutralPointBalance<double>& balance, double M, double phi, double start, bool held) {
    constexpr double                C = 470e-6;
    constexpr double                Ts = 50e-6;
    constexpr int                   cycle = 400; // 50 Hz
    const ThreeLevelLegs<3, double> legs{.balance = balance};
    double                          v_mid = kHalf * (1.0 + start);
    double                          error = 0.0;
    for (int k = 0; k < 15 * cycle; ++k) {
        auto [v, i] = phases_at(2.0 * kPi * k / cycle, M, phi, 20.0);
        if (held) {
            for (size_t x = 0; x < 3; ++x) {
                v[x] *= kHalf / (v[x] > 0.0 ? kVdc - v_mid : v_mid);
            }
        }
        const auto out = legs.modulate(v, {.i = i, .v_dc = kVdc, .v_mid = v_mid});
        double     draw = 0.0;
        for (size_t x = 0; x < 3; ++x) {
            draw += (out.duties[3 + x] - out.duties[x]) * i[x]; // in O, S2 is on and S1 is off
        }
        v_mid = damp::clamp(v_mid - (Ts * draw / (2.0 * C)), 1.0, kVdc - 1.0);
        error += (k >= 14 * cycle) ? ((v_mid / kHalf) - 1.0) / cycle : 0.0;
    }
    return error;
}

} // namespace

TEST_SUITE("Three-level legs") {

    TEST_CASE("the circuits short the bus in the states that the application notes call destructive") {
        // Semikron Danfoss AN 11-001, Fig. 6 and Fig. 7, each state by its closed switches
        for (unsigned bits = 0; bits < 16; ++bits) {
            CAPTURE(bits);
            const Gates g{(bits & 1U) != 0, (bits & 2U) != 0, (bits & 4U) != 0, (bits & 8U) != 0, false, false};
            // NPC: T1/T2/T3 shorts the upper half, T2/T3/T4 the lower one, and all four both
            CHECK(solve(Topology::NPC, g).shorted == ((g[0] && g[1] && g[2]) || (g[1] && g[2] && g[3])));
            // T-type: every state but all off, one alone, and two adjacent ones
            const bool allowed = bits == 0b0000 || bits == 0b0001 || bits == 0b0010 || bits == 0b0100 || bits == 0b1000 || bits == 0b0011 || bits == 0b0110 || bits == 0b1100;
            CHECK(solve(Topology::TType, g).shorted == !allowed);
        }
        // ANPC, onsemi AND90322, Table 1: T1 with T5, and T4 with T6
        CHECK(solve(Topology::ANPC, Gates{true, false, false, false, true, false}).shorted);
        CHECK(solve(Topology::ANPC, Gates{false, false, false, true, false, true}).shorted);
    }

    TEST_CASE("P, O, and N give their level for either sign of the current, and short nothing") {
        for (const Topology t : kTopologies) {
            CAPTURE(static_cast<int>(t));
            const LegState p = solve(t, resting(t, true, true));
            const LegState o = solve(t, resting(t, false, true));
            const LegState n = solve(t, resting(t, false, false));
            CHECK_FALSE(p.shorted);
            CHECK_FALSE(o.shorted);
            CHECK_FALSE(n.shorted);
            CHECK(p.out == 2);
            CHECK(p.in == 2);
            CHECK(o.out == 1);
            CHECK(o.in == 1);
            CHECK(n.out == 0);
            CHECK(n.in == 0);
        }
    }

    TEST_CASE("the dead time between neighboring states is safe: no short, and a voltage between the two") {
        for (const Topology t : kTopologies) {
            CAPTURE(static_cast<int>(t));
            const Gates p = resting(t, true, true);
            const Gates o = resting(t, false, true);
            const Gates n = resting(t, false, false);
            const auto  upper = solve(t, common(p, o));
            const auto  lower = solve(t, common(o, n));
            CHECK_FALSE(upper.shorted);
            CHECK_FALSE(lower.shorted);
            for (const int level : {upper.out, upper.in}) {
                CHECK(level >= 1);
            }
            for (const int level : {lower.out, lower.in}) {
                CHECK(level <= 1);
            }
            // S2 stays on between P and O, and S3 between O and N: the inner switches turn off last
            CHECK(common(p, o)[1]);
            CHECK(common(o, n)[2]);
            // From P straight to N no switch stays on, and the output swings over the whole bus
            const auto jump = solve(t, common(p, n));
            CHECK(jump.out == 0);
            CHECK(jump.in == 2);
        }
    }

    TEST_CASE("an ANPC leg's open switches block half the bus each, and an NPC leg leaves that to chance") {
        for (const bool s1 : {true, false}) {
            for (const bool s2 : {true, false}) {
                if (s1 && !s2) {
                    continue; // never commanded
                }
                CHECK(solve(Topology::ANPC, resting(Topology::ANPC, s1, s2)).worst == 1.0);
            }
        }
        CHECK(solve(Topology::NPC, resting(Topology::NPC, true, true)).worst == 2.0); // S3 in P, whose lower node no switch holds
    }

    TEST_CASE_TEMPLATE("the average over a period is the voltage asked for", T, float, double) {
        const ThreeLevelLegs<1, T> leg{};
        for (const Topology t : kTopologies) {
            for (int step = -20; step <= 20; ++step) {
                const double v = kHalf * step / 20.0;
                for (const double i : {12.0, -12.0}) {
                    const auto out = leg.modulate({static_cast<T>(v)}, {.i = {static_cast<T>(i)}, .v_dc = T{800}, .v_mid = T{400}});
                    const auto run = run_period(t, static_cast<double>(out.duties[0]), static_cast<double>(out.duties[1]), i);
                    CHECK_FALSE(run.shorted);
                    CHECK(run.level * kHalf == doctest::Approx(v).epsilon(1e-3).scale(kHalf));
                    CHECK(run.at_mid == doctest::Approx(1.0 - std::abs(v / kHalf)).epsilon(1e-3));
                    CHECK_FALSE(out.clipped);
                    CHECK(out.v_sat[0] == static_cast<T>(v));
                }
            }
        }
    }

    TEST_CASE("one counter for both duties is phase disposition: a carrier for each half, in phase") {
        const ThreeLevelLegs<1, double> leg{};
        for (const double m : {-0.83, -0.2, 0.0, 0.41, 0.97}) {
            const auto d = leg.modulate({m * kHalf}, {.v_dc = kVdc, .v_mid = kHalf}).duties;
            for (int k = 0; k < 200; ++k) {
                const double c = carrier((k + 0.37) / 200.0);
                CHECK((d[0] > c) == (m > c));       // the upper carrier runs from 0 to 1
                CHECK((d[1] > c) == (m > c - 1.0)); // and the lower one from −1 to 0
            }
        }
    }

    TEST_CASE("from one command to any other the output passes only neighboring states, with the dead time") {
        constexpr int                   n = 500;
        const ThreeLevelLegs<1, double> leg{};
        unsigned                        seed = 12345;
        for (const Topology t : kTopologies) {
            ComplementaryPair s1{false};
            ComplementaryPair s2{true};
            int               last = 1;
            int               worst = 0;
            bool              shorted = false;
            for (int period = 0; period < 400; ++period) {
                seed = (seed * 1103515245U) + 12345U;
                const double m = 0.97 * ((2.0 * ((seed >> 16U) & 0x7fffU) / 32767.0) - 1.0);
                const auto   d = leg.modulate({m * kHalf}, {.v_dc = kVdc, .v_mid = kHalf}).duties;
                for (int k = 0; k < n; ++k) {
                    const double c = carrier((k + 0.5) / n);
                    s1.step(d[0] > c, 5);
                    s2.step(d[1] > c, 5);
                    const LegState s = solve(t, wired(t, s1, s2));
                    shorted = shorted || s.shorted;
                    if (s1.high != s1.low && s2.high != s2.low) { // both channels settled: P, O, or N
                        worst = damp::max(worst, std::abs(s.out - last));
                        last = s.out;
                    }
                }
            }
            CHECK_FALSE(shorted);
            CHECK(worst == 1);
        }
    }

    TEST_CASE("the dead time's correction gives the commanded voltage back, for either current") {
        constexpr double                r = 0.02; // 1 µs at 20 kHz
        const ThreeLevelLegs<1, double> plain{};
        const ThreeLevelLegs<1, double> corrected{.dead_time = {.duration = 1e-6, .pwm_frequency = 20e3}};
        for (const Topology t : kTopologies) {
            for (const double m : {-0.9, -0.35, 0.1, 0.6}) {
                for (const double i : {8.0, -8.0}) {
                    CAPTURE(m);
                    CAPTURE(i);
                    const auto average = [&](const auto& leg) {
                        const auto out = leg.modulate({m * kHalf}, {.i = {i}, .v_dc = kVdc, .v_mid = kHalf});
                        CHECK(out.v_sat[0] == m * kHalf);
                        const auto run = run_period(t, out.duties[0], out.duties[1], i, r);
                        CHECK_FALSE(run.shorted);
                        return run.level;
                    };
                    CHECK(average(plain) - m == doctest::Approx(i > 0.0 ? -r : r).epsilon(0.05));
                    CHECK(average(corrected) == doctest::Approx(m).epsilon(1e-3).scale(1.0));
                }
            }
        }
        // A leg at rest in O, P, or N does not switch and has nothing to correct
        for (const double m : {-1.0, 0.0, 1.0}) {
            const auto a = plain.modulate({m * kHalf}, {.i = {8.0}, .v_dc = kVdc, .v_mid = kHalf});
            const auto b = corrected.modulate({m * kHalf}, {.i = {8.0}, .v_dc = kVdc, .v_mid = kHalf});
            CHECK(a.duties[0] == b.duties[0]);
            CHECK(a.duties[1] == b.duties[1]);
        }
    }

    TEST_CASE("the offset moves the midpoint toward half the bus, for each sign of the command and the current") {
        // 2C·dv_mid/dt = −(the current drawn out of the midpoint): a low midpoint needs less drawn, and a high one more
        for (const double v_mid : {360.0, 440.0}) {
            const double want = v_mid < kHalf ? -1.0 : 1.0;
            for (const double m : {-0.6, -0.3, 0.3, 0.6}) {
                for (const double i : {10.0, -10.0}) {
                    CAPTURE(v_mid);
                    CAPTURE(m);
                    CAPTURE(i);
                    const ThreeLevelLegs<1, double> leg{.balance = {.gain = 2.0}};
                    const auto                      one = leg.modulate({m * kHalf}, {.i = {i}, .v_dc = kVdc, .v_mid = v_mid});
                    const auto                      off = ThreeLevelLegs<1, double>{}.modulate({m * kHalf}, {.i = {i}, .v_dc = kVdc, .v_mid = v_mid});
                    CHECK(want * (midpoint_draw(one.duties, ColVec{i}) - midpoint_draw(off.duties, ColVec{i})) > 1.0);

                    const ThreeLevelLegs<2, double> bridge{.balance = {.gain = 2.0}};
                    const ColVec                    amps{i, -i};
                    const auto                      two = bridge.modulate({m * kHalf, -m * kHalf}, {.i = amps, .v_dc = kVdc, .v_mid = v_mid});
                    CHECK(want * midpoint_draw(two.duties, amps) > 2.0); // 0 without the offset: what one leg draws the other gives
                }
            }
        }
    }

    TEST_CASE("three phases: over a line cycle the offset moves the midpoint toward half the bus at any power factor") {
        const ThreeLevelLegs<3, double> legs{.balance = {.gain = 2.0}};
        for (const double v_mid : {360.0, 440.0}) {
            for (const double phi : {0.0, 0.8, 1.4, -1.4, 2.4, kPi}) {
                for (const double M : {0.3, 0.8, 1.1}) {
                    CAPTURE(v_mid);
                    CAPTURE(phi);
                    CAPTURE(M);
                    double draw = 0.0;
                    for (int k = 0; k < 72; ++k) {
                        const auto [v, i] = phases_at(2.0 * kPi * (k + 0.5) / 72.0, M, phi, 10.0);
                        const auto out = legs.modulate(v, {.i = i, .v_dc = kVdc, .v_mid = v_mid});
                        CHECK_FALSE(out.clipped);
                        draw += midpoint_draw(out.duties, i) / 72.0;
                    }
                    CHECK((v_mid < kHalf ? -draw : draw) > 0.1);
                }
            }
        }
    }

    TEST_CASE("three phases: the two capacitors balance from 10 % off, and with no gain they stay there") {
        const NeutralPointBalance<double> on{.gain = 2.0};
        for (const double phi : {0.0, 0.8, 1.5, kPi}) {
            for (const double M : {0.4, 1.0}) {
                CAPTURE(phi);
                CAPTURE(M);
                for (const double start : {-0.1, 0.1}) {
                    CHECK(std::abs(midpoint_after(on, M, phi, start, false)) < 1e-3);
                    CHECK(std::abs(midpoint_after(on, M, phi, start, true)) < 5e-3);
                    CHECK(std::abs(midpoint_after({}, M, phi, start, false)) > 0.05); // the ripple moves it a little
                }
            }
        }
    }

    TEST_CASE("three phases with their neutral at the midpoint: with each leg's voltage held, the midpoint runs off below the gain the docs give, and not above it") {
        // At unity power factor and M = 1, out of the bus: the limit is π/4
        CHECK(std::abs(midpoint_after({.gain = 0.6}, 1.0, 0.0, -0.02, true)) > 0.5);
        CHECK(std::abs(midpoint_after({.gain = 1.0}, 1.0, 0.0, -0.02, true)) < 1e-3);
        // At a power factor of 0.26 it is 1.35
        CHECK(std::abs(midpoint_after({.gain = 1.0}, 1.0, 1.31, -0.02, true)) > 0.05);
        CHECK(std::abs(midpoint_after({.gain = 2.0}, 1.0, 1.31, -0.02, true)) < 5e-3);
        // Into the bus the same effect helps
        CHECK(std::abs(midpoint_after({.gain = 0.6}, 1.0, kPi, -0.02, true)) < 1e-3);
    }

    TEST_CASE("the offset leaves the voltages between the legs as they were") {
        const ThreeLevelLegs<2, double> bridge{.balance = {.gain = 5.0}};
        const ThreeLevelLegs<3, double> phases{.balance = {.gain = 5.0}};
        const ThreeLevelLegs<1, double> lone{.balance = {.gain = 5.0}};
        const auto                      level = [](double d1, double d2) { return d1 + d2 - 1.0; }; // +1 in P, 0 in O, and −1 in N
        for (const double v_mid : {300.0, 390.0, 430.0}) {
            for (int step = -20; step <= 20; ++step) {
                for (const double i : {10.0, -10.0}) {
                    const double m = step / 20.0;
                    const auto   two = bridge.modulate({m * kHalf, -m * kHalf}, {.i = {i, -i}, .v_dc = kVdc, .v_mid = v_mid});
                    CHECK_FALSE(two.clipped);
                    CHECK(level(two.duties[0], two.duties[2]) - level(two.duties[1], two.duties[3]) == doctest::Approx(2.0 * m).epsilon(1e-9).scale(1.0));
                    // Two lone legs that carry a bridge's voltage get one offset too
                    const auto a = lone.modulate({m * kHalf}, {.i = {i}, .v_dc = kVdc, .v_mid = v_mid});
                    const auto b = lone.modulate({-m * kHalf}, {.i = {-i}, .v_dc = kVdc, .v_mid = v_mid});
                    CHECK(a.offset == doctest::Approx(b.offset));
                }
            }
            for (int k = 0; k < 36; ++k) {
                const auto [v, i] = phases_at(2.0 * kPi * k / 36.0, 1.14, 0.4, 10.0);
                const auto out = phases.modulate(v, {.i = i, .v_dc = kVdc, .v_mid = v_mid});
                CHECK_FALSE(out.clipped);
                CHECK(level(out.duties[0], out.duties[3]) - level(out.duties[1], out.duties[4]) == doctest::Approx((v[0] - v[1]) / kHalf).epsilon(1e-9).scale(1.0));
            }
        }
    }

    TEST_CASE_TEMPLATE("the offset never takes voltage from a command that the bus can give (#479)", T, float, double) {
        // The command at 95 % with the midpoint 10 % low: an offset of 0.15 would clip the leg, so it stops at 0.05
        const ThreeLevelLegs<1, T> leg{.balance = {.gain = T{5}}};
        const auto                 high = leg.modulate({T{380}}, {.i = {T{5}}, .v_dc = T{800}, .v_mid = T{360}});
        CHECK_FALSE(high.clipped);
        CHECK(high.v_sat[0] == T{380});
        CHECK(high.offset == doctest::Approx(0.05));
        CHECK(high.duties[0] == doctest::Approx(1.0));

        for (const T v_mid : {T{100}, T{390}, T{470}}) {
            for (int step = -40; step <= 40; ++step) {
                for (const T i : {T{5}, T{-5}}) {
                    const T    v = T{10} * static_cast<T>(step);
                    const auto out = leg.modulate({v}, {.i = {i}, .v_dc = T{800}, .v_mid = v_mid});
                    CHECK_FALSE(out.clipped);
                    CHECK(out.v_sat[0] == v);
                }
            }
        }
        // Past the bus the leg clips at it, without an offset
        for (const T sign : {T{1}, T{-1}}) {
            for (const T v_mid : {T{300}, T{500}}) {
                const auto past = leg.modulate({sign * T{460}}, {.i = {T{5}}, .v_dc = T{800}, .v_mid = v_mid});
                CHECK(past.clipped);
                CHECK(past.offset == T{0});
                CHECK(past.v_sat[0] == doctest::Approx(static_cast<double>(sign) * 400.0));
            }
        }
    }

    TEST_CASE("a lone leg's offset stops where it takes the command through 0, past which it would turn round") {
        const ThreeLevelLegs<1, double> leg{.balance = {.gain = 5.0}};
        const auto                      out = leg.modulate({20.0}, {.i = {5.0}, .v_dc = kVdc, .v_mid = 480.0});
        CHECK(out.offset == doctest::Approx(-0.05));
        CHECK(out.duties[0] == doctest::Approx(0.0));
        CHECK(out.duties[1] == doctest::Approx(1.0));
        // No lever: a command of 0, or no current
        CHECK(leg.modulate({0.0}, {.i = {5.0}, .v_dc = kVdc, .v_mid = 320.0}).offset == 0.0);
        CHECK(leg.modulate({200.0}, {.i = {0.0}, .v_dc = kVdc, .v_mid = 320.0}).offset == 0.0);
    }

    TEST_CASE("the offset is the gain times the midpoint's error, up to the largest offset") {
        const ThreeLevelLegs<2, double>::Feedback fb{.i = {5.0, -5.0}, .v_dc = kVdc, .v_mid = 380.0}; // 5 % low
        const ColVec                              v{100.0, -100.0};
        CHECK(ThreeLevelLegs<2, double>{.balance = {.gain = 2.0}}.modulate(v, fb).offset == doctest::Approx(0.10));
        CHECK(ThreeLevelLegs<2, double>{.balance = {.gain = 9.0}}.modulate(v, fb).offset == doctest::Approx(0.15));
        CHECK(ThreeLevelLegs<2, double>{.balance = {.gain = 9.0, .max_offset = 0.02}}.modulate(v, fb).offset == doctest::Approx(0.02));
        CHECK(ThreeLevelLegs<2, double>{}.modulate(v, fb).offset == 0.0);
        CHECK(ThreeLevelLegs<2, double>{.balance = {.gain = 2.0, .max_offset = 0.0}}.modulate(v, fb).offset == 0.0);
    }

    TEST_CASE("three phases reach V_dc/√3 with SVPWM's zero sequence, and say so past it") {
        const ThreeLevelLegs<3, double> legs{};
        const auto                      clips = [&](double M) {
            bool any = false;
            for (int k = 0; k < 360; ++k) {
                const auto [v, i] = phases_at(kPi * k / 180.0, M, 0.0, 1.0);
                any = any || legs.modulate(v, {.i = i, .v_dc = kVdc, .v_mid = kHalf}).clipped;
            }
            return any;
        };
        const double edge = linear_voltage_limit(kVdc, PWMScheme::SVPWM) / kHalf;
        CHECK_FALSE(clips(0.999 * edge));
        CHECK(clips(1.01 * edge));
    }

    TEST_CASE_TEMPLATE("a reading or a command that is not finite gives finite duties", T, float, double) {
        const ThreeLevelLegs<3, T>                    legs{.balance = {.gain = T{2}}, .dead_time = {.duration = T(1e-6), .pwm_frequency = T{20000}}};
        const typename ThreeLevelLegs<3, T>::Feedback good{.i = {T{5}, T{-3}, T{-2}}, .v_dc = T{800}, .v_mid = T{380}};
        const ColVec<3, T>                            v{T{100}, T{-60}, T{-40}};
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            auto lost_bus = good;
            lost_bus.v_dc = bad;
            for (const auto& out : {legs.modulate({T{100}, bad, T{-40}}, good), legs.modulate(v, lost_bus)}) {
                CHECK(out.clipped);
                for (size_t k = 0; k < 3; ++k) {
                    CHECK(out.v_sat[k] == T{0});
                    CHECK(out.duties[k] == T{0}); // every leg in O
                    CHECK(out.duties[3 + k] == T{1});
                }
            }
            auto lost_mid = good;
            lost_mid.v_mid = bad;
            auto lost_current = good;
            lost_current.i[1] = bad;
            for (const auto& fb : {lost_mid, lost_current}) { // no balancing, and the commands still apply
                const auto out = legs.modulate(v, fb);
                CHECK_FALSE(out.clipped);
                CHECK(out.offset == T{0});
                CHECK(out.v_sat[1] == T{-60});
                CHECK(damp::isfinite(out.duties[1]));
                CHECK(damp::isfinite(out.duties[4]));
            }
            ThreeLevelLegs<3, T> broken = legs;
            broken.balance.gain = bad;
            CHECK_FALSE(broken.valid());
            CHECK(broken.modulate(v, good).offset == T{0});
            broken = legs;
            broken.balance.max_offset = bad;
            CHECK_FALSE(broken.valid());
            CHECK(broken.modulate(v, good).offset == T{0});
        }
        CHECK(legs.modulate(v, {.i = good.i, .v_dc = T{0}, .v_mid = T{0}}).clipped);
        CHECK(legs.modulate(v, {.i = good.i, .v_dc = T{-800}, .v_mid = T{0}}).clipped);
        CHECK_FALSE(ThreeLevelLegs<3, T>{.balance = {.gain = T{-1}}}.valid());
        CHECK_FALSE(ThreeLevelLegs<3, T>{.dead_time = {.duration = T{-1}}}.valid());
    }

    TEST_CASE("the legs run at compile time, in double and in float") {
        constexpr ThreeLevelLegs<2, double> design{.balance = {.gain = 2.0, .max_offset = 0.1}, .dead_time = {.duration = 1e-6, .pwm_frequency = 20e3}};
        constexpr auto                      legs = design.as<float>();
        static_assert(legs.valid());
        static_assert(legs.balance.gain == 2.0F);
        static_assert(legs.dead_time.pwm_frequency == 20e3F);
        constexpr auto out = legs.modulate({100.0F, -100.0F}, {.i = {5.0F, -5.0F}, .v_dc = 800.0F, .v_mid = 400.0F});
        static_assert(!out.clipped && out.v_sat[0] == 100.0F && out.offset == 0.0F);
        static_assert(out.duties[0] > 0.26F && out.duties[0] < 0.28F); // 0.25, and 2 % for the dead time
        static_assert(out.duties[2] == 1.0F);
        static_assert(NeutralPointBalance<double>{.gain = 3.0}.as<float>().gain == 3.0F);
        CHECK(out.duties[0] == doctest::Approx(0.27));
    }
}
