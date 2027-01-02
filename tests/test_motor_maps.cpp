// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_motor_maps.cpp
 * @brief The currents that make a torque (#472): each motor's reference against a search of the whole plane of currents, on
 *        random motors, and closed on simulated ones with the wrong parameters and on a battery's limits.
 */

#include <array>
#include <cmath>
#include <cstdint>
#include <random>

#include "damp/control.hpp"
#include "damp/motor/dc_motor.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/induction_motor.hpp"
#include "damp/motor/pmsm.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "phase_motor.hpp"

using namespace damp;
using namespace damp::motor;
using test::kPi;

namespace {

constexpr PMSMModel           kInterior{.R = 0.02, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.05, .pole_pairs = 4, .J = 5e-3};
constexpr PMSMModel           kSurface{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.2e-3, .lambda = 0.01, .pole_pairs = 4, .J = 1e-4};
constexpr InductionMotorModel kInduction{.Rs = 0.5, .Rr = 0.4, .Ls = 62e-3, .Lr = 62.5e-3, .Lm = 60e-3, .pole_pairs = 2, .J = 0.02};

/// Random numbers spread evenly over their logarithm
struct Draw {
    std::mt19937 engine;

    explicit Draw(unsigned seed) : engine(seed) {}
    double even() { return std::uniform_real_distribution<double>(0.0, 1.0)(engine); }
    double spread(double a, double b) { return a * std::pow(b / a, even()); }
    double sign() { return even() < 0.5 ? -1.0 : 1.0; }
};

// The equations once more, as a search sees them: the torque and the voltage of two currents, in the textbooks' words

double torque_at(const PMSMModel<double>& m, double d, double q) { return m.phases / 2.0 * m.pole_pairs * ((m.lambda * q) + ((m.Ld - m.Lq) * d * q)); }
double volts_at(const PMSMModel<double>& m, double d, double q, double speed) {
    const double w = 2 * kPi * m.pole_pairs * speed;
    return std::hypot((m.R * d) - (w * m.Lq * q), (m.R * q) + (w * ((m.Ld * d) + m.lambda)));
}

double torque_at(const InductionMotorModel<double>& m, double d, double q) { return 1.5 * m.pole_pairs * m.Lm * m.Lm / m.Lr * d * q; }
double volts_at(const InductionMotorModel<double>& m, double d, double q, double speed) {
    const double w = (2 * kPi * m.pole_pairs * speed) + (m.Rr / m.Lr * q / d);
    const double sigma = 1 - (m.Lm * m.Lm / (m.Ls * m.Lr));
    return std::hypot((m.Rs * d) - (w * sigma * m.Ls * q), (m.Rs * q) + (w * m.Ls * d));
}

/// The least current that makes a torque inside the limits, by scanning i_d, or −1 where none does
double least_current(const PMSMModel<double>& m, double torque, double speed, double v_max, double i_max) {
    double        best = -1;
    constexpr int kSteps = 8000;
    for (int k = 0; k <= kSteps; ++k) {
        const double d = i_max * ((2.0 * k / kSteps) - 1);
        const double per_amp = torque_at(m, d, 1.0);
        const double q = (torque == 0.0) ? 0.0 : torque / per_amp;
        if ((torque != 0.0 && !(per_amp > 0.0)) || std::hypot(d, q) > i_max || volts_at(m, d, q, speed) > v_max) {
            continue;
        }
        best = (best < 0 || std::hypot(d, q) < best) ? std::hypot(d, q) : best;
    }
    return best;
}

/// The most torque of a sign inside the limits, by a grid over the half disc that is refined five times, or −1 where no current fits
double most_torque(const PMSMModel<double>& m, double sign, double speed, double v_max, double i_max) {
    constexpr int kSteps = 80;
    double        best = -1;
    double        angle = 0;
    double        size = i_max / 2;
    double        span_angle = kPi / 2;
    double        span_size = i_max / 2;
    for (int round = 0; round < 6; ++round) {
        const double a0 = angle;
        const double r0 = size;
        for (int i = -kSteps; i <= kSteps; ++i) {
            for (int j = -kSteps; j <= kSteps; ++j) {
                const double a = a0 + (span_angle * i / kSteps);
                const double r = r0 + (span_size * j / kSteps);
                const double d = -r * std::sin(a);
                const double q = sign * r * std::cos(a);
                if (r < 0 || r > i_max || volts_at(m, d, q, speed) > v_max) {
                    continue;
                }
                if (sign * torque_at(m, d, q) > best) {
                    best = sign * torque_at(m, d, q);
                    angle = a;
                    size = r;
                }
            }
        }
        span_angle *= 3.0 / kSteps;
        span_size *= 3.0 / kSteps;
    }
    return best;
}

/// What `current_reference` was off by on random motors at random speeds, each worst as a share of its limit
struct Worst {
    double over_voltage{};
    double over_current{};
    double torque{};      ///< of the one asked for, or of the one it says
    double above_least{}; ///< current above the search's least
    double below_most{};  ///< torque below the search's most
    int    weakened{};
    int    limited{};
    int    no_current{}; ///< past the top speed
};

/// Surface, interior, inverse-salient, and reluctance motors, two and three phases, driving and braking, up to 8 times the base speed
template<typename T>
Worst synchronous_against_search(unsigned seed, int cases) {
    Draw  draw{seed};
    Worst out{};
    for (int c = 0; c < cases; ++c) {
        PMSMModel<double> m{.R = draw.spread(0.005, 2.0)};
        m.Ld = m.R * draw.spread(1e-4, 2e-2);
        const bool salient = draw.even() > 0.3;
        m.Lq = m.Ld * (salient ? draw.spread(0.25, 5.0) : 1.0);
        m.pole_pairs = 1 + static_cast<uint32_t>(draw.even() * 12);
        m.phases = draw.even() < 0.1 ? 2 : 3;
        const double i_max = draw.spread(2.0, 300.0);
        const bool   magnets = !salient || draw.even() > 0.15;
        m.lambda = magnets ? m.Ld * i_max * draw.spread(0.2, 20.0) : 0.0;
        const double v_max = m.R * i_max * draw.spread(1.05, 30.0);
        const auto   best = m.mtpa_at_current(i_max);
        const double peak = torque_at(m, best.d, best.q);
        const double speed = draw.sign() * m.base_speed(best, v_max) * draw.spread(0.3, 8.0);
        const double torque = (draw.even() < 0.05) ? 0.0 : draw.sign() * peak * 1.1 * draw.even();

        const auto   ref = damp::as<T>(m).current_reference(static_cast<T>(torque), static_cast<T>(speed), {.v_max = static_cast<T>(v_max), .i_max = static_cast<T>(i_max)});
        const double d = ref.i.d;
        const double q = ref.i.q;
        const double made = torque_at(m, d, q);
        out.torque = damp::max(out.torque, std::abs(made - static_cast<double>(ref.torque)) / peak);
        CHECK(made * torque >= 0.0); // never the other way round
        CHECK(std::abs(made) <= std::abs(torque) + (0.011 * peak));
        const double least = least_current(m, torque, speed, v_max, i_max);
        if (ref.limited) {
            const double most = most_torque(m, torque < 0 ? -1 : 1, speed, v_max, i_max);
            // Near its top speed a motor may have to brake harder than asked to hold the voltage: then no current for the torque, or for less, fits
            const double there = (least >= 0) ? std::abs(torque) : (most > std::abs(torque) ? 0.0 : most);
            out.below_most = damp::max(out.below_most, (there - std::abs(made)) / peak);
            ++(q == 0.0 && torque != 0.0 ? out.no_current : out.limited);
        } else {
            out.torque = damp::max(out.torque, std::abs(made - torque) / peak);
            out.above_least = (least < 0) ? out.above_least : damp::max(out.above_least, (std::hypot(d, q) - least) / i_max);
            out.weakened += std::abs(d - m.mtpa(torque).d) > 1e-3 * i_max ? 1 : 0;
        }
        if (!(ref.limited && q == 0.0)) {
            out.over_voltage = damp::max(out.over_voltage, (volts_at(m, d, q, speed) / v_max) - 1);
            out.over_current = damp::max(out.over_current, (std::hypot(d, q) / i_max) - 1);
        }
    }
    return out;
}

/// The voltages an inverter's current loop holds a PMSM's currents with at a fixed speed, and what the plan around it does
struct Weakened {
    double voltage{};  ///< the loop's command at the end
    double torque{};   ///< the motor's at the end
    double tracking{}; ///< |reference − current| at the end [A]
};

/// kInterior's own plan and current loops on a motor whose parameters are others, at a fixed speed
Weakened run_with_plan(const PMSMModel<double>& real, double torque, double speed, double v_max, double i_max, bool trimmed) {
    static constexpr double kTs = 1e-4;
    static constexpr auto   kTrim = design::pid(design::Parallel{.Kp = 0.0, .Ki = 200.0}, kTs, design::ActuatorLimits{.lower = -8.0, .upper = 0.0});
    static_assert(kTrim.success);
    constexpr auto          plan = kInterior.as<float>();
    PIController            trim{kTrim.as<float>()};
    FOController<float>     foc{design::foc(kInterior, kTs, {.bandwidth = 1500.0})};
    const auto              limit = static_cast<float>(v_max);
    const float             v_plan = 0.95F * limit;
    Weakened                out{};
    std::array<double, 2>   i{};
    DirectQuadrature<float> v{};
    for (int k = 0; k < 10000; ++k) { // 1 s
        const DirectQuadrature<float> measured{static_cast<float>(i[0]), static_cast<float>(i[1])};
        const float                   planned = v_plan + (trimmed ? trim.step(v_plan, v.abs()) : 0.0F);
        const auto                    ref = plan.current_reference(static_cast<float>(torque), static_cast<float>(speed), {.v_max = planned, .i_max = static_cast<float>(i_max)});
        v = foc.step(ref.i, measured, static_cast<float>(speed), limit);
        i = test::rk4([&](double /*t*/, const std::array<double, 2>& z) {
            const auto dx = real(ColVec{z[0], z[1], speed}, ColVec{static_cast<double>(v.d), static_cast<double>(v.q)});
            return std::array<double, 2>{dx[0], dx[1]};
        }, 0.0, i, kTs);
        out = {.voltage = static_cast<double>(v.abs()), .torque = torque_at(real, i[0], i[1]), .tracking = static_cast<double>((ref.i - measured).abs())};
    }
    return out;
}

} // namespace

TEST_SUITE("Motor maps") {

    TEST_CASE_TEMPLATE("MTPA makes the torque with the least current, for every mix of magnets and reluctance", T, double, float) {
        Draw draw{3};
        for (int c = 0; c < 400; ++c) {
            PMSMModel<double> m{.R = 0.1, .Ld = draw.spread(1e-5, 1e-2)};
            m.Lq = m.Ld * draw.spread(0.2, 6.0);
            m.lambda = (c % 10 == 0) ? 0.0 : m.Ld * 50.0 * draw.spread(0.001, 100.0);
            m.pole_pairs = 3;
            const double torque = draw.sign() * torque_at(m, m.mtpa_at_current(50.0).d, m.mtpa_at_current(50.0).q) * draw.spread(1e-3, 1.0);
            const auto   i = damp::as<double>(ColVec<2, T>{damp::as<T>(m).mtpa(static_cast<T>(torque)).d, damp::as<T>(m).mtpa(static_cast<T>(torque)).q});
            CAPTURE(m.Lq / m.Ld);
            CHECK(torque_at(m, i[0], i[1]) == doctest::Approx(torque).epsilon(20 * static_cast<double>(numeric_limits<T>::epsilon())));
            // Any other i_d for the same torque takes more
            for (const double step : {-0.02, 0.02}) {
                const double d = i[0] + (step * std::hypot(i[0], i[1]));
                CHECK(std::hypot(d, torque / torque_at(m, d, 1.0)) > std::hypot(i[0], i[1]) * (1 + 1e-7));
            }
        }
        // On the circle: no other angle makes more
        const auto   at = kInterior.mtpa_at_current(150.0);
        const double most = kInterior.torque(at);
        CHECK(at.abs() == doctest::Approx(150.0));
        for (int k = 0; k <= 900; ++k) {
            const double a = k * kPi / 1800;
            CHECK(torque_at(kInterior, -150.0 * std::sin(a), 150.0 * std::cos(a)) <= most * (1 + 1e-12));
        }
        static_assert(kSurface.mtpa(0.6).d == 0.0 && damp::abs(kSurface.mtpa(0.6).q - (0.6 / kSurface.torque_constant())) < 1e-13);
        static_assert(PMSMModel{.R = 1.0, .Ld = 1e-3, .Lq = 1e-3}.mtpa(1.0) == DirectQuadrature<double>{}); // neither magnets nor saliency
    }

    TEST_CASE("the reference is the search's best inside the current and the voltage circle, on random synchronous motors") {
        const Worst fine = synchronous_against_search<double>(1, 1200);
        CHECK(fine.over_voltage < 1e-2); // 5 steps, and rarely more would help
        CHECK(fine.over_current < 1e-12);
        CHECK(fine.torque < 1e-12);
        CHECK(fine.above_least < 1e-3); // the search's own step is 2.5e-4
        CHECK(fine.below_most < 2e-3);
        CHECK(fine.weakened > 60);
        CHECK(fine.limited > 200);
        CHECK(fine.no_current > 100);

        const Worst coarse = synchronous_against_search<float>(2, 1200);
        CHECK(coarse.over_voltage < 1e-2);
        CHECK(coarse.over_current < 1e-6);
        CHECK(coarse.torque < 1e-4);
        CHECK(coarse.above_least < 1e-3);
        CHECK(coarse.below_most < 2e-3);
    }

    TEST_CASE_TEMPLATE("the induction motor's reference has the most flux that fits, and then the most torque, on random motors", T, double, float) {
        Draw   draw{5};
        int    weakened = 0;
        int    limited = 0;
        double short_by = 0;
        double over = 0;
        int    less_flux = 0;
        for (int c = 0; c < 1500; ++c) {
            InductionMotorModel<double> m{.Rs = draw.spread(0.01, 2.0)};
            m.Lm = m.Rs * draw.spread(0.1, 4.0);
            m.Ls = m.Lm * (1 + draw.spread(0.02, 0.1));
            m.Lr = m.Lm * (1 + draw.spread(0.02, 0.1));
            m.Rr = m.Lr / draw.spread(0.05, 1.0);
            m.pole_pairs = 1 + static_cast<uint32_t>(draw.even() * 4);
            const double rated = draw.spread(1.0, 100.0);
            const double i_max = rated * draw.spread(1.5, 8.0);
            const double i_q = std::sqrt((i_max * i_max) - (rated * rated));
            const double v_max = m.Rs * i_max * draw.spread(1.3, 30.0);
            const double base = v_max / std::hypot(m.Ls * rated, m.transient_inductance() * i_q) / (2 * kPi * m.pole_pairs);
            const double speed = draw.sign() * base * draw.spread(0.1, 8.0);
            const double peak = torque_at(m, rated, i_q);
            const double torque = draw.sign() * peak * draw.spread(1e-3, 1.1);
            const double sign = torque < 0 ? -1 : 1;

            // By the ratio i_q/i_d, from little slip to much: every limit takes i_d down at a fixed ratio
            double most = 0;
            double flux_current = -1;
            bool   rising = true;
            for (int k = 0; k <= 8000 && rising; ++k) {
                const double x = 1e-4 * std::pow(1e7, k / 8000.0);
                const double d = damp::min(damp::min(rated, i_max / std::hypot(1.0, x)), v_max / volts_at(m, 1.0, sign * x, speed));
                const double made = torque_at(m, d, d * x);
                flux_current = (flux_current < 0 && made >= std::abs(torque)) ? std::sqrt(std::abs(torque) / torque_at(m, 1.0, x)) : flux_current;
                rising = made >= most * (1 - 1e-9);
                most = damp::max(most, made);
            }
            const auto   ref = damp::as<T>(m).current_reference(static_cast<T>(torque), static_cast<T>(speed), {.v_max = static_cast<T>(v_max), .i_max = static_cast<T>(i_max)}, static_cast<T>(rated));
            const double d = ref.i.d;
            const double q = ref.i.q;
            over = damp::max(over, damp::max(volts_at(m, d, q, speed) / v_max, damp::max(std::hypot(d, q) / i_max, d / rated)) - 1);
            CHECK(torque_at(m, d, q) == doctest::Approx(static_cast<double>(ref.torque)).epsilon(1e-5));
            CHECK(sign * q > 0.0);
            if (ref.limited) {
                ++limited;
                short_by = damp::max(short_by, (damp::min(most, std::abs(torque)) - std::abs(torque_at(m, d, q))) / peak);
            } else {
                CHECK(torque_at(m, d, q) == doctest::Approx(torque).epsilon(1e-5));
                weakened += d < 0.999 * rated ? 1 : 0;
                less_flux += (flux_current > 0 && flux_current - d > 0.01 * rated) ? 1 : 0;
            }
        }
        CHECK(over < 1e-5);
        CHECK(short_by < 2e-3);
        CHECK(less_flux <= 5); // of 1500, all braking hard, where the slip turns the frame back
        CHECK(weakened > 100);
        CHECK(limited > 200);
    }

    TEST_CASE_TEMPLATE("the separately excited motor's reference has the most field that fits, and then the most torque, on random motors", T, double, float) {
        Draw draw{7};
        int  weakened = 0;
        int  limited = 0;
        for (int c = 0; c < 1500; ++c) {
            const SEPEXModel<double> m{.Ra = draw.spread(0.005, 2.0), .Laf = draw.spread(1e-3, 1.0)};
            const double             rated = draw.spread(0.5, 20.0);
            const double             i_max = draw.spread(5.0, 300.0);
            const double             v_max = m.Ra * i_max * draw.spread(0.5, 20.0);
            const double             peak = m.Laf * rated * i_max;
            const double             torque = draw.sign() * peak * draw.spread(1e-3, 1.1);
            const double             speed = (c % 20 == 0) ? 0.0 : draw.sign() * v_max / (m.Laf * rated * 2 * kPi) * draw.spread(0.05, 10.0);
            const double             emf = (torque < 0 ? -1 : 1) * m.Laf * 2 * kPi * speed; // per ampere of field
            double                   most = 0;
            double                   field = -1;
            for (int k = 1; k <= 4000; ++k) {
                const double f = rated * k / 4000;
                const double a = std::abs(torque) / m.Laf / f;
                field = (a <= i_max && std::abs((m.Ra * a) + (emf * f)) <= v_max) ? f : field;
                const double room = damp::min(i_max, (v_max - (emf * f)) / m.Ra);
                most = (room >= 0 && (m.Ra * room) + (emf * f) >= -v_max) ? damp::max(most, m.Laf * f * room) : most;
            }
            const auto   ref = damp::as<T>(m).current_reference(static_cast<T>(torque), static_cast<T>(speed), {.v_max = static_cast<T>(v_max), .i_max = static_cast<T>(i_max)}, static_cast<T>(rated));
            const double a = ref.i_a;
            const double f = ref.i_f;
            const double made = m.Laf * a * f;
            CHECK(made == doctest::Approx(static_cast<double>(ref.torque)).epsilon(1e-5));
            CHECK(std::abs((m.Ra * a) + (m.Laf * f * 2 * kPi * speed)) <= v_max * (1 + 2e-6));
            CHECK(std::abs(a) <= i_max * (1 + 1e-6));
            CHECK(f <= rated * (1 + 1e-6));
            CHECK(std::abs(made) >= damp::min(most, std::abs(torque)) - (1e-3 * peak));
            if (ref.limited) {
                ++limited;
            } else {
                CHECK(made == doctest::Approx(torque).epsilon(1e-5));
                CHECK(f >= field - (1e-3 * rated));
                weakened += f < 0.999 * rated ? 1 : 0;
            }
        }
        CHECK(weakened > 200);
        CHECK(limited > 100);
    }

    TEST_CASE("base speed is where a current needs the whole voltage, its resistance counted, and the torque falls from there on") {
        const auto   i = kInterior.mtpa_at_current(150.0);
        const double base = kInterior.base_speed(i, 100.0);
        CHECK(volts_at(kInterior, i.d, i.q, base) == doctest::Approx(100.0));
        CHECK(kInterior.base_speed(i, 2.0) == 0.0); // 3 V of drop at standstill
        const DriveLimit limit{.v_max = 100.0, .i_max = 150.0};
        CHECK(kInterior.peak_torque(0.0, limit).torque == doctest::Approx(kInterior.torque(i)));
        CHECK(kInterior.peak_torque(0.99 * base, limit).torque == doctest::Approx(kInterior.torque(i)));
        double last = kInterior.torque(i);
        for (int k = 1; k <= 12; ++k) {
            const auto there = kInterior.peak_torque(base * (1 + (0.1 * k)), limit);
            CHECK(there.torque < last);
            CHECK(volts_at(kInterior, there.i.d, there.i.q, base * (1 + (0.1 * k))) == doctest::Approx(100.0));
            CHECK(there.torque > most_torque(kInterior, 1.0, base * (1 + (0.1 * k)), 100.0, 150.0) * (1 - 1e-3));
            CHECK_FALSE(there.limited);
            last = there.torque;
        }
        // An induction motor: rated flux up to its base speed, and past the pull-out a torque that goes as 1/speed²
        const DriveLimit mains{.v_max = 300.0, .i_max = 30.0};
        CHECK(kInduction.peak_torque(5.0, mains, 8.0).i.d == doctest::Approx(8.0));
        const double far = kInduction.peak_torque(400.0, mains, 8.0).torque;
        CHECK(kInduction.peak_torque(800.0, mains, 8.0).torque == doctest::Approx(far / 4).epsilon(0.05));
    }

    TEST_CASE("above the base speed a motor that coasts still needs its weakening current") {
        const double speed = 1.5 * 100.0 / (0.05 * 4 * 2 * kPi); // 1.5 times the speed of 100 V of back-EMF
        const auto   coast = kInterior.current_reference(0.0, speed, {.v_max = 100.0, .i_max = 150.0});
        CHECK_FALSE(coast.limited);
        CHECK(coast.i.q == 0.0);
        CHECK(coast.i.d < -10.0);
        CHECK(volts_at(kInterior, coast.i.d, coast.i.q, speed) == doctest::Approx(100.0));
        // Too few amperes for that: past the top speed, the least voltage there is, and no torque
        const auto past = kInterior.current_reference(10.0, 10 * speed, {.v_max = 100.0, .i_max = 50.0});
        CHECK(past.limited);
        CHECK(past.i == DirectQuadrature<double>{-50.0, 0.0});
        CHECK(past.torque == 0.0);
    }

    TEST_CASE("the maps run at compile time, without limits, and on a collapsed bus") {
        constexpr auto ref = kInterior.current_reference(20.0, 10.0, {});
        static_assert((ref.i - kInterior.mtpa(20.0)).abs() < 1e-12 && ref.torque == 20.0 && !ref.limited);
        constexpr auto peak = kInterior.peak_torque(80.0, {.v_max = 30.0});
        static_assert(peak.torque > 0.0 && damp::abs(kInterior.voltage(peak.i, 80.0).abs() - 30.0) < 1e-6);
        constexpr auto flux = kInduction.current_reference(5.0, 80.0, {.v_max = 200.0, .i_max = 30.0}, 8.0);
        static_assert(!flux.limited && flux.i.d < 8.0 && damp::abs(kInduction.voltage(flux.i, 80.0).abs() - 200.0) < 1e-6);
        constexpr auto field = SEPEXModel{.Ra = 0.02, .Laf = 0.01}.current_reference(5.0, 100.0, {.v_max = 48.0, .i_max = 300.0}, 15.0);
        static_assert(!field.limited && field.i_f < 15.0);
        static_assert(DCMotorModel{.R = 1.0, .L = 1e-3, .Kt = 0.05}.rest_point(1.0).u[0] > 0.3);

        const auto none = kInterior.current_reference(20.0, 10.0, {.v_max = 0.0, .i_max = 100.0});
        CHECK(none.limited);
        CHECK(none.torque == 0.0);
        CHECK(kInduction.current_reference(20.0, 10.0, {.v_max = 0.0, .i_max = 100.0}, 8.0).torque == 0.0);
        CHECK(kInterior.current_reference(20.0, 10.0, {.v_max = 50.0, .i_max = 0.0}).i == DirectQuadrature<double>{});
        CHECK(PMSMModel{.R = 1.0, .Ld = 1e-3, .Lq = 1e-3}.current_reference(1.0, 10.0, {.v_max = 50.0, .i_max = 10.0}).torque == 0.0);
    }

    TEST_CASE_TEMPLATE("an argument that is not finite gives no current", T, float, double) {
        const auto pm = damp::as<T>(kInterior);
        const auto im = damp::as<T>(kInduction);
        const auto dc = damp::as<T>(SEPEXModel{.Ra = 0.02, .Laf = 0.01});
        const T    one{10};
        for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>(), -test::runtime_inf<T>()}) {
            for (int k = 0; k < 4; ++k) {
                const T             torque = k == 0 ? bad : one;
                const T             speed = k == 1 ? bad : one;
                const DriveLimit<T> limit{.v_max = k == 2 ? bad : one, .i_max = k == 3 ? bad : one};
                CHECK(pm.current_reference(torque, speed, limit).limited);
                CHECK(pm.current_reference(torque, speed, limit).i == DirectQuadrature<T>{});
                CHECK(im.current_reference(torque, speed, limit, T{5}).i == DirectQuadrature<T>{});
                CHECK(dc.current_reference(torque, speed, limit, T{5}).i_a == T{0});
            }
            CHECK(im.current_reference(one, one, {.v_max = one, .i_max = one}, bad).i == DirectQuadrature<T>{});
        }
    }

    TEST_CASE("a loop on the voltage around the plan takes up magnets and inductances that are not the model's") {
        // Twice the base speed of 20 N·m at 40 V: weakened, and the real motor needs more voltage than planned
        constexpr double v_max = 40.0;
        constexpr double i_max = 150.0;
        const double     speed = 2 * kInterior.base_speed(kInterior.mtpa(20.0), v_max);
        auto             cold = kInterior;
        cold.lambda *= 1.08;
        cold.Lq *= 1.15;
        for (const double torque : {10.0, 40.0}) {
            CAPTURE(torque);
            const auto nominal = run_with_plan(kInterior, torque, speed, v_max, i_max, true);
            CHECK(nominal.voltage == doctest::Approx(0.95 * v_max).epsilon(0.01));
            CHECK(nominal.tracking < 0.5);
            const auto open = run_with_plan(cold, torque, speed, v_max, i_max, false);
            const auto closed = run_with_plan(cold, torque, speed, v_max, i_max, true);
            CHECK(open.voltage > 0.999 * v_max); // out of voltage
            CHECK(open.tracking > 5.0);          // and the current is not the reference's
            CHECK(closed.voltage == doctest::Approx(0.95 * v_max).epsilon(0.01));
            CHECK(closed.tracking < 0.5);
            const double best = damp::min(torque, most_torque(cold, 1.0, speed, 0.95 * v_max, i_max));
            CHECK(closed.torque > 0.93 * best); // of what this motor could do with that voltage
        }
        // Hot: weaker magnets leave voltage over, and the trim rests at 0
        auto hot = kInterior;
        hot.lambda *= 0.9;
        const auto warm = run_with_plan(hot, 10.0, speed, v_max, i_max, true);
        CHECK(warm.voltage < 0.95 * v_max);
        CHECK(warm.tracking < 0.5);
    }

    TEST_CASE("the induction motor's tick finds its flux, and makes the torque of the reference, on the six windings") {
        // kInduction's windings at a held speed, its currents regulated in the frame that the tick turns by itself
        const auto&                                     m = kInduction;
        const test::InductionCoils                      coils{.Rs = m.Rs, .Rr = m.Rr, .leakage_s = m.Ls - m.Lm, .leakage_r = m.Lr - m.Lm, .mutual = m.Lm / 1.5};
        const test::PhaseMotor<6, test::InductionCoils> machine{.coils = coils, .pole_pairs = 2.0, .J = 1e9};
        constexpr double                                kTs = 1e-4;
        constexpr float                                 kTsf = 1e-4F;
        constexpr auto                                  kMotor = kInduction.as<float>();
        struct Case {
            float speed;
            float torque;
        };
        for (const Case& at : {Case{20.0F, 15.0F}, Case{20.0F, -15.0F}, Case{80.0F, 4.0F}, Case{80.0F, -6.0F}}) { // below the base speed, and at twice that
            CAPTURE(at.speed);
            CAPTURE(at.torque);
            FOController<float>     foc{design::foc(m, kTs, {.bandwidth = 1000.0})};
            TurnPhase<float>        theta{};
            float                   flux = 0.01F;
            CurrentReference<float> ref{};
            auto                    y = machine.with_currents({}, 0.0, 2 * kPi * static_cast<double>(at.speed));
            double                  torque = 0;
            double                  volts = 0;
            for (int k = 0; k < 15000; ++k) { // 1.5 s, ten of the rotor's time constants
                const auto now = machine.currents(y);
                const auto i = clarke_park_transform(ColVec{static_cast<float>(now[0]), static_cast<float>(now[1]), static_cast<float>(now[2])}, theta);
                ref = kMotor.current_reference(at.torque, at.speed, {.v_max = 200.0F, .i_max = 30.0F}, 8.0F);
                flux += (kTsf / kMotor.rotor_time_constant()) * ((kMotor.Lm * i.d) - flux);
                const float f_slip = kMotor.slip_frequency(flux, i.q);
                const float turn = (static_cast<float>(kMotor.pole_pairs) * at.speed) + f_slip; // [Hz]
                const auto  v_dq = foc.step(ref.i, i, at.speed, 230.0F);
                const auto  v = inverse_park_clarke_transform(v_dq, theta + TurnStep{0.5F * turn * kTsf});
                volts = static_cast<double>(v_dq.abs());
                theta += TurnStep{turn * kTsf};
                for (int j = 0; j < 2; ++j) {
                    y = test::rk4([&](double /*t*/, const std::array<double, 8>& z) { return machine.derivative(z, {v[0], v[1], v[2], 0.0, 0.0, 0.0}); }, 0.0, y, kTs / 2);
                }
                torque = machine.torque(machine.currents(y), machine.pole_pairs * y[6]);
            }
            CHECK_FALSE(ref.limited);
            CHECK(static_cast<double>(flux) == doctest::Approx(m.Lm * static_cast<double>(ref.i.d)).epsilon(0.01));
            CHECK(torque == doctest::Approx(static_cast<double>(at.torque)).epsilon(0.02));
            CHECK(volts <= 200.0 * 1.02); // and the voltage of the plan
            CHECK((volts > 200.0 * 0.98) == (at.speed > 50.0F));
        }
    }

    TEST_CASE("a voltage that follows the frequency turns an induction motor, a slip below it, under a load") {
        // The tick of the model's page, on the six windings: 4 V a hertz and 8 V of boost, up to 40 Hz in a second
        const auto&                                     m = kInduction;
        const test::InductionCoils                      coils{.Rs = m.Rs, .Rr = m.Rr, .leakage_s = m.Ls - m.Lm, .leakage_r = m.Lr - m.Lm, .mutual = m.Lm / 1.5};
        const test::PhaseMotor<6, test::InductionCoils> machine{.coils = coils, .pole_pairs = 2.0, .J = m.J, .load = 8.0};
        constexpr double                                kTs = 2e-4;
        constexpr float                                 kTsf = 2e-4F;
        constexpr float                                 kRamp = 40.0F; // [Hz/s]
        TurnPhase<float>                                theta{};
        float                                           frequency = 0.0F;
        auto                                            y = machine.with_currents({}, 0.0, 0.0);
        for (int k = 0; k < 10000; ++k) { // 2 s
            frequency += damp::clamp(40.0F - frequency, -kRamp * kTsf, kRamp * kTsf);
            theta += TurnStep{frequency * kTsf};
            const float length = damp::min(8.0F + (4.0F * damp::abs(frequency)), 200.0F);
            const auto  v = inverse_park_clarke_transform(DirectQuadrature<float>{.d = length, .q = 0.0F}, theta);
            y = test::rk4([&](double /*t*/, const std::array<double, 8>& z) { return machine.derivative(z, {static_cast<double>(v[0]), static_cast<double>(v[1]), static_cast<double>(v[2]), 0.0, 0.0, 0.0}); }, 0.0, y, kTs);
        }
        const double speed = y[7] / (2 * kPi);
        const double synchronous = 40.0 / 2.0;
        CHECK(speed < synchronous);
        CHECK(speed > 0.93 * synchronous);
        // and by the slip that the model has for that torque at the flux that the voltage holds
        const double flux = m.Lm * 168.0 / (2 * kPi * 40.0 * m.Ls);
        const double i_q = 8.0 / m.torque(flux, 1.0);
        CHECK(synchronous - speed == doctest::Approx(m.slip_frequency(flux, i_q) / 2.0).epsilon(0.15));
    }

    TEST_CASE("the ceiling keeps the battery's current at its limits, driving, braking, and at standstill") {
        // The current follows its reference within a few ticks; the bus's current is the power into the motor over its voltage
        constexpr auto  battery = Bounds<1, float>{.lower = -5.0F, .upper = 20.0F};
        constexpr float v_dc = 48.0F;
        constexpr auto  m = kSurface.as<float>();
        struct Case {
            float speed;
            float torque;
            float bus; ///< where it settles [A]
        };
        for (const Case& at : {Case{80.0F, 10.0F, 20.0F}, Case{80.0F, -10.0F, -5.0F}, Case{0.0F, 10.0F, 20.0F}, Case{5.0F, 10.0F, 20.0F}, Case{80.0F, 1.0F, 0.0F}}) {
            CAPTURE(at.speed);
            CAPTURE(at.torque);
            DirectQuadrature<float> i{0.0F, at.torque > 0.0F ? 0.5F : -0.5F}; // a current to scale from
            float                   bus = 0;
            float                   last = 0;
            float                   highest = 0;
            for (int k = 0; k < 400; ++k) {
                const auto  v = m.voltage(i, at.speed);
                const float ceiling = bus_current_ceiling(i.abs(), m.power(v, i), m.copper_loss(i), v_dc, battery);
                const auto  ref = m.current_reference(at.torque, at.speed, {.v_max = 100.0F, .i_max = damp::min(150.0F, ceiling)});
                i += (ref.i - i) * 0.2F;
                last = bus;
                bus = m.power(m.voltage(i, at.speed), i) / v_dc;
                highest = damp::max(highest, damp::abs(bus));
            }
            if (at.bus != 0.0F) {
                CHECK(bus == doctest::Approx(at.bus).epsilon(1e-4));
                CHECK(highest <= damp::abs(at.bus) * 1.001F); // no overshoot on the way
            } else {
                CHECK(m.torque(i) == doctest::Approx(1.0).epsilon(1e-4)); // the limit is far
            }
            CHECK(bus == doctest::Approx(last).epsilon(1e-5)); // no chatter
        }
        static_assert(bus_current_ceiling(10.0, 480.0, 0.0, 48.0, Bounds<1, double>{.lower = {-5.0}, .upper = {20.0}}) == 20.0);
        static_assert(bus_current_ceiling(0.0, 0.0, 0.0, 48.0, Bounds<1, double>{.lower = {-5.0}, .upper = {20.0}}) == numeric_limits<double>::max());
        static_assert(bus_current_ceiling(10.0, 480.0, 50.0, 48.0, Bounds<1, double>{}) == numeric_limits<double>::max());
    }

    TEST_CASE("the flux from a datasheet's constants is the one whose back-EMF and torque the datasheet means") {
        // 270 RPM/V: turned at 270 RPM, the peak between two terminals is 1 V
        const double                    lambda = flux_from_Kv(270.0, 7);
        const test::SynchronousCoils<3> coils{.flux = lambda};
        const double                    omega = 270.0 / 60 * 2 * kPi * 7;
        double                          peak = 0;
        for (int k = 0; k < 3600; ++k) {
            const double theta = k * kPi / 1800;
            const auto   between = [&](double a) { return coils.magnet(0, a) - coils.magnet(1, a); };
            peak = damp::max(peak, omega * (between(theta + 1e-5) - between(theta - 1e-5)) / 2e-5);
        }
        CHECK(peak == doctest::Approx(1.0).epsilon(1e-5));
        // And the torque constant of such a motor per ampere of the phase current's peak, 8.27/Kv
        CHECK(PMSMModel{.lambda = lambda, .pole_pairs = 7}.torque_constant() == doctest::Approx(8.27 / 270).epsilon(1e-3));
        CHECK(flux_from_torque_constant(PMSMModel{.lambda = lambda, .pole_pairs = 7}.torque_constant(), 7) == doctest::Approx(lambda));
        static_assert(damp::abs(flux_from_torque_constant(0.2, 50, 2) - 0.004) < 1e-15);
        static_assert(damp::abs((flux_from_Kv(270.0F, 7) * 270.0F * 7.0F) - 5.5133F) < 1e-3F);
    }
}
