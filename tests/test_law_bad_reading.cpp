// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// A law does not test its arguments (docs/guide.md, "Tick"), but a filter refuses a reading that is not
// finite. On a law that runs on one, a NaN or ±Inf reading costs that reading alone: time goes on, so the
// filter predicts, the delay states move, and the law commands from the prediction. An LQGI's integrators,
// which would read it, hold (#585): before, they took it, the clamp turned the command into one of its
// limits, and the law stayed there with valid() true.

#include <cmath>
#include <cstddef>

#include "damp/controllers/adrc.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {

// ---- the plant ----------------------------------------------------------------------------------

constexpr double     kTs = 0.02;                                                                                       // [s]
constexpr StateSpace kPlant{.A = Matrix{{0.0, 1.0}, {0.0, -1.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}}; // 1/(s(s+1))
constexpr double     kMax = 24.0;                                                                                      // |u|

constexpr design::LQRCost             kCost{.Q = diag(100.0, 1.0), .R = 0.01};
constexpr design::KalmanNoise         kNoise{.Q = diag(0.01, 1.0), .R = 1e-6};
constexpr design::InputDisturbance    kLoad{.walk = 100.0};
constexpr design::MeasuredDisturbance kPush{.Bd = Matrix{{0.0}, {1.0}}};
constexpr design::ActuatorLimits      kInput{.lower = {-kMax}, .upper = {kMax}};
constexpr design::ActuatorRateLimits  kRate{.lower = {-600.0}, .upper = {600.0}}; // per second
constexpr design::IntegralAction      kIntegral{.Q = 400.0};
constexpr design::IntegralAction      kTracking{.Q = 400.0, .tracking_time = 0.1};
constexpr design::InputDelay<2>       kLate{2 * kTs};
constexpr design::OperatingPoint      kFar{.x = {4096.0, 0.0}, .u = {3.0}, .y = {4096.0}};
constexpr design::TrackedOutputs<0>   kTracked{};
constexpr design::MPCCost             kMpcCost{.Qy = 100.0, .Rdu = 1e-5};

/// How a loop meets the plant.
struct Loop {
    double y_op{0.0}; ///< The point's output
    double u_op{0.0}; ///< The point's input
    double load{0.0}; ///< A load on the input, measured where the law takes d
    size_t late{0};   ///< Periods an input takes to arrive
};

/// The plant sampled exactly under a held input, with the load and the point's input on it, at rest at the point.
struct Plant {
    Loop   loop;
    double x1{0.0};
    double x2{0.0};
    double sent[3]{}; ///< The inputs on their way, the newest first

    explicit Plant(const Loop& l) : loop(l), sent{l.u_op, l.u_op, l.u_op} {}

    void step(double u) {
        sent[2] = sent[1];
        sent[1] = sent[0];
        sent[0] = u;
        const double v = sent[loop.late] + loop.load - loop.u_op;
        const double a = std::exp(-kTs);
        x1 += ((1.0 - a) * x2) + ((kTs - (1.0 - a)) * v);
        x2 = (a * x2) + ((1.0 - a) * v);
    }
};

// ---- the ticks ----------------------------------------------------------------------------------

/// Calls @p f with the reference one unit past the point, and the measured load where the law takes one.
template<typename T, typename Law, typename F>
auto with_reference(Law& law, const Plant& plant, const F& f) {
    const ColVec<1, T> y_ref{static_cast<T>(plant.loop.y_op + 1.0)};
    const ColVec<1, T> d{static_cast<T>(plant.loop.load)};
    if constexpr (requires { law.control(y_ref, d); }) {
        return f(y_ref, d);
    } else {
        return f(y_ref);
    }
}

/// One tick on the reading @p y: step(), or its parts in the low-latency order, where the command goes out before the next predict.
template<typename T, typename Law>
T tick(Law& law, const Plant& plant, T y, bool parts) {
    if (!parts) {
        return with_reference<T>(law, plant, [&](const auto&... v) { return T{law.step(v..., ColVec<1, T>{y})}; });
    }
    law.update(ColVec<1, T>{y});
    const T u = with_reference<T>(law, plant, [&](const auto&... v) { return T{law.control(v...)}; });
    law.back_calculate(u);
    law.predict();
    return u;
}

template<typename T>
T reading(const Plant& plant) {
    return static_cast<T>(plant.loop.y_op + plant.x1);
}

template<typename T, typename Law>
void run(Law& law, Plant& plant, int ticks, bool parts) {
    for (int k = 0; k < ticks; ++k) {
        plant.step(static_cast<double>(tick(law, plant, reading<T>(plant), parts)));
    }
}

template<typename T>
bool inside(T u) {
    return damp::isfinite(u) && u >= static_cast<T>(-kMax) && u <= static_cast<T>(kMax);
}

/// Three bad readings in a settled loop, on step() and on the split tick: each refused, the command near the last one, and the loop comes back.
template<typename T, typename Law>
void check(const Law& fresh, const Loop& loop) {
    constexpr double kBand = 0.01; // about y_ref: a float resolves 4.9e-4 at 4096
    REQUIRE(fresh.valid());
    CHECK(fresh.last_status() == UpdateStatus::ok);
    for (const bool parts : {false, true}) {
        CAPTURE(parts);
        Law   settled = fresh;
        Plant at_rest(loop);
        run<T>(settled, at_rest, 1500, parts);
        REQUIRE(std::abs(at_rest.x1 - 1.0) < kBand);
        const double held = at_rest.sent[0];

        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            Law   law = settled;
            Plant plant = at_rest;
            for (int k = 0; k < 3; ++k) {
                const T u = tick(law, plant, bad, parts);
                CHECK(law.last_status() == UpdateStatus::refused);
                CHECK(inside(u));
                CHECK(std::abs(static_cast<double>(u) - held) < 0.2 * kMax); // the gain multiplies y's resolution at 4096
                plant.step(static_cast<double>(u));
            }
            plant.step(static_cast<double>(tick(law, plant, reading<T>(plant), parts)));
            CHECK(law.last_status() == UpdateStatus::ok);
            run<T>(law, plant, 1500, parts);
            CHECK(std::abs(plant.x1 - 1.0) < kBand);
        }
    }
}

/// The `Law` of a `constexpr` design.
template<const auto& Res, typename T>
void check_law(const Loop& loop) {
    check<T>(Law<Res, T>{}, loop);
}

/// @p res on a law made at run time, in @p T.
template<typename T, typename R>
void check_mpc(const R& res, const Loop& loop) {
    REQUIRE(res.success);
    check<T>(MPC{damp::as<T>(res)}, loop);
}

// ---- the designs --------------------------------------------------------------------------------

constexpr Loop kPlain{};
constexpr Loop kLoaded{.load = 2.0};
constexpr Loop kLoadedAtPoint{.y_op = 4096.0, .u_op = 3.0, .load = 2.0};
constexpr Loop kDelayed{.late = 2};
constexpr Loop kDelayedLoaded{.load = 2.0, .late = 2};

/// A first-order plant whose reading moves with the input of the same period.
constexpr StateSpace kFedPlant{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}, .D = Matrix{{0.5}}};

constexpr auto kLqgiFed = design::state_feedback(kFedPlant, 0.1, design::LQRCost{.Q = 1.0, .R = 1.0}, design::KalmanNoise{.Q = 1.0, .R = 0.01}, design::IntegralAction{.Q = 10.0}, kInput);
constexpr auto kLqgi = design::state_feedback(kPlant, kTs, kCost, kNoise, kIntegral, kInput);
constexpr auto kLqgiTracking = design::state_feedback(kPlant, kTs, kCost, kNoise, kTracking, kInput, kRate);
constexpr auto kLqgiFar = design::state_feedback(kPlant, kTs, kCost, kNoise, kIntegral, kInput, kFar);
constexpr auto kLqgiLate = design::state_feedback(kPlant, kTs, kCost, kNoise, kIntegral, kInput, kLate);
constexpr auto kLqg = design::state_feedback(kPlant, kTs, kCost, kNoise, kTracked, kInput);
constexpr auto kLqgDelayed = design::state_feedback(kPlant, kTs, kCost, kNoise, kTracked, kInput, kLate);
constexpr auto kLqgLoad = design::state_feedback(kPlant, kTs, kCost, kNoise, kLoad, kInput);
constexpr auto kLqgLoadFar = design::state_feedback(kPlant, kTs, kCost, kNoise, kLoad, kInput, kFar);
constexpr auto kLqgPushed = design::state_feedback(kPlant, kTs, kCost, kNoise, kTracked, kPush, kInput);
constexpr auto kLqgLate = design::state_feedback(kPlant, kTs, kCost, kNoise, kLoad, kInput, kLate);
constexpr auto kAdrc = design::adrc(kPlant, kTs, design::ADRCGains{.bandwidth = 5.0, .observer_bandwidth = 25.0}, kInput);

} // namespace

TEST_SUITE("A bad reading on a law with a filter") {
    TEST_CASE("LQGI") {
        SUBCASE("Law") { check_law<kLqgi, float>(kLoaded); }
        SUBCASE("Tunable") { check<float>(Law<kLqgi, float>::Tunable{}, kLoaded); }
        SUBCASE("Dense") { check<float>(Law<kLqgi, float>::Dense{damp::as<float>(kLqgi)}, kLoaded); }
        SUBCASE("in double") { check_law<kLqgi, double>(kLoaded); }
        SUBCASE("back-calculation and a move limit") { check_law<kLqgiTracking, float>(kLoaded); }
        SUBCASE("about a point") { check_law<kLqgiFar, float>(kLoadedAtPoint); }
        SUBCASE("an input delay") { check_law<kLqgiLate, float>(kDelayedLoaded); }
    }

    TEST_CASE("LQG") {
        SUBCASE("no disturbance model") { check_law<kLqg, float>(kPlain); }
        SUBCASE("a disturbance model") { check_law<kLqgLoad, float>(kLoaded); }
        SUBCASE("in double") { check_law<kLqgLoad, double>(kLoaded); }
        SUBCASE("a disturbance model about a point") { check_law<kLqgLoadFar, float>(kLoadedAtPoint); }
        SUBCASE("a measured disturbance") { check_law<kLqgPushed, float>(kLoaded); }
        SUBCASE("a disturbance model and an input delay") { check_law<kLqgLate, float>(kDelayedLoaded); }
    }

    TEST_CASE("ADRC") {
        SUBCASE("in float") { check_law<kAdrc, float>(kLoaded); }
        SUBCASE("in double") { check_law<kAdrc, double>(kLoaded); }
    }

    TEST_CASE("MPC") {
        SUBCASE("a disturbance model") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kLoad, kInput), kLoaded); }
        SUBCASE("in double") { check_mpc<double>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kLoad, kInput), kLoaded); }
        SUBCASE("a filter alone") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kTracked, kInput), kPlain); }
        SUBCASE("a measured disturbance") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kTracked, kPush, kInput), kLoaded); }
        SUBCASE("a disturbance model and an input delay") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kLoad, kInput, kLate), kDelayedLoaded); }
    }

    //! The estimate starts at the plant's state and the model is the plant's, so the prediction is the state:
    //! through an outage in the middle of the rise, the commands are those of a twin that read every sample.
    //! A law whose filter or delay states stood still for a tick would be late from there on.
    TEST_CASE_TEMPLATE("time goes on through an outage", T, float, double) {
        const auto outage = [](auto law, const Loop& loop) {
            for (const bool parts : {false, true}) {
                CAPTURE(parts);
                auto   blind = law;
                auto   twin = law;
                Plant  plant(loop);
                double worst = 0.0;
                double largest = 0.0;
                for (int k = 0; k < 60; ++k) {
                    const T y = reading<T>(plant);
                    const T u = tick(twin, plant, y, parts);
                    const T v = tick(blind, plant, (k >= 5 && k < 25) ? runtime_nan<T>() : y, parts);
                    worst = std::fmax(worst, std::abs(static_cast<double>(u) - static_cast<double>(v)));
                    largest = std::fmax(largest, std::abs(static_cast<double>(u)));
                    plant.step(static_cast<double>(u));
                }
                CHECK(largest > 1.0); // the plant was moving
                CHECK(worst < 1e4 * static_cast<double>(eps<T>()) * largest);
            }
        };
        SUBCASE("LQG") { outage(Law<kLqg, T>{}, kPlain); }
        SUBCASE("LQG with an input delay") { outage(Law<kLqgDelayed, T>{}, kDelayed); }
        SUBCASE("MPC") { outage(MPC{damp::as<T>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kTracked, kInput))}, kPlain); }
        SUBCASE("MPC with an input delay") { outage(MPC{damp::as<T>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kTracked, kInput, kLate))}, kDelayed); }
    }

    //! The integrators hold through a refused reading: they take neither it nor the last good error again. A
    //! clamp reported after it still counts, as the input the filter predicts with. With a feedthrough the
    //! error is of the input applied too, which the outage's own commands move.
    TEST_CASE_TEMPLATE("an LQGI's integrators hold through an outage, and its filter does not", T, float, double) {
        const auto hold = [](auto law) {
            const Plant plant(kPlain);
            const T     good = static_cast<T>(0.99); // y_ref is 1
            for (int k = 0; k < 5; ++k) {
                static_cast<void>(tick(law, plant, good, false));
            }
            law.predict(); // the last good error, taken
            const T xi = law.integral.xi(0);
            CHECK(damp::abs(xi) > T{0});
            law.update(ColVec<1, T>{runtime_nan<T>()});
            static_cast<void>(with_reference<T>(law, plant, [&](const auto&... v) { return law.control(v...); }));
            law.predict();
            CHECK(law.integral.xi(0) == xi);
            T    last = law.last_command();
            bool moved = false;
            for (int k = 0; k < 5; ++k) { // the law's own commands
                const T u = tick(law, plant, runtime_nan<T>(), k % 2 == 0);
                moved = moved || u != last;
                last = u;
            }
            CHECK(moved);
            CHECK(law.integral.xi(0) == xi);
            const auto before = law.state_estimate();
            for (int k = 0; k < 50; ++k) {
                static_cast<void>(tick(law, plant, runtime_nan<T>(), false));
                law.back_calculate(T{1});
                CHECK(law.last_command() == T{1});
            }
            CHECK(law.integral.xi(0) == xi);
            CHECK(damp::abs(law.state_estimate()(0) - before(0)) > static_cast<T>(0.01)); // the filter went on
        };
        hold(Law<kLqgi, T>{});
        hold(typename Law<kLqgi, T>::Tunable{});
        hold(typename Law<kLqgi, T>::Dense{damp::as<T>(kLqgi)});
        hold(Law<kLqgiFed, T>{});
        hold(typename Law<kLqgiFed, T>::Dense{damp::as<T>(kLqgiFed)});
    }
}
