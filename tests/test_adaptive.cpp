// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_adaptive.cpp
 * @brief design::adaptive (#458): set_plant(plant) against set_gains(res) of the same design, on every family it takes,
 *        what it refuses, and an MPC on a pendulum linearized again at each tick
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

constexpr double kTs = 0.01; // [s]

/** @brief A cart of the mass @p m under the friction @p b: the force to the position. */
template<typename T>
struct Cart {
    T m{1}; ///< [kg]
    T b{1}; ///< [N·s/m]
};

/** @brief Its model. */
template<typename T>
constexpr StateSpace<2, 1, 1, T> model(const Cart<T>& p) {
    return {.A = {{T{0}, T{1}}, {T{0}, -p.b / p.m}}, .B = {{T{0}}, {T{1} / p.m}}, .C = {{T{1}, T{0}}}};
}

constexpr Cart<double> kLight{.m = 1.0, .b = 1.0};
constexpr Cart<double> kHeavy{.m = 3.0, .b = 0.5};

/** @brief kTs in the scalar of the plant @p Plant. */
template<typename Plant>
constexpr auto kPeriod = static_cast<Plant::scalar>(kTs);

// outside the design functions, which are templates: there clang deduces nothing from a .Q set to a number (docs/known_limitations.md)
constexpr auto kIntegral = design::IntegralAction{.Q = 100.0};
constexpr auto kForce = design::ActuatorLimits{.lower = {-20.0}, .upper = {20.0}};

// each family's design call, on a plant or on the cart's own parameters
constexpr auto mpc_at = [](const auto& plant) { return design::mpc<20, 4>(plant, kPeriod<std::remove_cvref_t<decltype(plant)>>, design::MPCCost{.Qy = 100.0, .Rdu = 0.01}, kForce, design::TrackedOutputs{}); };
constexpr auto lqgi_at = [](const auto& cart) {
    return design::state_feedback(
        model(cart), kPeriod<decltype(model(cart))>, design::LQRCost{.Q = diag(100.0, 1.0), .R = 0.01}, design::KalmanNoise{.Q = diag(0.0, 1.0), .R = 1e-6}, kIntegral, kForce
    );
};
constexpr auto pid_at = [](const auto& plant) { return design::pid(plant, kPeriod<std::remove_cvref_t<decltype(plant)>>, design::LoopShape{.crossover = 5.0, .mode = PIDMode::PID}, kForce); };
constexpr auto filter_at = [](const auto& plant) { return design::kalman(plant, kPeriod<std::remove_cvref_t<decltype(plant)>>, design::KalmanNoise{.Q = diag(0.0, 1.0), .R = 1e-6}); };
constexpr auto sum_at = [](const auto& plant) {
    return design::augment(design::pid(plant, kPeriod<std::remove_cvref_t<decltype(plant)>>, design::LoopShape{.crossover = 5.0, .mode = PIDMode::PID}), design::dob(plant, kPeriod<std::remove_cvref_t<decltype(plant)>>, design::DOBSpec{.bandwidth = 20.0}), kForce);
};

constexpr auto kMpc = design::adaptive(model(kLight), mpc_at);
constexpr auto kLqgi = design::adaptive(kLight, lqgi_at);
constexpr auto kPid = design::adaptive(model(kLight), pid_at);
constexpr auto kFilter = design::adaptive(model(kLight), filter_at);
static_assert(kMpc && kLqgi && kPid && kFilter);

// The law is the design's ::Dense, with nothing beside it.
static_assert(sizeof(Law<kPid, float>) == sizeof(Law<kPid, float>::Dense) && sizeof(Law<kPid, float>) == sizeof(runtime_t<decltype(pid_at(model(kLight))), float>));
static_assert(sizeof(Law<kMpc, float>) == sizeof(runtime_t<decltype(mpc_at(model(kLight))), float>));

// Refused in design::adaptive: a function that holds something, and a design whose law takes no other one.
static_assert(!design::detail::design_function_holds_nothing<decltype([k = 2.0](const auto& plant) { return design::pid(plant, k); })>);
static_assert(!design::detail::design_function_holds_nothing<decltype(&model<double>)>);
static_assert(design::detail::redesigned_law<decltype(design::adrc<1>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, kTs))>);
static_assert(!design::detail::redesigned_law<decltype(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 1.0}, kTs, design::InputDelay<8>{0.05}))>);
static_assert(!design::detail::redesigned_law<decltype(design::explicit_mpc<4, 4>(mpc_at(model(kLight)), design::ExplicitRange<2, 1, 0, 1>{}))>);

/** @brief The cart over a tick under the force @p u. */
template<typename T>
void move(ColVec<2, T>& x, const Cart<double>& p, T u) {
    for (int i = 0; i < 10; ++i) {
        x(1) += static_cast<T>(kTs / 10.0) * ((u - (static_cast<T>(p.b) * x(1))) / static_cast<T>(p.m));
        x(0) += static_cast<T>(kTs / 10.0) * x(1);
    }
}

/** @brief One tick of @p law on the state or on the position. */
template<typename T, typename L>
T tick(L& law, T r, const ColVec<2, T>& x) {
    if constexpr (requires { law.step(r, x); }) {
        return law.step(r, x);
    } else {
        return law.step(r, x(0));
    }
}

/** @brief @p law told of the heavy cart with set_plant half way, and @p twin given the same design with set_gains: the same commands, bit for bit. */
template<typename T, typename L, typename Twin, typename Plant, typename Design>
void same_as_redesign(L law, Twin twin, const Plant& plant, const Design& design_at) {
    ColVec<2, T> x{};
    for (int k = 0; k < 200; ++k) {
        if (k == 60) {
            CHECK(law.set_plant(plant));
            CHECK(twin.set_gains(design_at(plant)));
        }
        const T u = tick<T>(law, T{1}, x);
        CHECK(u == tick<T>(twin, T{1}, x));
        move(x, (k < 60) ? kLight : kHeavy, u);
    }
    CHECK(static_cast<double>(damp::abs(x(0))) < 2.0);
}

} // namespace

TEST_SUITE("adaptive") {
    TEST_CASE_TEMPLATE("set_plant installs the design function's design on the new plant, on an MPC, an LQGI, a PID, and a sum", T, float, double) {
        const Cart<T> heavy{.m = static_cast<T>(kHeavy.m), .b = static_cast<T>(kHeavy.b)};
        same_as_redesign<T>(Law<kMpc, T>{}, typename Law<kMpc, T>::Dense{kMpc}, model(heavy), mpc_at);
        same_as_redesign<T>(Law<kLqgi, T>{}, Adaptive{kLqgi.as<T>()}, heavy, lqgi_at);
        same_as_redesign<T>(Law<kPid, T>{}, typename Law<kPid, T>::Tunable{}, model(heavy), pid_at);
        const auto sum = design::adaptive(model(kLight), sum_at);
        REQUIRE(sum.success);
        same_as_redesign<T>(Adaptive{sum.template as<T>()}, Adaptive{sum.template as<T>()}, model(heavy), sum_at);
    }

    TEST_CASE("a filter follows its plant, in float from a design in double") {
        Law<kFilter, float> filter;
        auto                twin = FixedGainObserver{filter_at(model(kLight)).as<float>()};
        const auto          heavy = damp::as<float>(model(kHeavy));
        CHECK(filter.set_plant(heavy));
        CHECK(twin.set_gains(filter_at(heavy)));
        for (int k = 0; k < 20; ++k) {
            static_cast<void>(filter.step(0.1F, 1.0F));
            static_cast<void>(twin.step(0.1F, 1.0F));
            CHECK(filter.state_estimate() == twin.state_estimate());
        }
    }

    TEST_CASE("a plant whose design fails, or misses its Require, changes nothing") {
        Law<kLqgi, double> law;
        auto               twin = law;
        ColVec<2>          x{};
        for (int k = 0; k < 20; ++k) {
            move(x, kLight, law.step(1.0, x(0)));
        }
        twin = law;
        CHECK_FALSE(law.set_plant(Cart<double>{.m = test::runtime_nan(), .b = 1.0}));
        CHECK_FALSE(law.set_plant(Cart<double>{.m = 0.0, .b = 1.0}));
        CHECK(decltype(kLqgi)::design_at(Cart<double>{.m = 0.0, .b = 1.0}).status == design::DesignStatus::non_finite_model);
        CHECK(law.step(1.0, x(0)) == twin.step(1.0, x(0)));

        // a plant of one number, its delay, with less margin the longer it is
        static constexpr auto kSafe = design::adaptive(0.0, [](double delay) {
            const StateSpace lag{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}};
            return design::pid(lag, kTs, design::LoopShape{.crossover = 20.0, .phase_margin = 60.0, .mode = PIDMode::PI}, design::InputDelay<4>{delay}, design::Require{.gain_margin_db = 12.0});
        });
        Law<kSafe, float>     safe;
        CHECK(safe.set_plant(0.005));
        CHECK_FALSE(safe.set_plant(0.04));
        CHECK(decltype(kSafe)::design_at(0.04).status == design::DesignStatus::margins_not_met);
    }

    TEST_CASE("the limits in force stay, a law without a design starts on its plant, and it is constant-evaluated") {
        Law<kMpc, double> law;
        REQUIRE(law.set_limits(design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}}));
        CHECK(law.set_plant(model(kHeavy)));
        CHECK(law.actuator_limits().upper[0] == 2.0);
        CHECK(law.step(50.0, ColVec{0.0, 0.0}) == 2.0);

        damp::remove_cvref_t<decltype(Adaptive{kMpc})> empty{};
        CHECK_FALSE(empty.valid());
        CHECK(empty.set_plant(model(kLight)));
        CHECK(empty.valid());

        constexpr bool kTicks = [] {
            Law<kMpc, double> running;
            const double      before = running.step(1.0, ColVec{0.0, 0.0});
            const bool        taken = running.set_plant(model(kHeavy));
            return taken && before > 0.0 && running.step(1.0, ColVec{0.0, 0.0}) >= before;
        }();
        static_assert(kTicks);
        static constinit Law<kMpc, float> ready;
        CHECK(ready.valid());
    }

    TEST_CASE("an MPC told of a pendulum's linearization each tick holds it past the horizontal") {
        // θ̈ = −30·sin θ − θ̇ + 20·u. The constant that a linearization away from rest leaves is a measured disturbance held at 1.
        struct Near {
            StateSpace<2, 1, 1, float> plant{};
            Matrix<2, 1, float>        left{};
        };
        constexpr auto linearized = [](float angle) {
            const float a = -30.0F * damp::cos(angle);
            return Near{
                .plant = {.A = {{0.0F, 1.0F}, {a, -1.0F}}, .B = {{0.0F}, {20.0F}}, .C = {{1.0F, 0.0F}}},
                .left = {{0.0F}, {(-30.0F * damp::sin(angle)) - (a * angle)}},
            };
        };
        static constexpr auto kSwing = design::adaptive(linearized(0.0F), [](const Near& at) {
            return design::mpc<20, 5>(
                at.plant, 0.02F, design::MPCCost{.Qy = 10.0F, .Rdu = 0.05F}, design::ActuatorLimits{.lower = {-3.0F}, .upper = {3.0F}}, design::TrackedOutputs{},
                design::MeasuredDisturbance{.Bd = at.left}
            );
        });
        const float           goal = 2.618F; // 150°
        const auto            run = [&](bool adapts) {
            Law<kSwing, float> law;
            ColVec<2, float>   x{};
            float              worst = 0.0F;
            for (int k = 0; k < 300; ++k) {
                if (adapts) {
                    REQUIRE(law.set_plant(linearized(x(0))));
                }
                const float u = law.step(goal, 1.0F, x);
                for (int i = 0; i < 20; ++i) {
                    x(1) += 0.001F * ((-30.0F * damp::sin(x(0))) - x(1) + (20.0F * u));
                    x(0) += 0.001F * x(1);
                }
                worst = (k >= 250) ? std::max(worst, std::abs(x(0) - goal)) : 0.0F;
            }
            return worst;
        };
        CHECK(run(true) < 0.01F);
        CHECK(run(false) > 0.2F);
    }
}
