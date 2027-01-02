// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_redesign.cpp
 * @brief Adaptive MPC (#458): MPC::set_gains(res) against a law built from the same design, what it keeps, what it
 *        refuses, and a loop on a plant linearized again at each tick
 */

#include <cmath>
#include <cstddef>

#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;

namespace {

constexpr double kTs = 0.1; // [s]

/** @brief A mass whose input gain is @p p. */
constexpr StateSpace<2, 1, 1> axis_at(double p) { return {.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {p}}, .C = Matrix{{1.0, 0.0}}}; }

constexpr design::MPCCost            kCost{.Qy = 10.0, .Rdu = 0.1};
constexpr design::ActuatorLimits     kForce{.lower = {-1.0}, .upper = {1.0}};
constexpr design::ActuatorRateLimits kSlew{.lower = {-4.0}, .upper = {4.0}}; // 0.4 a tick
constexpr design::KalmanNoise        kNoise{.Q = diag(1e-4, 1e-3), .R = 1e-4};

// each design call as a function of the model's gain, on the state and through a filter
constexpr auto on_state = [](double p) { return design::mpc<12, 4>(axis_at(p), kTs, kCost, kForce, kSlew, design::TrackedOutputs{}); };
constexpr auto free_at = [](double p) { return design::mpc<12, 4>(axis_at(p), kTs, kCost, design::TrackedOutputs{}); };
constexpr auto offset_free = [](double p) { return design::mpc<12, 4>(axis_at(p), kTs, kCost, kForce, kSlew, kNoise, design::InputDisturbance{.walk = 0.1}); };
constexpr auto late = [](double p) { return design::mpc<12, 4>(axis_at(p), kTs, kCost, kForce, kNoise, design::InputDisturbance{.walk = 0.1}, design::InputDelay<2>{0.15}); };
constexpr auto coupled = [](double p) {
    return design::mpc<12, 4>(axis_at(p), kTs, kCost, kForce, kSlew, design::TrackedOutputs{}, design::CoupledLimits{.Eu = 1.0, .Ey = 0.5, .upper = {0.8}});
};
constexpr auto soft = [](double p) {
    return design::mpc<8, 3>(
        axis_at(p), kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.1, .Ru = 0.01}, kForce, design::TrackedOutputs{}, design::HoldSteps{1, 2, 5},
        design::OutputLimits{.outputs = {0}, .lower = {-2.0}, .upper = {0.6}, .softness = {.lower = {p}, .upper = {p}}}
    );
};
constexpr auto whole = [](double p) {
    return design::mpc<6, 3>(axis_at(p), kTs, kCost, design::ActuatorLimits{.lower = {-3.0}, .upper = {3.0}}, design::IntegerInputs{0}, design::TrackedOutputs{});
};

/** @brief The mass at rest at x, held there by the force p-dependent: a point per design. */
constexpr auto about_point = [](double p) {
    const design::OperatingPoint<2, 1, 1, double> at{.x = {0.2 * p, 0.0}, .u = {0.1 * p}, .y = {0.2 * p}};
    return design::mpc<12, 4>(axis_at(p), kTs, kCost, kForce, kSlew, kNoise, design::InputDisturbance{.walk = 0.1}, at);
};

/** @brief The mass over a tick under the force @p u and a load of 0.1. */
template<typename T>
constexpr void move(ColVec<2, T>& x, T gain, T u) {
    const T ts = static_cast<T>(kTs / 10.0);
    for (int i = 0; i < 10; ++i) {
        x(0) += ts * x(1);
        x(1) += ts * ((gain * (u + static_cast<T>(0.1))) - (static_cast<T>(0.5) * x(1)));
    }
}

/** @brief One tick of @p law, on the state or on the position it reads. */
template<typename T, typename Law>
constexpr T tick(Law& law, T r, const ColVec<2, T>& x) {
    if constexpr (requires { law.step(r, x); }) {
        return law.step(r, x);
    } else {
        return law.step(r, x(0));
    }
}

/**
 * @brief The largest difference between the commands of @p law, redesigned with set_gains, and of laws built from each
 *        design that take over the last command and the filter, over a move with a load; every redesign is taken
 */
template<typename T, typename Law, typename Design>
double apart_from_built(Law law, const Design& design_at) {
    MPC          built{damp::as<T>(design_at(1.0))};
    ColVec<2, T> x{};
    double       worst = 0.0;
    for (int k = 0; k < 60; ++k) {
        const T    p = static_cast<T>(1 << ((k / 7) % 3));
        const auto next = damp::as<T>(design_at(static_cast<double>(p)));
        CHECK(law.set_gains(next));
        MPC taken{next};
        taken.back_calculate(built.last_command());
        if constexpr (requires { taken.estimator.set_gains(next.estimator); }) {
            taken.estimator = built.estimator;
            CHECK(taken.estimator.set_gains(next.estimator));
        }
        built = taken;
        const T r = (k < 30) ? T{1} : T{0};
        const T a = tick<T>(built, r, x);
        const T b = tick<T>(law, r, x);
        worst = std::max(worst, std::abs(static_cast<double>(a - b)));
        move(x, p, a);
    }
    return worst;
}

template<typename T>
constexpr double kTol = std::is_same_v<T, float> ? 2e-5 : 1e-12;

} // namespace

TEST_SUITE("MPC redesign") {
    TEST_CASE_TEMPLATE("after set_gains(res) the law is the one built from the design, for every kind of MPC", T, double, float) {
        const auto check = [](const auto& design_at) {
            const auto start = damp::as<T>(design_at(1.0));
            REQUIRE(start.success);
            CHECK(apart_from_built<T>(MPC{start}, design_at) <= kTol<T>);
        };
        check(on_state);
        check(free_at);
        check(offset_free);
        check(late);
        check(coupled);
        check(soft);
        check(whole);
        check(about_point);
    }

    TEST_CASE_TEMPLATE("another solver starts over on the new QP, with its settings", T, double, float) {
        const auto   one = damp::as<T>(on_state(1.0));
        const auto   four = damp::as<T>(on_state(4.0));
        const auto   admm = ADMMSolver{ADMMSpec<T>{.rho = T{0.5}}};
        MPC          law{one, admm};
        MPC          built{four, admm};
        ColVec<2, T> x{static_cast<T>(0.2), T{0}};
        static_cast<void>(law.step(T{1}, x));
        CHECK(law.set_gains(four));
        built.back_calculate(law.last_command());
        for (int k = 0; k < 10; ++k) {
            const T u = built.step(T{1}, x);
            CHECK(std::abs(static_cast<double>(law.step(T{1}, x) - u)) <= 1e-6);
            move(x, T{4}, u);
        }
    }

    TEST_CASE_TEMPLATE("it goes on a constexpr design's ::Tunable and ::Dense, from a design in another scalar too", T, double, float) {
        static constexpr auto kState = on_state(1.0);
        static constexpr auto kFilter = offset_free(1.0);
        static constexpr auto kFree = free_at(1.0); // without u rows on its ::Tunable
        CHECK(apart_from_built<T>(typename Law<kState, T>::Tunable{}, on_state) <= kTol<T>);
        CHECK(apart_from_built<T>(typename Law<kFilter, T>::Tunable{}, offset_free) <= kTol<T>);
        CHECK(apart_from_built<T>(typename Law<kFree, T>::Tunable{}, free_at) <= kTol<T>);
        CHECK(apart_from_built<T>(typename Law<kFilter, T>::Dense{damp::as<T>(kFilter)}, offset_free) <= kTol<T>);

        typename Law<kFilter, float>::Tunable law;
        CHECK(law.set_gains(offset_free(2.0))); // in double
        static_assert(!requires(Law<kState, float>& fixed) { fixed.set_gains(kState); });
    }

    TEST_CASE_TEMPLATE("the last command, the estimate, and the limits in force stay", T, double, float) {
        MPC          law{damp::as<T>(offset_free(1.0))};
        ColVec<2, T> x{};
        for (int k = 0; k < 40; ++k) {
            move(x, T{1}, law.step(T{1}, x(0)));
        }
        REQUIRE(law.set_limits(design::ActuatorLimits{.lower = {T{-0.25}}, .upper = {T{0.25}}}));
        const T    held = law.last_command();
        const auto before = law.state_estimate();
        CHECK(law.set_gains(damp::as<T>(offset_free(1.0))));
        CHECK(law.last_command() == held);
        CHECK(law.state_estimate() == before); // the same model
        CHECK(law.actuator_limits().upper[0] == T{0.25});
        REQUIRE(law.set_gains(damp::as<T>(offset_free(4.0))));
        CHECK(law.last_command() == held);
        CHECK(law.state_estimate() == before); // another one, too
        CHECK(law.actuator_limits().upper[0] == T{0.25});
        for (int k = 0; k < 20; ++k) {
            const T u = law.step(T{5}, x(0));
            CHECK(u <= T{0.25});
            move(x, T{4}, u);
        }
        CHECK(test::within_ulps(law.last_command(), T{0.25}));
    }

    TEST_CASE("a design it cannot take leaves it as it was") {
        const auto refused = [](auto law, const auto& result) {
            const auto untouched = law;
            ColVec<2>  x{0.3, 0.1};
            CHECK_FALSE(law.set_gains(result));
            auto same = untouched;
            for (int k = 0; k < 5; ++k) {
                CHECK(tick<double>(law, 1.0, x) == tick<double>(same, 1.0, x));
            }
        };
        const MPC law{on_state(1.0)};
        auto      failed = on_state(2.0);
        failed.success = false;
        refused(law, failed);
        refused(law, design::mpc<12, 4>(axis_at(test::runtime_nan()), kTs, kCost, kForce, kSlew, design::TrackedOutputs{}));
        refused(law, design::mpc<12, 4>(axis_at(1.0), 2.0 * kTs, kCost, kForce, kSlew, design::TrackedOutputs{}));

        // another list of states, other combinations, and an invariant set built for other limits
        const auto on = [](size_t state) {
            return design::mpc<12, 4>(axis_at(1.0), kTs, kCost, kForce, design::TrackedOutputs{}, design::StateLimits{.states = {state}, .upper = {0.7}});
        };
        refused(MPC{on(0)}, on(1));
        refused(MPC{coupled(1.0)}, design::mpc<12, 4>(axis_at(1.0), kTs, kCost, kForce, kSlew, design::TrackedOutputs{}, design::CoupledLimits{.Eu = 1.0, .Ey = 0.4, .upper = {0.8}}));
        const auto safe = [](double p, double most) {
            return design::mpc<4, 4>(
                StateSpace<2, 1, 1>{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {p}}, .C = Matrix{{1.0, 0.0}}}, kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.01},
                design::ActuatorLimits{.lower = {-most}, .upper = {most}}, design::OutputLimits{.outputs = {0}, .lower = {-5.0}, .upper = {5.0}}, design::InvariantSet<64>{},
                design::TrackedOutputs{}
            );
        };
        MPC set{safe(1.0, 1.0)};
        REQUIRE(set.valid());
        refused(set, safe(1.0, 2.0));
        CHECK(set.set_gains(safe(2.0, 1.0)));

        // a nonzero where the ::Tunable's design has an exact 0
        static constexpr auto kFilter = offset_free(1.0);
        auto                  full = axis_at(1.0);
        full.A(1, 0) = -1.0;
        full.A(0, 0) = -0.1;
        refused(typename Law<kFilter, double>::Tunable{}, design::mpc<12, 4>(full, kTs, kCost, kForce, kSlew, kNoise, design::InputDisturbance{.walk = 0.1}));
    }

    TEST_CASE("a law without a design starts on the one it is given, and the redesign is constant-evaluated") {
        MPC<decltype(on_state(1.0).mpc)::shape, double> law{};
        CHECK_FALSE(law.valid());
        CHECK(law.set_gains(on_state(2.0)));
        CHECK(law.valid());
        CHECK(law.sample_time() == kTs);

        constexpr bool kTicks = [] {
            MPC       running{on_state(1.0)};
            ColVec<2> x{0.0, 0.0};
            move(x, 2.0, running.step(1.0, x));
            const bool   taken = running.set_gains(on_state(2.0));
            const double u = running.step(1.0, x);
            return taken && u > 0.4 && u <= 0.8; // a move of at most 0.4 from the last command, 0.4
        }();
        static_assert(kTicks);
    }

    TEST_CASE("on a pendulum linearized again each tick it swings to a far angle, where the first model's law does not hold") {
        // θ̈ = −30·sin θ − θ̇ + 20·u, from hanging to 150° from there, past the horizontal: the model's stiffness changes
        // its sign on the way. The constant that a linearization away from rest leaves is a measured disturbance held at 1.
        constexpr double kStep = 0.02;
        const auto       model_at = [](const ColVec<2, float>& x, float u) {
            const float s = damp::sin(x(0));
            const float c = damp::cos(x(0));
            const float a = -30.0F * c;
            const float left = (-30.0F * s) - (a * x(0)); // f(x, u) less A·x + B·u
            static_cast<void>(u);
            return StateSpace<2, 2, 1, float>{.A = {{0.0F, 1.0F}, {a, -1.0F}}, .B = {{0.0F, 0.0F}, {20.0F, left}}, .C = {{1.0F, 0.0F}}};
        };
        const auto design_at = [&](const StateSpace<2, 2, 1, float>& m) {
            const StateSpace<2, 1, 1, float> plant{.A = m.A, .B = mat::block<2, 1>(m.B, 0, 0), .C = m.C};
            return design::mpc<20, 5>(
                plant, static_cast<float>(kStep), design::MPCCost{.Qy = 10.0F, .Rdu = 0.05F}, design::ActuatorLimits{.lower = {-3.0F}, .upper = {3.0F}}, design::TrackedOutputs{},
                design::MeasuredDisturbance{.Bd = Matrix<2, 1, float>(mat::block<2, 1>(m.B, 0, 1))}
            );
        };
        const auto run = [&](bool adapts) {
            const float      goal = 2.618F;
            ColVec<2, float> x{};
            MPC              law{design_at(model_at(x, 0.0F))};
            float            worst = 0.0F; // over the last second
            for (int k = 0; k < 300; ++k) {
                if (adapts) {
                    REQUIRE(law.set_gains(design_at(model_at(x, law.last_command()))));
                }
                const float u = law.step(goal, 1.0F, x);
                for (int i = 0; i < 20; ++i) {
                    const float ts = static_cast<float>(kStep / 20.0);
                    x(1) += ts * ((-30.0F * damp::sin(x(0))) - x(1) + (20.0F * u));
                    x(0) += ts * x(1);
                }
                worst = (k >= 250) ? std::max(worst, std::abs(x(0) - goal)) : 0.0F;
            }
            return worst;
        };
        const float adaptive = run(true);
        const float fixed = run(false);
        MESSAGE("error over the last second: adaptive ", adaptive, " rad, fixed ", fixed, " rad");
        CHECK(adaptive < 0.01F);
        CHECK(fixed > 0.2F);
    }
}
