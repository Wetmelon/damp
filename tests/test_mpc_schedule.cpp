// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Gain-scheduled MPC (#457): design::schedule on design::mpc designs. The checks of the table, a table of
// equal designs against the plain law, the law after a switch against the point's own with the same memory,
// the limits and the rate limit across a switch, the hysteresis, the operating point carried over, the
// estimate moved onto the next model with the motion kept, and what a table refuses.

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/law.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "ulps.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.1; // [s]

// A double integrator whose input gain is the scheduling variable
constexpr StateSpace<2, 1, 1> axis_at(double p) { return {.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {p}}, .C = Matrix{{1.0, 0.0}}}; }

constexpr design::ActuatorLimits     kForce{.lower = {-1.0}, .upper = {1.0}};
constexpr design::ActuatorRateLimits kSlew{.lower = {-4.0}, .upper = {4.0}}; // 0.4 a tick

constexpr auto axis_mpc_at(double p) {
    return design::mpc<12, 4>(axis_at(p), kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.1}, kForce, kSlew, design::TrackedOutputs{});
}

static constexpr auto kAxisTable = design::schedule({1.0, 2.0, 4.0}, axis_mpc_at);
static constexpr auto kEqualTable = design::schedule({1.0, 2.0, 4.0}, [](double) { return axis_mpc_at(2.0); });
static constexpr auto kAxisTwo = axis_mpc_at(2.0);
static constexpr auto kHeldTable = design::schedule({1.0, 2.0, 4.0}, axis_mpc_at, design::SwitchHysteresis{.margin = 0.2});

// The axis with its force and position limited together, u + 0.5·y ≤ 0.8, the same row in every design
constexpr design::CoupledLimits kForceAndPosition{.Eu = 1.0, .Ey = 0.5, .upper = {0.8}};

constexpr auto coupled_mpc_at(double p) {
    return design::mpc<12, 4>(axis_at(p), kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.1}, kForce, kSlew, design::TrackedOutputs{}, kForceAndPosition);
}

static constexpr auto kCoupledTable = design::schedule({1.0, 2.0}, coupled_mpc_at);
static constexpr auto kCoupledTwo = coupled_mpc_at(2.0);

// The same axis through a Kalman filter, d̂ holding what the plant's input load adds
constexpr auto offset_free_at(double p) {
    return design::mpc<12, 4>(
        axis_at(p), kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.1}, kForce, design::KalmanNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-3}}, .R = 1e-4}, design::InputDisturbance{.walk = 0.1}
    );
}

static constexpr auto kLoadTable = design::schedule({1.0, 3.0}, offset_free_at);
static constexpr auto kLoadEqual = design::schedule({1.0, 3.0}, [](double) { return offset_free_at(1.0); });
static constexpr auto kLoadOne = offset_free_at(1.0);

// A lag whose gain is the scheduling variable, x⁺ = 0.9·x + 0.1·p·(u + d), through a Kalman filter on [x; d]
constexpr StateSpace<1, 1, 1> lag_at(double p) { return {.A = Matrix{{0.9}}, .B = Matrix{{0.1 * p}}, .C = Matrix{{1.0}}, .Ts = kTs}; }

static constexpr auto kLagPolesTable = design::schedule({1.0, 3.0}, [](double p) {
    return design::mpc<10, 3>(lag_at(p), design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::ObserverPoles{0.4, 0.5}, design::InputDisturbance{});
});
static constexpr auto kLagTable = design::schedule({1.0, 3.0}, [](double p) {
    return design::mpc<10, 3>(lag_at(p), design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::KalmanNoise{.Q = 1e-3, .R = 1e-3}, design::InputDisturbance{.walk = 0.1});
});

// The lag's d̂ on the reading, through a disturbance matrix of the plant's own that reaches the reading too, and beside a disturbance that is measured
static constexpr auto kLagOutputTable = design::schedule({1.0, 3.0}, [](double p) {
    return design::mpc<10, 3>(lag_at(p), design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::KalmanNoise{.Q = 1e-3, .R = 1e-3}, design::OutputDisturbance{.walk = 0.1});
});
static constexpr auto kLagPlantTable = design::schedule({1.0, 3.0}, [](double p) {
    const StateSpace<1, 1, 1, double, 1, 1> sys{.A = Matrix{{0.9}}, .B = Matrix{{0.1 * p}}, .C = Matrix{{1.0}}, .G = Matrix{{0.1}}, .H = Matrix{{0.5}}, .Ts = kTs};
    return design::mpc<10, 3>(sys, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::KalmanNoise{.Q = 1e-3, .R = 1e-3}, design::PlantDisturbance{.walk = 0.1});
});
static constexpr auto kLagMeasuredTable = design::schedule({1.0, 3.0}, [](double p) {
    return design::mpc<10, 3>(
        lag_at(p), design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::KalmanNoise{.Q = 1e-3, .R = 1e-3}, design::InputDisturbance{.walk = 0.1}, design::MeasuredDisturbance{.Bd = Matrix{{0.05 * p}}}
    );
});

// A motor whose speed is read and whose current is not, the friction the scheduling variable: the current at rest moves
// with it, so no d̂ alone holds the loop at rest on the next model
constexpr auto motor_mpc_at(double friction) {
    const StateSpace<2, 1, 1> motor{.A = Matrix{{-0.5 * friction, 2.0}, {-1.0, -5.0}}, .B = Matrix{{0.0}, {5.0}}, .C = Matrix{{1.0, 0.0}}};
    return design::mpc<12, 3>(
        motor, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::KalmanNoise{.Q = diag(1e-3, 1e-3), .R = 1e-4}, design::InputDisturbance{.walk = 1.0}, design::InputDelay<1>{kTs}
    );
}

// The lag about a point far from 0 that moves with the grid point, and each point's design by hand, on the
// deviations from it, its limits less u_op
constexpr double far_x(double p) { return 4096.0 + (2.0 * p); }
constexpr double far_u(double p) { return 24.0 + p; }

template<typename... Point>
constexpr auto far_mpc_at(double p, double u_op, const Point&... point) {
    return design::mpc<10, 3>(
        lag_at(p), design::MPCCost{.Qy = 1.0, .Rdu = 0.1},
        design::ActuatorLimits{.lower = {20.0 - u_op}, .upper = {32.0 - u_op}}, design::KalmanNoise{.Q = 1e-3, .R = 1e-3},
        design::InputDisturbance{.walk = 0.1}, point...
    );
}

static constexpr auto kFarTable = design::schedule({1.0, 3.0}, [](double p) {
    return far_mpc_at(p, 0.0, design::OperatingPoint<1, 1, 1, double>{.x = {far_x(p)}, .u = {far_u(p)}, .y = {far_x(p)}});
});
static constexpr auto kHandOne = far_mpc_at(1.0, far_u(1.0));
static constexpr auto kHandThree = far_mpc_at(3.0, far_u(3.0));

/** @brief @p v as a sensor hands it over: read back from memory the compiler cannot see through. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

// A tank, ḣ = u − √h: the level h rests under u = √h, a point per level far from the others'
constexpr double level_input(double h) { return damp::sqrt(h); }

constexpr auto tank_at(double h) { return StateSpace<1, 1, 1>{.A = Matrix{{-0.5 / level_input(h)}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}}; }
constexpr auto level_point(double h) { return design::OperatingPoint<1, 1, 1, double>{.x = {h}, .u = {level_input(h)}, .y = {h}}; }

constexpr design::ActuatorLimits     kPump{.lower = {0.0}, .upper = {4.0}};
constexpr design::ActuatorRateLimits kPumpSlew{.lower = {-2.0}, .upper = {2.0}}; // 0.2 a tick

constexpr auto tank_mpc_at(double h) {
    return design::mpc<15, 4>(tank_at(h), kTs, design::MPCCost{.Qy = 5.0, .Rdu = 0.5}, kPump, kPumpSlew, design::TrackedOutputs{}, level_point(h));
}
constexpr auto tank_filter_at(double h) {
    return design::mpc<15, 4>(
        tank_at(h), kTs, design::MPCCost{.Qy = 5.0, .Rdu = 0.5}, kPump, kPumpSlew, design::KalmanNoise{.Q = 1e-3, .R = 1e-4}, design::InputDisturbance{.walk = 0.1}, level_point(h)
    );
}

static constexpr auto kTankTable = design::schedule({1.0, 4.0, 9.0}, tank_mpc_at);
static constexpr auto kTankFilterTable = design::schedule({1.0, 4.0, 9.0}, tank_filter_at);

// Move holds, an input target through Ru, and limits whose softness is the point's
static constexpr auto kMixedTable = design::schedule({1.0, 2.0}, [](double p) {
    return design::mpc<8, 3>(
        axis_at(p), kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.1, .Ru = 0.01}, kForce, design::TrackedOutputs{}, design::HoldSteps{1, 2, 5},
        design::OutputLimits{.outputs = {0}, .lower = {-2.0}, .upper = {2.0}, .softness = {.lower = {p}, .upper = {p}}}
    );
});

// An input of whole steps
static constexpr auto kWholeTable = design::schedule({1.0, 2.0}, [](double p) {
    return design::mpc<6, 3>(axis_at(p), kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.01}, design::ActuatorLimits{.lower = {-3.0}, .upper = {3.0}}, design::IntegerInputs{0}, design::TrackedOutputs{});
});

// An invariant set for each gain (scheduled at run time: its construction is long)
constexpr auto safe_mpc_at(double p) {
    return design::mpc<4, 4>(
        axis_at(p), kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.01}, kForce, design::OutputLimits{.outputs = {0}, .lower = {-5.0}, .upper = {5.0}}, design::InvariantSet<64>{}, design::TrackedOutputs{}
    );
}

// No limit: the QP has no rows
static constexpr auto kBareTable = design::schedule({1.0, 2.0}, [](double p) { return design::mpc<6, 2>(axis_at(p), kTs, design::MPCCost{}); });

/** @brief A double integrator over a tick, from the held force @p u: exact. */
template<typename T>
constexpr void move_axis(ColVec<2, T>& x, T gain, T u) {
    const T ts = static_cast<T>(kTs);
    x(0) += (ts * x(1)) + (static_cast<T>(0.5) * ts * ts * gain * u);
    x(1) += ts * gain * u;
}

/** @brief The tank over a tick, from the held flow @p u: 20 Euler steps. */
template<typename T>
constexpr T move_tank(T h, T u) {
    for (int i = 0; i < 20; ++i) {
        h += static_cast<T>(kTs / 20.0) * (u - damp::sqrt(h));
    }
    return h;
}

/** @brief Whether the table's law, its schedule swept over every point, gives the plain law's commands, bit for bit. */
template<const auto& Table, const auto& One, typename T>
constexpr bool equals_plain() {
    typename Law<Table, T>::Dense law{Table.template as<T>()};
    typename Law<One, T>::Dense   plain{One.template as<T>()};
    ColVec<2, T>                  x{T{0}, T{0}};
    size_t                        switches = 0;
    for (int k = 0; k < 24; ++k) {
        const size_t before = law.active_point();
        if (!law.set_schedule(static_cast<T>(1 + (k % 4)))) {
            return false;
        }
        switches += static_cast<size_t>(law.active_point() != before);
        T a{};
        T b{};
        if constexpr (damp::remove_cvref_t<decltype(plain)>::NYM == 2) {
            a = law.step(T{1}, x);
            b = plain.step(T{1}, x);
        } else {
            a = law.step(T{1}, x(0));
            b = plain.step(T{1}, x(0));
        }
        if (!(a == b) || law.last_iterations() != plain.last_iterations()) {
            return false;
        }
        move_axis(x, T{2}, a + static_cast<T>(0.1));
    }
    return switches > 8;
}

} // namespace

TEST_SUITE("Gain-scheduled MPC") {
    TEST_CASE("design::schedule takes design::mpc designs and checks what they share") {
        static_assert(kAxisTable.success && kLoadTable.success && kTankTable.success && kTankFilterTable.success);
        static_assert(kAxisTable.hysteresis == 0.0 && kHeldTable.hysteresis == 0.2);

        // another limit, another period, another bounded output, another coupled limit, and another integer input are not schedulable
        constexpr auto limit = design::schedule({1.0, 2.0}, [](double p) {
            return design::mpc<6, 2>(axis_at(1.0), kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-p}, .upper = {1.0}});
        });
        static_assert(!limit.success && limit.status == design::DesignStatus::not_schedulable && limit.failed_point == 1);
        constexpr auto period = design::schedule({1.0, 2.0}, [](double p) { return design::mpc<6, 2>(axis_at(1.0), 0.1 * p, design::MPCCost{}, kForce); });
        static_assert(!period.success && period.status == design::DesignStatus::not_schedulable);
        constexpr auto state = design::schedule({0.0, 1.0}, [](double p) {
            return design::mpc<6, 2>(axis_at(1.0), kTs, design::MPCCost{}, kForce, design::StateLimits{.states = {static_cast<size_t>(p)}, .lower = {-1.0}, .upper = {1.0}});
        });
        static_assert(!state.success && state.status == design::DesignStatus::not_schedulable);
        constexpr auto coupled = design::schedule({1.0, 2.0}, [](double p) {
            return design::mpc<6, 2>(axis_at(1.0), kTs, design::MPCCost{}, kForce, design::CoupledLimits{.Eu = Matrix{{p}}, .upper = {5.0}});
        });
        static_assert(!coupled.success && coupled.status == design::DesignStatus::not_schedulable);

        // y_ref on another output, about no point as about one (#666)
        constexpr auto both = [](double p) { return StateSpace<2, 1, 2>{.A = Matrix{{0.0, 1.0}, {-1.0, -1.0}}, .B = Matrix{{0.0}, {p}}, .C = Matrix{{1.0, 0.0}, {0.5, 1.0}}}; };
        constexpr auto held = design::schedule({1.0, 2.0}, [=](double p) {
            return design::mpc<6, 2>(both(p), kTs, design::MPCCost{}, kForce, design::TrackedOutputs{static_cast<size_t>(p) - 1});
        });
        static_assert(held.designs[0].success && held.designs[1].success);
        static_assert(!held.success && held.status == design::DesignStatus::not_schedulable && held.failed_point == 1);
        constexpr auto held_about = design::schedule({1.0, 2.0}, [=](double p) {
            return design::mpc<6, 2>(both(1.0), kTs, design::MPCCost{}, kForce, design::TrackedOutputs{static_cast<size_t>(p) - 1}, design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.0}, .y = {0.0, 0.0}});
        });
        static_assert(!held_about.success && held_about.status == design::DesignStatus::not_schedulable);
        constexpr auto same = design::schedule({1.0, 2.0}, [=](double p) { return design::mpc<6, 2>(both(p), kTs, design::MPCCost{}, kForce, design::TrackedOutputs{1}); });
        static_assert(same.success && same.designs[1].target.outputs[0] == 1);

        // a failed point fails the table with its own status
        constexpr auto failed = design::schedule({1.0, 2.0}, [](double p) { return design::mpc<6, 2>(axis_at(1.0), kTs, design::MPCCost{.Qy = {}, .Rdu = 1.5 - p}, kForce); });
        CHECK_FALSE(failed.success);
        CHECK(failed.failed_point == 1);
        CHECK(failed.status != design::DesignStatus::not_schedulable);
    }

    TEST_CASE("The hysteresis is finite, not negative, and under half of each gap") {
        const auto status_at = [](double margin) { return design::schedule({1.0, 2.0, 4.0}, axis_mpc_at, design::SwitchHysteresis{.margin = margin}); };
        CHECK(status_at(0.49).success);
        CHECK(status_at(0.5).status == design::DesignStatus::invalid_parameter);
        CHECK(status_at(0.5).failed_point == 1);
        CHECK(status_at(-0.1).status == design::DesignStatus::invalid_parameter);
        CHECK(status_at(runtime_inf()).status == design::DesignStatus::invalid_parameter);
        CHECK(status_at(runtime_nan()).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("A table of equal designs is the plain law bit for bit, on the state and through a filter with a disturbance model") {
        // constant-evaluated: IEEE arithmetic, where two inlined copies of a tick round alike
        static_assert(equals_plain<kEqualTable, kAxisTwo, double>());
        static_assert(equals_plain<kEqualTable, kAxisTwo, float>());
        static_assert(equals_plain<kLoadEqual, kLoadOne, double>());
        static_assert(equals_plain<kLoadEqual, kLoadOne, float>());
    }

    TEST_CASE_TEMPLATE("The law runs the nearest point's design, clamped to the grid", T, double, float) {
        Law<kAxisTable, T> law;
        CHECK(law.active_point() == 0);
        CHECK(law.schedule() == T{1});
        const T      at[] = {static_cast<T>(1.4), static_cast<T>(1.6), static_cast<T>(2.9), static_cast<T>(3.1), T{99}, T{-5}, T{2}};
        const size_t point[] = {0, 1, 1, 2, 2, 0, 1};
        for (size_t i = 0; i < 7; ++i) {
            REQUIRE(law.set_schedule(at[i]));
            CHECK(law.active_point() == point[i]);
        }
        CHECK_FALSE(law.set_schedule(runtime_nan<T>()));
        CHECK(law.active_point() == 1);
        CHECK(law.schedule() == T{2});
        CHECK_FALSE(typename Law<kAxisTable, T>::Dense{}.set_schedule(T{2})); // no table: not valid()
    }

    TEST_CASE_TEMPLATE("With a hysteresis the law switches past the boundary by more than the margin", T, double, float) {
        Law<kHeldTable, T> law;
        const auto         at = [&law](double p) {
            REQUIRE(law.set_schedule(static_cast<T>(p)));
            return law.active_point();
        };
        CHECK(at(1.65) == 0); // the boundary is 1.5
        CHECK(at(1.75) == 1);
        CHECK(at(1.35) == 1);
        CHECK(at(1.25) == 0);
        CHECK(at(3.9) == 2); // two points on in one switch
        CHECK(at(2.85) == 2);
        CHECK(at(2.75) == 1);
        // a variable that chatters about the boundary switches a table with no hysteresis every tick, and this one never
        Law<kAxisTable, T> bare;
        size_t             switched = 0;
        size_t             held = 0;
        for (int k = 0; k < 20; ++k) {
            const T      p = static_cast<T>(1.5 + ((k % 2 == 0) ? 0.1 : -0.1));
            const size_t bare_before = bare.active_point();
            const size_t before = law.active_point();
            REQUIRE(bare.set_schedule(p));
            REQUIRE(law.set_schedule(p));
            switched += static_cast<size_t>(bare.active_point() != bare_before);
            held += static_cast<size_t>(law.active_point() != before);
        }
        CHECK(switched == 20);
        CHECK(held == 0);
    }

    TEST_CASE_TEMPLATE("After a switch the law is the point's own from the same input and state, on every store", T, double, float) {
        Law<kAxisTable, T>                   law;
        typename Law<kAxisTable, T>::Dense   dense{kAxisTable.as<T>()};
        typename Law<kAxisTable, T>::Tunable tunable;
        Law<kAxisTwo, T>                     own;
        ColVec<2, T>                         x{};
        T                                    u{0};
        for (int k = 0; k < 3; ++k) { // under way, the force at its rate limit
            u = law.step(T{1}, x);
            CHECK(within_ulps(dense.step(T{1}, x), u, T{16}, T{1}));
            CHECK(within_ulps(tunable.step(T{1}, x), u, T{16}, T{1}));
            move_axis(x, T{1}, u);
        }
        own.back_calculate(u);
        REQUIRE(law.set_schedule(T{2}));
        REQUIRE(dense.set_schedule(T{2}));
        REQUIRE(tunable.set_schedule(T{2}));
        CHECK(law.last_command() == u);
        for (int k = 0; k < 30; ++k) {
            u = law.step(T{1}, x);
            CHECK(within_ulps(own.step(T{1}, x), u, T{256}, T{1}));
            CHECK(within_ulps(dense.step(T{1}, x), u, T{256}, T{1}));
            CHECK(within_ulps(tunable.step(T{1}, x), u, T{256}, T{1}));
            move_axis(x, T{2}, u);
        }
    }

    TEST_CASE_TEMPLATE("A table with coupled limits is the point's own design after a switch", T, double, float) {
        static_assert(kCoupledTable.success);
        Law<kCoupledTable, T> law;
        Law<kCoupledTwo, T>   own;
        ColVec<2, T>          x{};
        T                     u{0};
        for (int k = 0; k < 3; ++k) {
            u = law.step(T{1}, x);
            move_axis(x, T{1}, u);
        }
        own.back_calculate(u);
        REQUIRE(law.set_schedule(T{2}));
        CHECK(law.coupled_limits().upper[0] == static_cast<T>(0.8));
        T highest{0};
        for (int k = 0; k < 30; ++k) {
            u = law.step(T{1}, x);
            CHECK(within_ulps(own.step(T{1}, x), u, T{256}, T{1}));
            highest = damp::max(highest, u + (static_cast<T>(0.5) * x(0)));
            move_axis(x, T{2}, u);
        }
        CHECK(highest > static_cast<T>(0.75)); // the row binds
    }

    TEST_CASE_TEMPLATE("The limits in force and the rate limit hold across every switch", T, double, float) {
        Law<kAxisTable, T> law;
        auto               lim = law.actuator_limits();
        auto               rate = law.actuator_rate_limits();
        lim.upper[0] = static_cast<T>(0.7); // moved at run time: every design takes it
        rate.upper[0] = T{2};               // 0.2 a tick
        REQUIRE(law.set_limits(lim, rate));
        ColVec<2, T> x{};
        T            last{0};
        T            highest{0};
        const T      tol = T{8} * eps<T>();
        for (int k = 0; k < 80; ++k) {
            const T gain = static_cast<T>(1 << ((k / 3) % 3));
            REQUIRE(law.set_schedule(gain));
            CHECK(law.actuator_limits().upper[0] == static_cast<T>(0.7));
            CHECK(law.actuator_rate_limits().upper[0] == T{2});
            const T u = law.step((k < 40) ? T{3} : T{-3}, x);
            CHECK(law.last_qp_status() == QPStatus::Success);
            CHECK(u - last <= static_cast<T>(0.2) + tol);
            CHECK(u - last >= static_cast<T>(-0.4) - tol);
            CHECK(u <= static_cast<T>(0.7) + tol);
            CHECK(u >= T{-1} - tol);
            highest = damp::max(highest, u);
            last = u;
            move_axis(x, gain, u);
        }
        CHECK(within_ulps(highest, static_cast<T>(0.7), T{8})); // the plan itself runs at the new limit, not the clamp alone
    }

    TEST_CASE_TEMPLATE("A loop at rest stays there when a switch changes the model and not the plant: d̂ moves onto the next model", T, double, float) {
        // the issue's numbers (#718): a plant of gain 1.9 at rest at y = 1 under u = 1/1.9, which a model of gain 1
        // reads with d̂ = 1 − u and one of gain 3 with d̂ = 1/3 − u
        const auto at_rest = [](auto law, bool stays_on_x) {
            constexpr T kGain = static_cast<T>(0.19);
            const T     tol = T{1000} * eps<T>();
            T           y{0};
            T           u{0};
            for (int k = 0; k < 400; ++k) {
                u = law.step(T{1}, y);
                y = (static_cast<T>(0.9) * y) + (kGain * u);
            }
            REQUIRE(damp::abs(y - T{1}) < tol);
            const T x = law.state_estimate()(0);
            const T d = law.disturbance_estimate();
            for (const T p : {T{3}, T{1}, T{3}}) {
                REQUIRE(law.set_schedule(p));
                for (int k = 0; k < 20; ++k) {
                    const T next = law.step(T{1}, y);
                    CHECK(damp::abs(next - u) < tol);
                    y = (static_cast<T>(0.9) * y) + (kGain * next);
                    CHECK(damp::abs(y - T{1}) < tol);
                }
            }
            CHECK(damp::abs(law.disturbance_estimate() - d) > static_cast<T>(0.05)); // it moved, and x̂ with it only where d̂ is not on the plant's input alone
            CHECK((damp::abs(law.state_estimate()(0) - x) < tol) == stays_on_x);
            return law.disturbance_estimate();
        };
        const T d_input = at_rest(Law<kLagTable, T>{}, true);
        CHECK(damp::abs(d_input - static_cast<T>((1.0 / 3.0) - (1.0 / 1.9))) < T{2000} * eps<T>());
        CHECK(damp::abs(at_rest(typename Law<kLagTable, T>::Dense{kLagTable.as<T>()}, true) - d_input) < T{2000} * eps<T>());
        CHECK(damp::abs(at_rest(typename Law<kLagTable, T>::Tunable{}, true) - d_input) < T{2000} * eps<T>());
        const T d_output = at_rest(Law<kLagOutputTable, T>{}, false); // y less the next model's output at rest, 3·u
        CHECK(damp::abs(d_output - static_cast<T>(1.0 - (3.0 / 1.9))) < T{4000} * eps<T>());
        static_cast<void>(at_rest(Law<kLagPlantTable, T>{}, false));
    }

    TEST_CASE_TEMPLATE("A switch keeps the motion and the reading the last model predicted, in motion too", T, double, float) {
        // before the switch the next prediction less the estimate, and the reading at both; after it the same
        const auto keeps = [](auto& law, const auto& table, const auto& input) {
            const auto now = table.designs[0].estimator.sys;
            const auto next = table.designs[1].estimator.sys;
            const auto predicted = [&](const auto& model) {
                const auto z = damp::as<double>(law.estimator.state());
                const auto z_next = model.A * z + model.B * damp::as<double>(input);
                return ColVec{(model.C * z)(0) + (model.D * damp::as<double>(input))(0), z_next(0) - z(0)};
            };
            const auto before = predicted(now);
            CHECK(damp::abs(before(1)) > 0.004); // in motion
            REQUIRE(damp::abs(predicted(next)(1) - before(1)) > 0.004);
            REQUIRE(law.set_schedule(T{3}));
            const auto after = predicted(next);
            CHECK(damp::abs(after(0) - before(0)) < 500.0 * static_cast<double>(eps<T>()));
            CHECK(damp::abs(after(1) - before(1)) < 500.0 * static_cast<double>(eps<T>()));
        };
        Law<kLagTable, T>         on_input;
        Law<kLagOutputTable, T>   on_output;
        Law<kLagMeasuredTable, T> beside_measured;
        T                         y[3]{};
        const T                   d = static_cast<T>(0.4);
        for (int k = 0; k < 3; ++k) {
            const T u[] = {on_input.step(T{1}, y[0]), on_output.step(T{1}, y[1]), beside_measured.step(T{1}, d, y[2])};
            for (int i = 0; i < 3; ++i) {
                y[i] = (static_cast<T>(0.9) * y[i]) + (static_cast<T>(0.1) * (u[i] + static_cast<T>(0.3)));
            }
        }
        keeps(on_input, kLagTable, ColVec{on_input.last_command()});
        keeps(on_output, kLagOutputTable, ColVec{on_output.last_command()});
        keeps(beside_measured, kLagMeasuredTable, ColVec{beside_measured.last_command(), d}); // the d the filter's next predict holds

        // the estimate the filter then predicts is the one the last model would have: the anchor's drift is the next model's
        Law<kLagTable, T> law;
        T                 z{0};
        for (int k = 0; k < 5; ++k) {
            z = (static_cast<T>(0.9) * z) + (static_cast<T>(0.1) * (law.step(T{1}, z) + static_cast<T>(0.3)));
        }
        const T expected = (static_cast<T>(0.9) * law.state_estimate()(0)) + (static_cast<T>(0.1) * (law.last_command() + law.disturbance_estimate()));
        REQUIRE(law.set_schedule(T{3}));
        law.predict();
        CHECK(within_ulps(law.state_estimate()(0), expected, T{32}, T{1}));
    }

    TEST_CASE_TEMPLATE("A state that is not read and rests elsewhere on the next model moves with d̂, and so does an input on its way, which holds d̂", T, double, float) {
        const auto table = design::schedule({1.0, 3.0}, motor_mpc_at);
        REQUIRE(table.success);
        Scheduled    law{table.template as<T>()};
        const T      tol = T{4000} * eps<T>();
        ColVec<2, T> x{}; // the speed and the current, on the friction of the first design
        T            held{0};
        const auto   sys = damp::as<T>(table.designs[0].estimator.sys);
        const auto   move = [&](T u) {
            const ColVec<2, T> next{(sys.A(0, 0) * x(0)) + (sys.A(0, 1) * x(1)) + (sys.A(0, 2) * held), (sys.A(1, 0) * x(0)) + (sys.A(1, 1) * x(1)) + (sys.A(1, 2) * held)};
            x = next;
            held = u; // one period late
        };
        T u{0};
        for (int k = 0; k < 400; ++k) {
            u = law.step(T{1}, x(0));
            move(u);
        }
        REQUIRE(damp::abs(x(0) - T{1}) < tol);
        const auto before = law.state_estimate();
        const T    load = law.disturbance_estimate();
        REQUIRE(law.set_schedule(T{3}));
        const auto after = law.state_estimate();
        CHECK(damp::abs(after(0) - before(0)) < tol);
        CHECK(after(1) - before(1) > static_cast<T>(0.4));                                    // the current that carries three times the friction
        CHECK(damp::abs((after(2) - before(2)) - (law.disturbance_estimate() - load)) < tol); // the delay state is u + d on its way
        for (int k = 0; k < 40; ++k) {
            u = law.step(T{1}, x(0));
            move(u);
            CHECK(damp::abs(x(0) - T{1}) < tol);
        }
    }

    TEST_CASE_TEMPLATE("A switch moves an estimate whose readings all agreed with the model, d̂ and the innovation at exactly 0", T, double, float) {
        // from rest at 0, one reading of 0: the filter has read, and has nothing to correct
        const auto keeps = [](auto law) {
            const T u = law.step(T{1}, T{0});
            REQUIRE(u > static_cast<T>(0.1));
            REQUIRE(law.state_estimate()(0) == T{0});
            REQUIRE(law.disturbance_estimate() == T{0});
            REQUIRE(law.set_schedule(T{3}));
            CHECK(damp::abs(law.state_estimate()(0)) < T{100} * eps<T>());
            CHECK(damp::abs(law.disturbance_estimate() - (u * static_cast<T>(-2.0 / 3.0))) < T{100} * eps<T>()); // 0.3·(u + d̂) is 0.1·u
        };
        keeps(Law<kLagTable, T>{});
        keeps(Law<kLagPolesTable, T>{});
    }

    TEST_CASE_TEMPLATE("A switch before the first reading leaves the estimate the application gave, and d̂ at 0", T, double, float) {
        // the tank started at rest at 9, far from point 0's design at 1, as the first set_schedule finds it
        Law<kTankFilterTable, T> law;
        for (int run = 0; run < 2; ++run) { // and again after a reset
            REQUIRE(law.set_schedule(T{1}));
            law.back_calculate(T{3});
            REQUIRE(law.estimator.reset(ColVec{T{9}}));
            REQUIRE(law.set_schedule(T{9}));
            CHECK(law.active_point() == 2);
            CHECK(law.state_estimate()(0) == T{9});
            CHECK(law.disturbance_estimate() == T{0});
            T h{9};
            for (int k = 0; k < 20; ++k) {
                h = move_tank(h, law.step(T{9}, h));
                CHECK(damp::abs(h - T{9}) < static_cast<T>(1e-4));
            }
            h = T{4}; // taught another plant's d̂ before the reset
            for (int k = 0; k < 5; ++k) {
                static_cast<void>(law.step(T{9}, h));
            }
            CHECK(damp::abs(law.disturbance_estimate()) > static_cast<T>(0.01));
        }
    }

    TEST_CASE_TEMPLATE("A filter's set_gains(res) of another model predicts on it from the same estimate, whatever its anchor", T, double, float) {
        const auto                         one = lag_at(1.0);
        const auto                         other = lag_at(3.0);
        constexpr design::KalmanNoise      noise{.Q = 1e-3, .R = 1e-3};
        constexpr design::InputDisturbance load{.walk = 0.1};
        FixedGainObserver                  filter{design::kalman(one, noise, load).template as<T>()};
        REQUIRE(filter.reset(ColVec{T{2}}, ColVec{static_cast<T>(0.5)}));
        filter.anchor(ColVec{T{1}}, ColVec{static_cast<T>(0.5)}); // at rest on the first model under d̂: 0.9·1 + 0.1·(0.5 + 0.5) = 1
        REQUIRE(filter.set_gains(design::kalman(other, noise, load)));
        filter.predict(ColVec{T{1}});
        CHECK(within_ulps(filter.state_estimate()(0), static_cast<T>((0.9 * 2.0) + (0.3 * 1.5)), T{32}, T{1}));
    }

    TEST_CASE_TEMPLATE("About a point per design the law stays absolute, and holds each level of a nonlinear plant", T, double, float) {
        Law<kTankTable, T>       law;
        Law<kTankFilterTable, T> filtered;
        T                        h{1};
        T                        hf{1};
        T                        last{1};
        law.back_calculate(T{1});
        filtered.back_calculate(T{1});
        T last_filtered{1};
        for (int k = 0; k < 600; ++k) { // 1 to 9 and back to 4: the level crosses both boundaries
            const T y_ref = (k < 300) ? T{9} : T{4};
            REQUIRE(law.set_schedule(h));
            REQUIRE(filtered.set_schedule(hf));
            const T op = damp::as<T>(kTankTable.designs[law.active_point()].operating_point).x(0);
            CHECK(law.operating_point().x(0) == op);
            CHECK(filtered.operating_point().x(0) == filtered.estimator.operating_point().x(0));
            const T u = law.step(y_ref, ColVec{h});
            const T uf = filtered.step(y_ref, ColVec{hf});
            CHECK(damp::abs(u - last) <= static_cast<T>(0.2001));
            CHECK(damp::abs(uf - last_filtered) <= static_cast<T>(0.2001));
            CHECK(u >= T{0});
            CHECK(u <= T{4});
            last = u;
            last_filtered = uf;
            h = move_tank(h, u);
            hf = move_tank(hf, uf);
            if (k == 299) {
                CHECK(law.active_point() == 2);
                CHECK(damp::abs(h - T{9}) < static_cast<T>(1e-3));
                CHECK(damp::abs(hf - T{9}) < static_cast<T>(1e-3));
            }
        }
        CHECK(law.active_point() == 1);
        CHECK(damp::abs(h - T{4}) < static_cast<T>(1e-3));
        CHECK(damp::abs(hf - T{4}) < static_cast<T>(1e-3));
    }

    TEST_CASE_TEMPLATE("Between far points the law is each design by hand on its own deviations", T, double, float) {
        const T            x1 = static_cast<T>(far_x(1.0));
        const T            u1 = static_cast<T>(far_u(1.0));
        const T            x3 = static_cast<T>(far_x(3.0));
        const T            u3 = static_cast<T>(far_u(3.0));
        Law<kFarTable, T>  law;
        Law<kHandOne, T>   one;
        Law<kHandThree, T> three;
        T                  u{0};
        for (int k = 0; k < 15; ++k) {
            const T dy = static_cast<T>(0.125 * (k % 5));
            u = law.step(handed_over(x1 + T{1}), handed_over(x1 + dy));
            CHECK(within_ulps(u, one.step(T{1}, dy) + u1, T{32}, T{32}));
        }
        REQUIRE(law.set_schedule(T{3}));
        CHECK(law.operating_point().x(0) == x3);
        // the estimate and the input stay, less the new point, and d̂ is the one that gives the same motion about it
        const T x_dev = one.state_estimate()(0) + (x1 - x3);
        const T u_dev = one.last_command() + (u1 - u3);
        const T motion = static_cast<T>(0.1) * ((one.last_command() + one.disturbance_estimate()) - one.state_estimate()(0));
        REQUIRE(three.estimator.reset(ColVec{x_dev}, ColVec{((motion + (static_cast<T>(0.1) * x_dev)) / static_cast<T>(0.3)) - u_dev}));
        three.back_calculate(u_dev);
        for (int k = 0; k < 15; ++k) {
            const T dy = static_cast<T>(-3.0 + (0.125 * (k % 5)));
            u = law.step(handed_over(x3 + T{1}), handed_over(x3 + dy));
            CHECK(within_ulps(u, three.step(T{1}, dy) + u3, T{32}, T{32}));
        }
    }

    TEST_CASE_TEMPLATE("A limit moved at run time is about the new design's point after a switch", T, double, float) {
        Law<kTankTable, T> law;
        auto               lim = law.actuator_limits();
        lim.upper[0] = static_cast<T>(2.5);
        REQUIRE(law.set_limits(lim));
        REQUIRE(law.set_schedule(T{9})); // whose u_op is 3
        law.back_calculate(static_cast<T>(2.4));
        T u{0};
        for (int k = 0; k < 5; ++k) {
            u = law.step(T{9}, ColVec{T{6}});
            CHECK(law.last_qp_status() == QPStatus::Success);
        }
        CHECK(within_ulps(u, static_cast<T>(2.5), T{16}));
    }

    TEST_CASE_TEMPLATE("An input target set, a Preview, soft limits of their own softness, and move holds go across a switch", T, double, float) {
        static_assert(kMixedTable.success);
        Law<kMixedTable, T> law;
        REQUIRE(law.set_input_target(static_cast<T>(0.25)));
        REQUIRE(law.set_schedule(T{2}));
        CHECK(law.input_target() == static_cast<T>(0.25));
        typename Law<kMixedTable, T>::Preview ahead{};
        for (size_t k = 0; k < ahead.size(); ++k) {
            ahead[k] = ColVec{static_cast<T>(0.1) * static_cast<T>(k)};
        }
        static constexpr auto own_design = kMixedTable.designs[1];
        Law<own_design, T>    own;
        REQUIRE(own.set_input_target(static_cast<T>(0.25)));
        CHECK(within_ulps(law.step(ahead, ColVec<2, T>{}), own.step(ahead, ColVec<2, T>{}), T{256}, T{1}));
    }

    TEST_CASE_TEMPLATE("Integer inputs, an invariant set, and a table without a limit are scheduled too", T, double, float) {
        Law<kWholeTable, T> levels;
        ColVec<2, T>        x{};
        for (int k = 0; k < 30; ++k) {
            const T gain = (k % 5 < 2) ? T{1} : T{2};
            REQUIRE(levels.set_schedule(gain));
            const T u = levels.step(T{1}, x);
            CHECK(u == detail::round_scalar(u));
            CHECK(damp::abs(u) <= T{3});
            move_axis(x, gain, u);
        }

        const auto safe = design::schedule({1.0, 2.0}, safe_mpc_at);
        REQUIRE(safe.success);
        Scheduled    set{safe.template as<T>()};
        ColVec<2, T> z{static_cast<T>(0.2), T{0}};
        for (int k = 0; k < 60; ++k) {
            const T gain = (k < 10) ? T{1} : T{2};
            REQUIRE(set.set_schedule(gain));
            const T u = set.step(T{0}, z);
            CHECK(set.last_qp_status() == QPStatus::Success);
            move_axis(z, gain, u);
        }
        CHECK(damp::abs(z(0)) < static_cast<T>(0.01));
        auto lim = set.actuator_limits();
        lim.upper[0] = static_cast<T>(0.5);
        CHECK_FALSE(set.set_limits(lim)); // each design's set was built for its limits

        static constexpr auto bare_two = kBareTable.designs[1];
        Law<kBareTable, T>    free; // no rows: the first move is a gain
        Law<bare_two, T>      free_two;
        REQUIRE(free.set_schedule(T{2}));
        CHECK(within_ulps(free.step(ColVec{T{1}, T{0}}), free_two.step(ColVec{T{1}, T{0}}), T{16}, T{1}));
    }

    TEST_CASE("A table whose design does not run in float is refused there") {
        // 1 and 1 + 1e-9 collide; and a Hessian that factors in double and not in float gives its own status
        const auto collide = design::schedule({1.0, 1.0 + 1e-9}, axis_mpc_at);
        REQUIRE(collide.success);
        CHECK(collide.as<float>().status == design::DesignStatus::invalid_parameter);
        const auto stiff = design::schedule({1.0, 2.0}, [](double p) {
            return design::mpc<30, 30>(axis_at(1.0), kTs, design::MPCCost{.Qy = 1.0, .Rdu = (p > 1.5) ? 1e-12 : 1.0}, kForce);
        });
        REQUIRE(stiff.success);
        const auto in_float = stiff.as<float>();
        CHECK_FALSE(in_float.success);
        CHECK(in_float.status == design::DesignStatus::singular);
        CHECK(in_float.failed_point == 1);
        CHECK_FALSE(Scheduled{in_float}.valid());
    }
}
