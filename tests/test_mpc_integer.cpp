// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_integer.cpp
 * @brief An MPC with integer inputs (design::IntegerInputs, #455): its commands against every integer
 *        plan tried, its limits, a search cut short, an input applied that was no integer, and the
 *        filters, delays, soft limits, and operating points it runs beside.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

constexpr double kTs = 0.1;
constexpr size_t kNP = 6;
constexpr size_t kNC = 3;
constexpr double kMax = damp::numeric_limits<double>::max();

/// Two coupled lags, both read, an input on each: input 0 continuous, input 1 in steps.
constexpr StateSpace kPlant{
    .A = Matrix{{0.9, 0.1}, {-0.05, 0.85}},
    .B = Matrix{{0.1, 0.06}, {-0.02, 0.15}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
    .Ts = kTs,
};
constexpr design::MPCCost kWeights{.Qy = diag(1.0, 1.0), .Rdu = diag(0.01, 0.02)};

template<typename T>
bool whole(T v) {
    return v == std::nearbyint(v);
}

template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

/// The plant a step on, about (x_op, u_op).
ColVec<2> next(const ColVec<2>& x, const ColVec<2>& u, const ColVec<2>& x_op = {}, const ColVec<2>& u_op = {}) {
    return x_op + (kPlant.A * (x - x_op)) + (kPlant.B * (u - u_op));
}

/**
 * The least cost of any plan, found by trying every integer sequence on input 1. The cost is simulated
 * from its definition, with no part of the law's QP, and the continuous moves are solved on the
 * quadratic that its values give.
 */
struct Oracle {
    Bounds<2> u{};    ///< The limits on the inputs
    Bounds<2> move{}; ///< The limits on a tick's move
    ColVec<2> x_op{};
    ColVec<2> u_op{};

    /** @brief The cost of the inputs @p plan from @p x, the input held at @p u_prev before it. */
    [[nodiscard]] double cost(ColVec<2> x, ColVec<2> u_prev, const ColVec<2>& y_ref, const damp::array<ColVec<2>, kNC>& plan) const {
        double J = 0.0;
        for (size_t k = 0; k < kNP; ++k) {
            const ColVec<2> now = plan[k < kNC ? k : kNC - 1];
            const ColVec<2> du = now - u_prev;
            x = next(x, now, x_op, u_op);
            const ColVec<2> e = x - y_ref;
            J += e.dot(kWeights.Qy * e) + du.dot(kWeights.Rdu * du);
            u_prev = now;
        }
        return J;
    }

    /** @brief The least cost from @p x, over the plans whose first input is @p first where one is given; +max with none. */
    [[nodiscard]] double best(const ColVec<2>& x, const ColVec<2>& u_prev, const ColVec<2>& y_ref, const ColVec<2>* first = nullptr) const {
        const int  lo = static_cast<int>(u.lower(1));
        const int  hi = static_cast<int>(u.upper(1));
        const auto levels = static_cast<size_t>(hi - lo + 1);
        double     least = kMax;
        for (size_t p = 0; p < levels * levels * levels; ++p) {
            const damp::array<double, kNC> steps{
                static_cast<double>(lo + static_cast<int>(p % levels)), static_cast<double>(lo + static_cast<int>((p / levels) % levels)),
                static_cast<double>(lo + static_cast<int>(p / (levels * levels)))
            };
            bool   allowed = first == nullptr || steps[0] == (*first)(1);
            double from = std::nearbyint(u_prev(1));
            for (const double s : steps) {
                allowed = allowed && s - from <= move.upper(1) && s - from >= move.lower(1);
                from = s;
            }
            if (allowed) {
                least = std::fmin(least, over_continuous(x, u_prev, y_ref, steps, first));
            }
        }
        return least;
    }

private:
    [[nodiscard]] double over_continuous(
        const ColVec<2>& x, const ColVec<2>& u_prev, const ColVec<2>& y_ref, const damp::array<double, kNC>& steps, const ColVec<2>* first
    ) const {
        const ColVec<2> base{u_prev(0), std::nearbyint(u_prev(1))};
        const auto      J = [&](const ColVec<kNC>& c) {
            damp::array<ColVec<2>, kNC> plan{};
            for (size_t i = 0; i < kNC; ++i) {
                plan[i] = ColVec{c(i), steps[i]};
            }
            return cost(x, base, y_ref, plan);
        };
        const auto unit = [](size_t i) {
            ColVec<kNC> e{};
            e(i) = 1.0;
            return e;
        };
        const double     J0 = J(ColVec<kNC>{});
        Matrix<kNC, kNC> H{};
        ColVec<kNC>      f{};
        for (size_t i = 0; i < kNC; ++i) {
            for (size_t j = 0; j < kNC; ++j) {
                H(i, j) = J(unit(i) + unit(j)) - J(unit(i)) - J(unit(j)) + J0;
            }
            f(i) = J(unit(i)) - J0 - (0.5 * H(i, i));
        }
        Matrix<4 * kNC, kNC> A{};
        ColVec<4 * kNC>      b{};
        for (size_t i = 0; i < kNC; ++i) {
            const bool   fixed = first != nullptr && i == 0;
            const double before = (i == 0) ? base(0) : 0.0;
            A(4 * i, i) = 1.0;
            b(4 * i) = fixed ? (*first)(0) : u.upper(0);
            A((4 * i) + 1, i) = -1.0;
            b((4 * i) + 1) = fixed ? -(*first)(0) : -u.lower(0);
            A((4 * i) + 2, i) = 1.0;
            A((4 * i) + 3, i) = -1.0;
            if (i > 0) {
                A((4 * i) + 2, i - 1) = -1.0;
                A((4 * i) + 3, i - 1) = 1.0;
            }
            const bool free = fixed || move.upper(0) > kMax / 8.0; // the first move is the law's, which the caller checks
            b((4 * i) + 2) = free ? kMax : move.upper(0) + before;
            b((4 * i) + 3) = free ? kMax : -move.lower(0) - before;
        }
        const auto qp = design::solve_qp(H, f, A, b);
        return qp.success ? J(qp.x) : kMax;
    }
};

/**
 * The law in closed loop on the plant: each command an exact integer on input 1, inside the limits and
 * the move limits, and the first of a plan that costs the least of every one there is, to @p tol. The
 * plant takes the command with a push, so the loop keeps moving.
 */
template<typename L, typename T = typename std::remove_cvref_t<decltype(std::declval<L>().last_command())>::value_type>
void against_every_plan(L& law, const Oracle& all, double tol, int ticks = 60) {
    ColVec<2> x = all.x_op;
    ColVec<2> u_prev = all.u_op;
    int       moved = 0;
    for (int k = 0; k < ticks; ++k) {
        CAPTURE(k);
        const ColVec<2>    y_ref = all.x_op + ((k / 20) % 2 == 0 ? ColVec{1.1, 1.3} : ColVec{0.4, -0.2});
        const ColVec<2, T> m{handed_over(static_cast<T>(x(0))), handed_over(static_cast<T>(x(1)))};
        const ColVec<2, T> r{handed_over(static_cast<T>(y_ref(0))), handed_over(static_cast<T>(y_ref(1)))};
        const ColVec<2, T> u = law.step(r, m);
        REQUIRE(law.last_qp_status() == QPStatus::Success);
        CHECK(whole(u(1)));
        const ColVec<2> ud{static_cast<double>(u(0)), static_cast<double>(u(1))};
        const double    slack = (std::is_same_v<T, float> ? 1e-5 : 1e-12) * (1.0 + std::fabs(u_prev(0)));
        for (size_t j = 0; j < 2; ++j) {
            const double from = (j == 1) ? std::nearbyint(u_prev(j)) : u_prev(j);
            CHECK(ud(j) <= all.u.upper(j));
            CHECK(ud(j) >= all.u.lower(j));
            CHECK((all.move.upper(j) > kMax / 8.0 || ud(j) - from <= all.move.upper(j) + slack));
            CHECK((all.move.lower(j) < -kMax / 8.0 || ud(j) - from >= all.move.lower(j) - slack));
        }
        const double least = all.best(x, u_prev, y_ref);
        CHECK(all.best(x, u_prev, y_ref, &ud) <= least + (tol * (1.0 + least)));
        moved += (ud(1) != std::nearbyint(u_prev(1))) ? 1 : 0;
        x = next(x, ud, all.x_op, all.u_op) + ColVec{0.02 * std::sin(1.7 * k), 0.03 * std::cos(2.3 * k)};
        u_prev = ud;
    }
    CHECK(moved >= 3); // the integer input took part
}

/// The design the oracle has: the plain finite horizon.
template<typename... Opts>
constexpr auto designed(const Opts&... opts) {
    return design::mpc<kNP, kNC>(kPlant, kWeights, design::IntegerInputs{1}, design::TrackedOutputs{}, design::TerminalCost{}, opts...);
}

constexpr design::ActuatorLimits kTwoLevel{.lower = {-2.0, 0.0}, .upper = {2.0, 1.0}};
constexpr design::ActuatorLimits kLevels{.lower = {-1.0, -2.0}, .upper = {1.0, 3.0}};

/// Two lags in time, both read, for a delay: a delay is sampled with the plant.
constexpr StateSpace<2, 2, 2, double, 2, 2> kInTime{.A = {{-1.0, 1.0}, {-0.5, -1.5}}, .B = {{1.0, 0.6}, {-0.2, 1.5}}, .C = Matrix<2, 2>::identity()};

/// A regulator of a double integrator by integer steps alone.
constexpr StateSpace kCart{.A = Matrix{{1.0, kTs}, {0.0, 1.0}}, .B = Matrix{{0.005}, {0.1}}, .C = Matrix{{1.0, 0.0}}, .Ts = kTs};

constexpr auto kRelay = design::mpc<15, 5>(kCart, design::MPCCost{.Qy = 1.0, .Rdu = 0.001}, design::IntegerInputs{0}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
static_assert(kRelay.success);

/// A tank heated by a valve and by up to three stages of a fixed heater: one output on two inputs (IntegerInputs' example).
constexpr double     kPeriod = 10.0;
constexpr StateSpace kTank{.A = Matrix{{-0.002}}, .B = Matrix{{0.03, 0.05}}, .C = Matrix{{1.0}}};
constexpr auto       kHeater = design::mpc<12, 4>(
    kTank, kPeriod, design::MPCCost{.Qy = 1.0, .Rdu = diag(1.0, 2000.0), .Ru = diag(1.0, 0.0)}, design::ActuatorLimits{.lower = {0.0, 0.0}, .upper = {1.0, 3.0}},
    design::IntegerInputs{1}, design::TrackedOutputs{}
);
static_assert(kHeater.mpc.max_iterations * damp::detail::relaxation_iterations<8, 8> == 25600); // the worst case IntegerInputs' page gives this design
static_assert(decltype(kHeater.mpc)::NZ1 == 8 && decltype(kHeater.mpc)::NI1 == 8);

/// Its law on an operating point off the integers, far from 0: Law<kRes, T> needs the design at namespace scope.
constexpr design::OperatingPoint kFarPoint{.x = {4096.0, -4096.0}, .u = {4096.25, 4096.4}, .y = {4096.0, -4096.0}};
constexpr auto                   kFar = designed(design::ActuatorLimits{.lower = {4094.0, 4094.5}, .upper = {4098.0, 4099.7}}, kFarPoint);
static_assert(kFar.success);

/// Both inputs in steps, each from -1 to 2: a move of one step at most, and output 1 under a limit that the steps to y_ref pass.
template<typename... Opts>
constexpr auto all_steps(const Opts&... opts) {
    return design::mpc<kNP, kNC>(
        kPlant, kWeights, design::IntegerInputs{0, 1}, design::TrackedOutputs{}, design::TerminalCost{}, design::ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {2.0, 2.0}},
        design::ActuatorRateLimits{.lower = {-10.0, -10.0}, .upper = {10.0, 10.0}}, opts...
    );
}
constexpr double kCeiling = 0.9;
constexpr auto   kSteps = all_steps();
constexpr auto   kStepsHard = all_steps(design::OutputLimits{.outputs = {1}, .upper = {kCeiling}, .softness = {.upper = {0.0}}});
constexpr auto   kStepsSoft = all_steps(design::OutputLimits{.outputs = {1}, .upper = {kCeiling}}, design::SlackWeight{20.0});
static_assert(kSteps.success && kStepsHard.success && kStepsSoft.success);
static_assert(std::is_same_v<damp::detail::integer_solver_t<decltype(kStepsSoft.mpc)::shape, float>, damp::detail::SphereDecoder<7, decltype(kStepsSoft.mpc)::NI1, 6, float>>); // six moves and the slack

/** @brief The least cost of any plan of kSteps from @p x, tried one by one and simulated from the cost's definition, with the input held at @p before: of those whose first input is @p first where one is given. */
double least_of_steps(const ColVec<2>& x, const ColVec<2>& before, const ColVec<2>& y_ref, bool hard, double slack_weight, const ColVec<2>* first = nullptr) {
    double least = kMax;
    for (int p = 0; p < 729; ++p) { // a move of -1, 0, or 1 on each input, three times
        ColVec<2> at = x;
        ColVec<2> u = before;
        double    J = 0.0;
        double    slack = 0.0;
        bool      allowed = true;
        int       code = p;
        for (size_t k = 0; k < kNP; ++k) {
            ColVec<2> du{};
            if (k < kNC) {
                du = ColVec{static_cast<double>((code % 3) - 1), static_cast<double>(((code / 3) % 3) - 1)};
                code /= 9;
            }
            u = u + du;
            allowed = allowed && u(0) >= -1.0 && u(0) <= 2.0 && u(1) >= -1.0 && u(1) <= 2.0 && (k > 0 || first == nullptr || u == *first);
            at = next(at, u);
            const ColVec<2> e = at - y_ref;
            J += e.dot(kWeights.Qy * e) + du.dot(kWeights.Rdu * du);
            slack = std::fmax(slack, at(1) - kCeiling);
        }
        allowed = allowed && !(hard && slack > 1e-6);
        least = allowed ? std::fmin(least, J + (slack_weight * slack * slack)) : least;
    }
    return least;
}

constexpr auto kBinary = designed(kTwoLevel);
constexpr auto kUnbounded = designed();
static_assert(kBinary.success && kUnbounded.success);

} // namespace

TEST_SUITE("MPC with integer inputs") {
    TEST_CASE_TEMPLATE("each tick's command starts a plan that costs the least of every integer plan", T, double, float) {
        const double tol = std::is_same_v<T, float> ? 2e-4 : 1e-9;
        SUBCASE("a two-level input beside a continuous one") {
            MPC law{damp::as<T>(designed(kTwoLevel))};
            against_every_plan(law, Oracle{.u = {.lower = {-2.0, 0.0}, .upper = {2.0, 1.0}}}, tol);
        }
        SUBCASE("a multi-level one, the continuous one on its limits") {
            MPC law{damp::as<T>(designed(kLevels))};
            against_every_plan(law, Oracle{.u = {.lower = {-1.0, -2.0}, .upper = {1.0, 3.0}}}, tol);
        }
        SUBCASE("limits between the integers: the ones inside them") {
            MPC law{damp::as<T>(designed(design::ActuatorLimits{.lower = {-1.0, -1.7}, .upper = {1.0, 2.6}}))};
            against_every_plan(law, Oracle{.u = {.lower = {-1.0, -1.0}, .upper = {1.0, 2.0}}}, tol);
        }
        SUBCASE("a move limit of 1.4 steps a tick: 1") {
            MPC law{damp::as<T>(designed(kLevels, design::ActuatorRateLimits{.lower = {-5.0, -14.0}, .upper = {5.0, 14.0}}))};
            against_every_plan(law, Oracle{.u = {.lower = {-1.0, -2.0}, .upper = {1.0, 3.0}}, .move = {.lower = {-0.5, -1.0}, .upper = {0.5, 1.0}}}, tol);
        }
        SUBCASE("limits moved at run time, between the integers too") {
            MPC  law{damp::as<T>(designed(kTwoLevel))};
            auto lim = law.actuator_limits();
            lim.lower[1] = static_cast<T>(-1.5);
            lim.upper[1] = static_cast<T>(2.5);
            REQUIRE(law.set_limits(lim));
            against_every_plan(law, Oracle{.u = {.lower = {-2.0, -1.0}, .upper = {2.0, 2.0}}}, tol);
        }
    }

    TEST_CASE_TEMPLATE("with every input an integer, each tick's command starts a plan that costs the least, under a hard and a soft output limit too", T, double, float) {
        const auto loop = [](const auto& res, bool hard, double slack_weight) {
            MPC       law{damp::as<T>(res)};
            ColVec<2> x{};
            ColVec<2> before{};
            int       moved = 0;
            int       held_back = 0;
            size_t    most = 0;
            for (int k = 0; k < 80; ++k) {
                CAPTURE(k);
                const ColVec<2>    y_ref = ((k / 20) % 2 == 0) ? ColVec{1.1, 1.3} : ColVec{-0.6, -0.2};
                const ColVec<2, T> u = law.step(ColVec<2, T>{damp::as<T>(y_ref)}, ColVec<2, T>{damp::as<T>(x)});
                const ColVec<2>    ud{damp::as<double>(u)};
                const double       least = least_of_steps(x, before, y_ref, hard, slack_weight);
                if (least < kMax) { // past a hard limit no plan may meet it
                    REQUIRE(law.last_qp_status() == QPStatus::Success);
                    CHECK(least_of_steps(x, before, y_ref, hard, slack_weight, &ud) <= least + (1e-5 * (1.0 + least)));
                    held_back += (least > least_of_steps(x, before, y_ref, false, 0.0) + 1e-6) ? 1 : 0;
                }
                CHECK((whole(u(0)) && whole(u(1))));
                most = std::max(most, law.last_iterations());
                moved += (ud != before) ? 1 : 0;
                before = ud;
                x = next(x, ud) + ColVec{0.02 * std::sin(1.7 * k), 0.03 * std::cos(2.3 * k)};
            }
            CHECK(moved >= 5);
            CHECK(most < 600); // of the 1,548 nodes there are with a slack
            return held_back;
        };
        CHECK(loop(kSteps, false, 0.0) == 0);
        CHECK(loop(kStepsHard, true, 0.0) > 5); // the limit changed the best plan
        CHECK(loop(kStepsSoft, false, 20.0) > 5);
    }

    TEST_CASE("a sphere decoder out of nodes applies the best plan it has, and ticks at compile time") {
        for (const size_t nodes : {1U, 4U, 6U, 9U, 20U}) {
            CAPTURE(nodes);
            MPC       law{all_steps(design::QPIterations{nodes})};
            ColVec<2> x{};
            ColVec<2> before{};
            size_t    cut = 0;
            for (int k = 0; k < 60; ++k) {
                const ColVec<2> u = law.step(ColVec{1.1, 1.3}, x);
                CHECK(law.last_iterations() <= nodes);
                cut += (law.last_qp_status() == QPStatus::MaxIterations) ? 1U : 0U;
                CHECK((whole(u(0)) && whole(u(1)) && u(0) >= -1.0 && u(0) <= 2.0 && u(1) >= -1.0 && u(1) <= 2.0));
                CHECK(std::fabs(u(0) - before(0)) <= 1.0);
                CHECK(std::fabs(u(1) - before(1)) <= 1.0);
                before = u;
                x = next(x, u);
            }
            CHECK(cut > 0);
            CHECK(std::fabs(x(0) - 1.1) < 0.5); // it still tracks, to about a step's worth
            CHECK(std::fabs(x(1) - 1.3) < 0.5);
        }

        static_assert([] {
            MPC        law{kStepsSoft};
            const auto u = law.step(ColVec{1.1, 1.3}, ColVec{0.0, 0.0});
            return law.last_qp_status() == QPStatus::Success && u == ColVec{1.0, 1.0};
        }());
    }

    TEST_CASE_TEMPLATE("about an operating point off the integers the absolute command is one, and the plan the best, at 0.4 and at 4096.4", T, double, float) {
        const double tol = std::is_same_v<T, float> ? 5e-3 : 1e-8; // the readings round at 4096: 2.4e-4 in float
        SUBCASE("near 0") {
            const design::OperatingPoint point{.x = {0.5, 0.3}, .u = {0.2, 0.4}, .y = {0.5, 0.3}};
            MPC                          law{damp::as<T>(designed(kLevels, point))};
            against_every_plan(law, Oracle{.u = {.lower = {-1.0, -2.0}, .upper = {1.0, 3.0}}, .x_op = point.x, .u_op = point.u}, tol);
        }
        const Oracle far{.u = {.lower = {4094.0, 4095.0}, .upper = {4098.0, 4099.0}}, .x_op = kFarPoint.x, .u_op = kFarPoint.u};
        SUBCASE("far from it") {
            MPC law{damp::as<T>(kFar)};
            against_every_plan(law, far, tol);
        }
        SUBCASE("far from it, on the Law, the point moved there from 0") {
            constexpr auto kAtZero = designed(design::ActuatorLimits{.lower = {4094.0, 4094.5}, .upper = {4098.0, 4099.7}}, design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.0, 0.0}, .y = {0.0, 0.0}});
            MPC            law{damp::as<T>(kAtZero)};
            REQUIRE(law.set_operating_point(kFarPoint));
            law.reset();
            against_every_plan(law, far, tol);
        }
    }

    TEST_CASE("actuator_limits() reports the integers inside a limit, a rate as given, and what leaves no integer or no step is refused") {
        using design::DesignStatus;
        const auto between = designed(design::ActuatorLimits{.lower = {-1.5, -1.7}, .upper = {1.5, 2.6}}, design::ActuatorRateLimits{.lower = {-5.0, -14.0}, .upper = {5.0, 14.0}});
        REQUIRE(between.success);
        CHECK(between.limits.actuator.lower == ColVec{-1.5, -1.0}); // the continuous input's as given
        CHECK(between.limits.actuator.upper == ColVec{1.5, 2.0});
        MPC        law{between};
        const auto in_force = [&] {
            const auto box = law.actuator_limits();
            const auto rate = law.actuator_rate_limits();
            return box.upper[0] == 1.5 && box.upper[1] == 2.0 && rate.upper[0] == 5.0 && rate.upper[1] == 14.0;
        };
        CHECK(in_force());

        CHECK(designed(design::ActuatorLimits{.lower = {-1.0, 0.2}, .upper = {1.0, 0.8}}).status == DesignStatus::invalid_parameter);                // no integer
        CHECK(designed(kLevels, design::ActuatorRateLimits{.lower = {-5.0, -9.0}, .upper = {5.0, 9.0}}).status == DesignStatus::invalid_parameter);  // 0.9 of a step
        CHECK(designed(kLevels, design::ActuatorRateLimits{.lower = {-5.0, -9.0}, .upper = {5.0, 20.0}}).status == DesignStatus::invalid_parameter); // up, and never down
        CHECK(designed(kLevels, design::ActuatorRateLimits{.lower = {-5.0, 12.0}, .upper = {5.0, 18.0}}).status == DesignStatus::invalid_parameter); // [1.2, 1.8]
        CHECK(designed(kLevels, design::ActuatorRateLimits{.lower = {-5.0, 0.0}, .upper = {5.0, 0.0}}).success);                                     // held on purpose
        CHECK(design::mpc<4, 2>(kPlant, kWeights, design::IntegerInputs{2}).status == DesignStatus::bad_index_lists);
        CHECK(design::mpc<4, 2>(kPlant, kWeights, design::IntegerInputs{1, 1}).status == DesignStatus::bad_index_lists);

        const auto refused = [&](const auto& lim) { return !law.set_limits(lim) && in_force(); };
        CHECK(refused(design::ActuatorLimits{.lower = {-1.5, 0.2}, .upper = {1.5, 0.8}}));
        auto slow = law.actuator_rate_limits();
        slow.upper[1] = 9.0;
        CHECK(refused(slow));
        CHECK(refused(design::ActuatorLimits{.upper = {1.5, runtime_nan()}}));

        //! A limit a rounding error under an integer is that integer: 290 per second over 0.1 s, and the ulp under 30
        const auto rounded = designed(design::ActuatorLimits{.lower = {-1.0, -30.0}, .upper = {1.0, 30.0 * (1.0 - 1e-16)}}, design::ActuatorRateLimits{.lower = {-5.0, -290.0}, .upper = {5.0, 290.0}});
        REQUIRE(rounded.success);
        CHECK(rounded.limits.actuator.upper(1) == 30.0);
        CHECK(rounded.mpc.b_bound.upper(1) == 29.0);
    }

    TEST_CASE_TEMPLATE("a limit a rounding error past 0 is 0, as one past another integer is that integer (#725)", T, double, float) {
        //! The tolerance was 4ε of the integer, none at 0: a lower limit of 1e-17 became 1.
        CHECK(damp::detail::integer_below(handed_over(static_cast<T>(-1e-17))) == T{0});
        CHECK(damp::detail::integer_below(handed_over(static_cast<T>(1e-17))) == T{0});
        CHECK(damp::detail::integer_below(handed_over(T{-4} * eps<T>())) == T{0});
        CHECK(damp::detail::integer_below(handed_over(T{-8} * eps<T>())) == T{-1}); // past roundoff
        CHECK(damp::detail::integer_below(handed_over(T{30} * (T{1} - eps<T>()))) == T{30});

        MPC  law{damp::as<T>(designed(design::ActuatorLimits{.lower = {-1.0, 1e-17}, .upper = {1.0, 3.0}}))};
        auto lim = law.actuator_limits();
        CHECK(lim.lower[1] == T{0});
        lim.lower[1] = static_cast<T>(1e-17);
        CHECK(law.set_limits(lim));
        CHECK(law.actuator_limits().lower[1] == T{0});
    }

    TEST_CASE("IntegerInputs lists its inputs as TrackedOutputs does, and needs one") {
        static_assert(std::is_same_v<decltype(design::IntegerInputs{0, 2}), design::IntegerInputs<2>>);
        static_assert(std::is_same_v<decltype(design::IntegerInputs{{0, 2}}), design::IntegerInputs<2>>);
        static_assert(design::IntegerInputs{.inputs = {0, 2}}.inputs[1] == 2);
        static_assert(kBinary.mpc.shape.nui == 1 && kBinary.mpc.scale_u(0) == 4.0 && kBinary.mpc.scale_u(1) == 1.0); // unit scale on the integer input alone
        static_assert(kBinary.mpc.max_iterations == 16 * kNC);
    }

    TEST_CASE_TEMPLATE("an input applied that was no integer: the next command is one, its moves counted from the nearest", T, double, float) {
        MPC                law{damp::as<T>(designed(kLevels, design::ActuatorRateLimits{.lower = {-5.0, -10.0}, .upper = {5.0, 10.0}}))};
        const ColVec<2, T> up{T{3}, T{3}};
        const ColVec<2, T> x{};
        for (const double applied : {1.4, -0.4, 0.5000001}) {
            CAPTURE(applied);
            const T nearest = static_cast<T>(std::nearbyint(applied));
            law.back_calculate(ColVec<2, T>{T{0}, static_cast<T>(applied)});
            CHECK(law.step(up, x)(1) == nearest + T{1});
            CHECK(law.last_command()(1) == nearest + T{1});
            law.track(ColVec<2, T>{T{0}, static_cast<T>(applied)}, up, x);
            CHECK(law.last_command()(1) == static_cast<T>(applied)); // what the plant received, as it was
            CHECK(law.step(up, x)(1) == nearest + T{1});
        }
        //! Outside the limits: the one way back is the limit, whatever the rate
        law.back_calculate(ColVec<2, T>{T{0}, static_cast<T>(5.3)});
        CHECK(law.step(up, x)(1) == T{3});
        //! A feedforward added outside: the plant's input is the integer
        law.back_calculate(ColVec<2, T>{T{0}, T{1}}, ColVec<2, T>{T{0}, static_cast<T>(0.25)});
        CHECK(law.step(up, x)(1) + static_cast<T>(0.25) == T{2});
    }

    TEST_CASE_TEMPLATE("a search out of its budget applies the best integer plan it has, else the rounded plan, else its input", T, double, float) {
        const ColVec<2, T> up{static_cast<T>(1.1), static_cast<T>(1.3)};
        SUBCASE("in every loop, whatever the budget, an integer inside the limits") {
            size_t cut = 0;
            for (const size_t budget : {1U, 2U, 3U, 5U, 9U}) {
                CAPTURE(budget);
                MPC       law{damp::as<T>(designed(kLevels, design::ActuatorRateLimits{.lower = {-5.0, -10.0}, .upper = {5.0, 10.0}}, design::QPIterations{budget}))};
                ColVec<2> x{};
                T         before{0};
                double    late = 0.0;
                for (int k = 0; k < 80; ++k) {
                    const ColVec<2, T> u = law.step(up, ColVec<2, T>{damp::as<T>(x)});
                    CHECK(law.last_iterations() <= budget);
                    CHECK((law.last_qp_status() == QPStatus::Success || law.last_qp_status() == QPStatus::MaxIterations));
                    cut += (law.last_qp_status() == QPStatus::MaxIterations) ? 1U : 0U;
                    CHECK(whole(u(1)));
                    CHECK(u(1) >= T{-2});
                    CHECK(u(1) <= T{3});
                    CHECK(std::fabs(u(1) - before) <= T{1});
                    before = u(1);
                    x = next(x, ColVec<2>{damp::as<double>(u)});
                    late = (k >= 60) ? std::fmax(late, std::fabs(x(1) - 1.3)) : late;
                }
                CHECK(late < 0.4); // it still tracks, to about a step's worth
            }
            CHECK(cut > 40);
        }
        SUBCASE("one relaxation: its plan, the steps rounded") {
            MPC                law{damp::as<T>(designed(kLevels, design::QPIterations{1}))};
            MPC                relaxed{damp::as<T>(design::mpc<kNP, kNC>(kPlant, kWeights, design::TrackedOutputs{}, design::TerminalCost{}, kLevels))};
            const ColVec<2, T> small{static_cast<T>(0.3), static_cast<T>(0.25)};
            const auto         u = law.step(small, ColVec<2, T>{});
            const auto         plan = relaxed.step(small, ColVec<2, T>{});
            CHECK(law.last_qp_status() == QPStatus::MaxIterations);
            CHECK(!whole(plan(1)));
            CHECK(u(1) == std::nearbyint(plan(1)));
            CHECK(u(0) == doctest::Approx(plan(0)).epsilon(1e-3));
        }
        SUBCASE("a hard output limit the rounded plan breaks: the input held") {
            //! One output's ceiling just above what no input gives: a step up breaks it
            const auto res = designed(kLevels, design::QPIterations{1}, design::OutputLimits{.outputs = {1}, .upper = {0.12}, .softness = {.upper = {0.0}}});
            REQUIRE(res.success);
            MPC        law{damp::as<T>(res)};
            const auto u = law.step(ColVec<2, T>{T{0}, T{1}}, ColVec<2, T>{});
            CHECK(law.last_qp_status() == QPStatus::MaxIterations);
            CHECK(u == ColVec<2, T>{});
        }
    }

    TEST_CASE_TEMPLATE("a NaN measurement holds an integer", T, double, float) {
        MPC law{damp::as<T>(designed(kLevels))};
        law.back_calculate(ColVec<2, T>{static_cast<T>(0.5), static_cast<T>(1.7)});
        const auto u = law.step(ColVec<2, T>{T{1}, T{1}}, ColVec<2, T>{runtime_nan<T>(), T{0}});
        CHECK(law.last_qp_status() == QPStatus::NonFinite);
        CHECK(u(0) == static_cast<T>(0.5));
        CHECK(u(1) == T{2});
    }

    TEST_CASE_TEMPLATE("the Law, its ::Tunable, and the ::Dense of one design give the same commands, without limits too", T, double, float) {
        const auto same = [](auto law, auto tunable, auto dense) {
            ColVec<2> x{};
            for (int k = 0; k < 40; ++k) {
                const ColVec<2, T> r{static_cast<T>(1.1), static_cast<T>((k < 20) ? 1.3 : -0.4)};
                const ColVec<2, T> m{damp::as<T>(x)};
                const auto         u = law.step(r, m);
                const auto         v = dense.step(r, m);
                CHECK(whole(u(1)));
                CHECK(u(1) == v(1));
                CHECK(u(1) == tunable.step(r, m)(1));
                CHECK(u(0) == doctest::Approx(v(0)).epsilon(1e-4));
                x = next(x, ColVec<2>{damp::as<double>(u)});
            }
        };
        static constinit Law<kBinary, T> at_build{}; // its factor formed there
        same(at_build, typename Law<kBinary, T>::Tunable{}, typename Law<kBinary, T>::Dense{damp::as<T>(kBinary)});
        same(Law<kUnbounded, T>{}, typename Law<kUnbounded, T>::Tunable{}, typename Law<kUnbounded, T>::Dense{damp::as<T>(kUnbounded)}); // a QP without a row, still searched
    }

    TEST_CASE_TEMPLATE("a relay alone drives a double integrator to rest, and a continuous input takes up what the steps leave", T, double, float) {
        MPC       relay{damp::as<T>(kRelay)};
        ColVec<2> x{1.0, 0.0};
        for (int k = 0; k < 150; ++k) {
            const T u = relay.step(ColVec<2, T>{damp::as<T>(x)});
            CHECK((u == T{-1} || u == T{0} || u == T{1}));
            x = (kCart.A * x) + (kCart.B * ColVec<1>{static_cast<double>(u)});
        }
        CHECK(std::fabs(x(0)) < 0.05); // within what a step leaves

        //! One output on two inputs: the steps take most of it, the continuous one the rest, with no offset
        Law<kHeater, T> law;
        const auto      sampled = discretize(kTank, kPeriod).sys;
        ColVec<1>       temp{};
        for (int k = 0; k < 150; ++k) {
            const auto u = law.step(T{30}, ColVec<1, T>{damp::as<T>(temp)});
            CHECK(whole(u(1)));
            temp = (sampled.A * temp) + (sampled.B * ColVec<2>{damp::as<double>(u)});
        }
        CHECK(std::fabs(temp(0) - 30.0) < 0.5);
    }

    TEST_CASE_TEMPLATE("through a filter, with a disturbance model, delays, a measured load, soft limits, and the DARE cost", T, double, float) {
        const auto res = design::mpc<10, 4>(
            kInTime, kTs, design::MPCCost{.Qy = diag(1.0, 1.0), .Rdu = diag(0.001, 0.002)}, design::IntegerInputs{1}, kLevels, design::ActuatorRateLimits{.lower = {-10.0, -10.0}, .upper = {10.0, 10.0}},
            design::KalmanNoise{.Q = diag(1e-3, 1e-3), .R = diag(1e-4, 1e-4)}, design::TrackedOutputs{}, design::InputDisturbance{.walk = diag(1e-3, 1e-3)}, design::InputDelay<1>{kTs},
            design::MeasuredDisturbance{.Bd = Matrix{{0.5}, {0.2}}}, design::OutputLimits{.outputs = {0}, .upper = {1.5}}, design::StateLimits{.states = {1}, .lower = {-0.5}}
        );
        REQUIRE(res.success);
        MPC        law{damp::as<T>(res)};
        const auto sampled = discretize(kInTime, kTs).sys;
        ColVec<2>  x{};
        ColVec<2>  on_its_way{};
        double     mean = 0.0;
        int        levels_seen = 0;
        for (int k = 0; k < 300; ++k) {
            const T    d = (k > 100) ? T{1} : T{0};
            const auto u = law.step(ColVec<2, T>{static_cast<T>(1.2), static_cast<T>(0.6)}, ColVec<1, T>{d}, ColVec<2, T>{damp::as<T>(x)});
            CHECK(whole(u(1)));
            CHECK(u(1) <= T{3});
            CHECK(u(1) >= T{-2});
            x = (sampled.A * x) + (sampled.B * ColVec<2>(on_its_way + ColVec{0.2, 0.3})) + ColVec{0.05 * static_cast<double>(d), 0.02 * static_cast<double>(d)};
            levels_seen += (static_cast<double>(u(1)) != on_its_way(1)) ? 1 : 0;
            on_its_way = ColVec<2>{damp::as<double>(u)};
            mean += (k >= 200) ? x(1) / 100.0 : 0.0;
        }
        CHECK(levels_seen > 2);
        CHECK(std::fabs(mean - 0.6) < 0.05); // the load the model learned taken off, to the steps' ripple
        CHECK(x(0) < 1.6);
    }

    TEST_CASE_TEMPLATE("a Preview, an input target, and a planned trajectory on the delay states between the integers", T, double, float) {
        const auto res = design::mpc<10, 4>(
            kInTime, kTs, design::MPCCost{.Qy = diag(1.0, 1.0), .Rdu = diag(0.001, 0.002), .Ru = diag(0.01, 0.01)}, design::IntegerInputs{1}, kLevels, design::TrackedOutputs{},
            design::InputDelay<1>{kTs}
        );
        REQUIRE(res.success);
        MPC law{damp::as<T>(res)};
        REQUIRE(law.set_input_target(ColVec<2, T>{static_cast<T>(0.1), static_cast<T>(0.4)}));
        const auto sampled = discretize(kInTime, kTs).sys;
        ColVec<2>  x{};
        ColVec<2>  on_its_way{};
        for (int k = 0; k < 60; ++k) {
            typename decltype(law)::Preview ahead{};
            for (size_t j = 0; j < ahead.size(); ++j) {
                ahead[j] = ColVec<2, T>{static_cast<T>(0.02 * static_cast<double>(k)), static_cast<T>(0.01 * static_cast<double>(k + static_cast<int>(j)))};
            }
            const ColVec<2, T> m{damp::as<T>(x)};
            const ColVec<2, T> plan{static_cast<T>(0.1), static_cast<T>(0.3 * static_cast<double>(k % 5))}; // a planned move of 0.3 of a step, and one back of 1.2
            const ColVec<4, T> x_ref{T{0}, T{0}, static_cast<T>(0.1), static_cast<T>(0.3 * static_cast<double>((k + 4) % 5))};
            const auto         u = (k % 2 == 0) ? law.step(ahead, m) : law.step(ahead, x_ref, plan, m);
            CHECK(whole(u(1)));
            CHECK(u(1) <= T{3});
            CHECK(u(1) >= T{-2});
            x = (sampled.A * x) + (sampled.B * on_its_way);
            on_its_way = ColVec<2>{damp::as<double>(u)};
        }
    }
}
