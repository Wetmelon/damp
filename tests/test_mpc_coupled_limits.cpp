// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_coupled_limits.cpp
 * @brief An MPC with limits on combinations of its inputs, moves, and outputs (design::CoupledLimits,
 *        #454): its commands against a dense QP written from the limits' definition, against the options
 *        that bound one signal each, a current inside its circle, a budget two actuators share, a tick
 *        without a plan, the refusals, and the integer inputs, held moves, and explicit laws beside it.
 */

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/qp_solvers.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.1;

/// Two inputs and two outputs that act on each other, sampled.
constexpr StateSpace kPlant{
    .A = Matrix{{0.9, 0.1}, {-0.05, 0.8}},
    .B = Matrix{{0.1, 0.02}, {0.03, 0.2}},
    .C = Matrix{{1.0, 0.0}, {0.2, 1.0}},
    .Ts = kTs,
};

/// The same kind of plant, continuous.
constexpr StateSpace kTanks{.A = Matrix{{-1.0, 0.2}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};

constexpr design::MPCCost     kCost{.Qy = diag(1.0, 1.0), .Rdu = diag(0.02, 0.02)};
constexpr design::SlackWeight kSlack{100.0};

/// What the rows of a dense plan read and hold, hard where a softness is 0.
template<size_t NG>
struct Coupled {
    Matrix<NG, 2> Eu{};
    Matrix<NG, 2> Edu{};
    Matrix<NG, 2> Ey{};
    ColVec<NG>    lower{};
    ColVec<NG>    upper{};
    ColVec<NG>    softness{};
};

/// A spread of states, inputs, and references, the same on every run.
struct Spread {
    unsigned state{1u};

    double next(double size) {
        state = (state * 1103515245u) + 12345u;
        return size * ((static_cast<double>((state >> 16) & 0x7fffu) / 16383.5) - 1.0);
    }
};

/**
 * The plan of NC moves over NP periods as a dense QP on [Δu; ε], its cost and its rows simulated from their
 * definitions, with no part of the law's QP: each coupled limit at every sample k = 0 … NP, u_k and Δu_k the
 * input and the move of the period that starts there, and the last input held at the end.
 */
template<size_t NP, size_t NC, size_t NG>
struct DensePlan {
    static constexpr size_t NV = (2 * NC) + 1;

    Coupled<NG> rows{};
    ColVec<2>   y_ref{};
    double      box{1.0}; ///< |u| at most this on each input

    struct Trace {
        double                          cost{0.0};
        damp::array<ColVec<NG>, NP + 1> value{}; ///< The combinations at each sample
        damp::array<ColVec<2>, NP>      u{};
    };

    [[nodiscard]] Trace simulate(ColVec<2> x, ColVec<2> u, const ColVec<NV>& z, const ColVec<2>& r) const {
        Trace out{.cost = 100.0 * z(NV - 1) * z(NV - 1)};
        for (size_t k = 0; k <= NP; ++k) {
            const ColVec<2> du = (k < NC) ? ColVec<2>{z(2 * k), z((2 * k) + 1)} : ColVec<2>{};
            u = u + du;
            out.value[k] = (rows.Eu * u) + (rows.Edu * (du * (1.0 / kTs))) + (rows.Ey * (kPlant.C * x)); // a move as its rate per second
            if (k < NP) {
                out.u[k] = u;
                x = (kPlant.A * x) + (kPlant.B * u);
                const ColVec<2> e = (kPlant.C * x) - r;
                out.cost += e.dot(e) + (0.02 * du.dot(du));
            }
        }
        return out;
    }

    /** @brief The first input of the plan from @p x and the input @p u before it, or nothing where no plan meets the rows. */
    [[nodiscard]] damp::optional<ColVec<2>> command(const ColVec<2>& x, const ColVec<2>& u) const {
        const auto unit = [](size_t i) {
            ColVec<NV> e{};
            e(i) = 1.0;
            return e;
        };
        const Trace    none = simulate(x, u, ColVec<NV>{}, y_ref);
        Matrix<NV, NV> H{};
        ColVec<NV>     f{};
        for (size_t i = 0; i < NV; ++i) {
            const double Ji = simulate(x, u, unit(i), y_ref).cost;
            for (size_t j = 0; j < NV; ++j) {
                H(i, j) = simulate(x, u, unit(i) + unit(j), y_ref).cost - Ji - simulate(x, u, unit(j), y_ref).cost + none.cost;
            }
            f(i) = Ji - none.cost - (0.5 * H(i, i));
        }
        constexpr size_t       NI = (2 * NG * (NP + 1)) + (4 * NP) + 1;
        Matrix<NI, NV>         A{};
        ColVec<NI>             b{};
        damp::array<Trace, NV> per{};
        for (size_t i = 0; i < NV; ++i) {
            per[i] = simulate(ColVec<2>{}, ColVec<2>{}, unit(i), ColVec<2>{});
        }
        size_t row = 0;
        for (size_t k = 0; k <= NP; ++k) {
            for (size_t g = 0; g < NG; ++g) {
                bool moves = false;
                for (size_t i = 0; i + 1 < NV; ++i) {
                    A(row, i) = per[i].value[k](g);
                    A(row + 1, i) = -per[i].value[k](g);
                    moves = moves || per[i].value[k](g) != 0.0;
                }
                A(row, NV - 1) = -rows.softness(g);
                A(row + 1, NV - 1) = -rows.softness(g);
                b(row) = moves ? rows.upper(g) - none.value[k](g) : 1e6; // one no move reaches is not the plan's to meet
                b(row + 1) = moves ? none.value[k](g) - rows.lower(g) : 1e6;
                row += 2;
            }
        }
        for (size_t k = 0; k < NP; ++k) {
            for (size_t j = 0; j < 2; ++j) {
                for (size_t i = 0; i + 1 < NV; ++i) {
                    A(row, i) = per[i].u[k](j);
                    A(row + 1, i) = -per[i].u[k](j);
                }
                b(row) = box - none.u[k](j);
                b(row + 1) = box + none.u[k](j);
                row += 2;
            }
        }
        A(row, NV - 1) = -1.0;
        const auto plan = design::solve_qp(H, f, A, b);
        if (!plan.success) {
            return damp::nullopt;
        }
        return ColVec<2>{u(0) + plan.x(0), u(1) + plan.x(1)};
    }
};

/** @brief The law's command at the state @p x from the input @p u toward @p r. */
template<typename T, typename L>
ColVec<2> command_at(L& law, const ColVec<2>& x, const ColVec<2>& u, const ColVec<2>& r) {
    law.back_calculate(damp::as<T>(u));
    law.update(damp::as<T>(x));
    return damp::as<double>(ColVec<2, T>(law.control(damp::as<T>(r))));
}

/** @brief Counts the ticks of @p law whose command is the dense plan's, checked, over a spread of states, and those a coupled limit changes. */
template<typename T, size_t NP, size_t NC, size_t NG, typename Res, typename Free>
void check_dense(const Res& res, const Free& unlimited, const Coupled<NG>& rows, double tol) {
    REQUIRE(res.success);
    REQUIRE(unlimited.success);
    MPC                   law{damp::as<T>(res)};
    MPC                   free{damp::as<T>(unlimited)};
    DensePlan<NP, NC, NG> dense{.rows = rows};
    Spread                spread{};
    int                   limited = 0;
    int                   without_plan = 0;
    for (int i = 0; i < 60; ++i) {
        CAPTURE(i);
        const ColVec<2> x{spread.next(0.6), spread.next(0.6)};
        const ColVec<2> u{spread.next(0.8), spread.next(0.8)};
        dense.y_ref = ColVec<2>{spread.next(0.8), spread.next(0.8)};
        const auto expected = dense.command(x, u);
        const auto got = command_at<T>(law, x, u, dense.y_ref);
        if (!expected) {
            CHECK(law.last_qp_status() == QPStatus::Infeasible);
            ++without_plan;
            continue;
        }
        CHECK(law.last_qp_status() == QPStatus::Success);
        CHECK(std::fabs(got(0) - (*expected)(0)) < tol);
        CHECK(std::fabs(got(1) - (*expected)(1)) < tol);
        limited += (damp::abs(got(0) - command_at<T>(free, x, u, dense.y_ref)(0)) > 1e-3) ? 1 : 0;
    }
    CHECK(limited > 15);
    CHECK(without_plan < 15);
}

constexpr design::ActuatorLimits kBox{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};

/** @brief Whether the results of two designs hold the same QP, of @p from rows moved by @p to in the second. */
template<typename A, typename B>
void check_same_commands(A& a, B& b, double tol, double size = 0.6) {
    Spread spread{};
    for (int i = 0; i < 80; ++i) {
        CAPTURE(i);
        const ColVec<2> x{spread.next(size), spread.next(size)};
        const ColVec<2> u{spread.next(0.8), spread.next(0.8)};
        const ColVec<2> r{spread.next(0.8), spread.next(0.8)};
        const auto      ua = command_at<double>(a, x, u, r);
        const auto      ub = command_at<double>(b, x, u, r);
        CHECK(a.last_qp_status() == b.last_qp_status());
        CHECK(std::fabs(ua(0) - ub(0)) < tol);
        CHECK(std::fabs(ua(1) - ub(1)) < tol);
        CHECK(std::fabs(a.last_slack() - b.last_slack()) < tol);
    }
}

constexpr double kCos = 0.9238795325112867;  // cos(π/8)
constexpr double kHalf = 0.7071067811865476; // cos(π/4)

/// The sides of an octagon on two signals, and the ones inside a circle: a current of at most 10 A, hard on
/// the outputs, and inputs of at most 1. Outside the test cases: clang deduces no matrix set to a constant in a template.
constexpr Matrix                kOctagon{{1.0, 0.0}, {0.0, 1.0}, {kHalf, kHalf}, {kHalf, -kHalf}};
constexpr double                kMax = 10.0; // [A]
constexpr double                kSide = kMax * kCos;
constexpr design::CoupledLimits kCurrent{
    .Ey = kOctagon,
    .lower = {-kSide, -kSide, -kSide, -kSide},
    .upper = {kSide, kSide, kSide, kSide},
    .softness = {.lower = {0.0, 0.0, 0.0, 0.0}, .upper = {0.0, 0.0, 0.0, 0.0}}
};
constexpr design::CoupledLimits kUnitCircle{.Eu = kOctagon, .lower = {-kCos, -kCos, -kCos, -kCos}, .upper = {kCos, kCos, kCos, kCos}};
constexpr design::MPCCost       kSlow{.Qy = 10.0, .Rdu = 0.05};
constexpr design::MPCCost       kHeatCost{.Qy = 1.0, .Rdu = diag(0.05, 0.11, 0.07), .Ru = diag(1e-3, 1e-3, 1e-3)};

} // namespace

TEST_SUITE("MPC with coupled limits") {
    TEST_CASE_TEMPLATE("the command is the dense plan's under limits on inputs, on moves, and on both", T, double, float) {
        const double tol = std::is_same_v<T, float> ? 1e-4 : 1e-8;
        const auto   unlimited = design::mpc<8, 3>(kPlant, kCost, kSlack, kBox, design::TrackedOutputs{}, design::TerminalCost{});

        // inputs alone, at the 3 moves: a budget and a difference
        constexpr design::CoupledLimits kInputs{.Eu = Matrix{{1.0, 1.0}, {1.0, -1.0}}, .lower = {-0.6, -0.5}, .upper = {0.6, 0.5}};
        const auto                      inputs = design::mpc<8, 3>(kPlant, kCost, kSlack, kBox, kInputs, design::TrackedOutputs{}, design::TerminalCost{});
        static_assert(decltype(inputs)::shape.nclp == 3);
        check_dense<T, 8, 3>(inputs, unlimited, Coupled<2>{.Eu = kInputs.Eu, .lower = {-0.6, -0.5}, .upper = {0.6, 0.5}}, tol);

        // moves alone: the sum of two moves
        constexpr design::CoupledLimits kMoves{.Edu = Matrix{{1.0, 1.0}}, .lower = {-2.0}, .upper = {3.0}}; // per second
        const auto                      moves = design::mpc<8, 3>(kPlant, kCost, kSlack, kBox, kMoves, design::TrackedOutputs{}, design::TerminalCost{});
        static_assert(decltype(moves)::shape.nclp == 3);
        check_dense<T, 8, 3>(moves, unlimited, Coupled<1>{.Edu = kMoves.Edu, .lower = {-2.0}, .upper = {3.0}}, tol);

        // both: the period after the last move has the input without the move, a limit of its own
        constexpr design::CoupledLimits kBoth{.Eu = Matrix{{0.5, 0.2}, {0.0, 1.0}}, .Edu = Matrix{{0.1, 0.0}, {0.0, -0.08}}, .lower = {-0.3, -0.4}, .upper = {0.3, 0.4}};
        const auto                      both = design::mpc<8, 3>(kPlant, kCost, kSlack, kBox, kBoth, design::TrackedOutputs{}, design::TerminalCost{});
        static_assert(decltype(both)::shape.nclp == 8);
        check_dense<T, 8, 3>(both, unlimited, Coupled<2>{.Eu = kBoth.Eu, .Edu = kBoth.Edu, .lower = {-0.3, -0.4}, .upper = {0.3, 0.4}}, tol);
    }

    TEST_CASE_TEMPLATE("the command is the dense plan's under limits with outputs, soft by default and hard beside a row of inputs", T, double, float) {
        const double tol = std::is_same_v<T, float> ? 1e-4 : 1e-8;
        const auto   unlimited = design::mpc<8, 3>(kPlant, kCost, kSlack, kBox, design::TrackedOutputs{}, design::TerminalCost{});
        const Matrix Eu{{1.0, 0.0}, {1.0, 1.0}, {0.0, 0.0}};
        const Matrix Edu{{0.03, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
        const Matrix Ey{{0.8, -0.5}, {0.0, 0.0}, {1.0, -1.0}};
        const auto   res = design::mpc<8, 3>(
            kPlant, kCost, kSlack, kBox, design::CoupledLimits{.Eu = Eu, .Edu = Edu, .Ey = Ey, .lower = {-0.5, -0.7, -0.4}, .upper = {0.5, 0.7, 0.4}}, design::TrackedOutputs{}, design::TerminalCost{}
        );
        static_assert(decltype(res)::shape.nclp == 9);
        CHECK(res.mpc.coupling.softness.upper == ColVec{1.0, 0.0, 1.0}); // a row of inputs alone is hard
        CHECK(res.mpc.coupling.softness.lower == ColVec{1.0, 0.0, 1.0});
        check_dense<T, 8, 3>(
            res, unlimited, Coupled<3>{.Eu = Eu, .Edu = Edu, .Ey = Ey, .lower = {-0.5, -0.7, -0.4}, .upper = {0.5, 0.7, 0.4}, .softness = {1.0, 0.0, 1.0}}, tol
        );

        // every row hard, where some of the draws have no plan
        const auto hard = design::mpc<8, 3>(
            kPlant, kCost, kSlack, kBox, design::CoupledLimits{.Eu = Eu, .Edu = Edu, .Ey = Ey, .lower = {-0.9, -0.7, -0.9}, .upper = {0.9, 0.7, 0.9}, .softness = {.lower = {0.0, 0.0, 0.0}, .upper = {0.0, 0.0, 0.0}}},
            design::TrackedOutputs{}, design::TerminalCost{}
        );
        check_dense<T, 8, 3>(hard, unlimited, Coupled<3>{.Eu = Eu, .Edu = Edu, .Ey = Ey, .lower = {-0.9, -0.7, -0.9}, .upper = {0.9, 0.7, 0.9}}, tol);
    }

    TEST_CASE("a row that reads one signal is the option that bounds it") {
        constexpr Matrix kOne{{1.0, 0.0}, {0.0, 1.0}};
        // the inputs: an ActuatorLimits, also under a delay and held moves
        {
            constexpr design::InputDelay<2>  kDelay{0.15};
            constexpr design::HoldSteps      kHolds{1, 1, 2, 6};
            constexpr design::CoupledLimits  kRows{.Eu = kOne, .lower = {-0.5, -0.3}, .upper = {0.4, 0.6}};
            constexpr design::ActuatorLimits kLimits{.lower = {-0.5, -0.3}, .upper = {0.4, 0.6}};
            MPC                              a{design::mpc<10, 4>(kTanks, kTs, kCost, kSlack, kDelay, kHolds, design::TrackedOutputs{}, kRows)};
            MPC                              b{design::mpc<10, 4>(kTanks, kTs, kCost, kSlack, kDelay, kHolds, design::TrackedOutputs{}, kLimits)};
            check_same_commands(a, b, 1e-8);
        }
        // the moves: per second on every plant, as an ActuatorRateLimits (#717)
        {
            constexpr design::ActuatorRateLimits kRate{.lower = {-2.0, -1.0}, .upper = {3.0, 2.0}};
            MPC                                  a{design::mpc<10, 4>(kTanks, kTs, kCost, kSlack, design::TrackedOutputs{}, design::CoupledLimits{.Edu = kOne, .lower = {-2.0, -1.0}, .upper = {3.0, 2.0}})};
            MPC                                  b{design::mpc<10, 4>(kTanks, kTs, kCost, kSlack, design::TrackedOutputs{}, kRate)};
            check_same_commands(a, b, 1e-8);
            MPC c{design::mpc<10, 4>(kPlant, kCost, kSlack, design::TrackedOutputs{}, design::CoupledLimits{.Edu = kOne, .lower = {-2.0, -1.0}, .upper = {3.0, 2.0}})};
            MPC d{design::mpc<10, 4>(kPlant, kCost, kSlack, design::TrackedOutputs{}, kRate)};
            check_same_commands(c, d, 1e-8);
        }
        // the outputs: an OutputLimits, soft by the same slack, at every period of a hold
        {
            constexpr design::OutputLimits kOutputs{.outputs = {0, 1}, .lower = {-0.2, -0.3}, .upper = {0.3, 0.2}};
            MPC                            a{design::mpc<10, 4>(kPlant, kCost, kSlack, kBox, design::HoldSteps{1, 1, 2, 6}, design::TrackedOutputs{}, design::CoupledLimits{.Ey = kOne, .lower = {-0.2, -0.3}, .upper = {0.3, 0.2}})};
            MPC                            b{design::mpc<10, 4>(kPlant, kCost, kSlack, kBox, design::HoldSteps{1, 1, 2, 6}, design::TrackedOutputs{}, kOutputs)};
            check_same_commands(a, b, 1e-7);
        }
    }

    TEST_CASE_TEMPLATE("a row on an output carries d̂ and a delay's states, and one on the move the trajectory's own", T, double, float) {
        constexpr StateSpace            kCart{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        constexpr design::KalmanNoise   kNoise{.Q = diag(1e-4, 1e-2), .R = 1e-4};
        constexpr design::InputDelay<2> kDelay{0.15};
        const double                    tol = std::is_same_v<T, float> ? 2e-3 : 1e-7;

        const auto a_res = design::mpc<12, 4>(
            kCart, kTs, kSlow, kNoise, design::InputDisturbance{.walk = 1e-2}, kDelay,
            design::CoupledLimits{.Edu = Matrix{{1.0}, {0.0}}, .Ey = Matrix{{0.0}, {1.0}}, .lower = {-4.0, -1.0}, .upper = {4.0, 0.8}}
        );
        const auto b_res = design::mpc<12, 4>(
            kCart, kTs, kSlow, kNoise, design::InputDisturbance{.walk = 1e-2}, kDelay, design::ActuatorRateLimits{.lower = {-4.0}, .upper = {4.0}},
            design::OutputLimits{.outputs = {0}, .lower = {-1.0}, .upper = {0.8}}
        );
        REQUIRE(a_res.success);
        REQUIRE(b_res.success);
        MPC        a{damp::as<T>(a_res)};
        MPC        b{damp::as<T>(b_res)};
        const auto sampled = discretize(kCart, kTs).sys;
        ColVec<2>  x{};
        double     on_its_way = 0.0;
        double     top = 0.0;
        for (int k = 0; k < 120; ++k) {
            CAPTURE(k);
            const T y = static_cast<T>(x(0));
            // a trajectory on the whole delayed model, whose own move each tick is u_ref less the input it sent last
            const double       swing = 0.4 * std::sin(0.3 * k);
            const double       before = 0.4 * std::sin(0.3 * (k - 1));
            const ColVec<4, T> x_ref{T{0}, T{0}, static_cast<T>(before), static_cast<T>(0.4 * std::sin(0.3 * (k - 2)))};
            const T            u = (k < 60) ? a.step(T{1}, y) : a.step(T{0}, x_ref, static_cast<T>(swing), y);
            const T            v = (k < 60) ? b.step(T{1}, y) : b.step(T{0}, x_ref, static_cast<T>(swing), y);
            CHECK(std::fabs(static_cast<double>(u - v)) < tol);
            x = (sampled.A * x) + (sampled.B * ColVec{on_its_way + 0.2}); // a load the model does not know
            on_its_way = static_cast<double>(v);
            top = std::fmax(top, x(0));
        }
        CHECK(top > 0.75); // the limit met
        CHECK(top < 0.85);
    }

    TEST_CASE_TEMPLATE("an octagon keeps the current of two axes inside its circle, where a box does not", T, double, float) {
        // a motor's current, dq: R = 0.1 Ω, L = 1 mH, turning at 400 rad/s, the voltage inside ±24 V
        constexpr double                 kPeriod = 1e-4;
        constexpr StateSpace             kMotor{.A = Matrix{{-100.0, 400.0}, {-400.0, -100.0}}, .B = Matrix{{1000.0, 0.0}, {0.0, 1000.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
        constexpr design::ActuatorLimits kVoltage{.lower = {-24.0, -24.0}, .upper = {24.0, 24.0}};
        const design::MPCCost            cost{.Qy = diag(1.0, 1.0), .Rdu = diag(1e-9, 1e-9)};

        const auto run = [&](const auto& res) {
            REQUIRE(res.success);
            MPC        law{damp::as<T>(res)};
            const auto sampled = discretize(kMotor, kPeriod).sys;
            ColVec<2>  i{};
            double     largest = 0.0;
            for (int k = 0; k < 400; ++k) {
                const double at = 6.283185307179586 * k / 400.0;
                const auto   r = ColVec{14.0 * std::cos(at), 14.0 * std::sin(at)}; // round the circle, outside it
                const auto   v = damp::as<double>(ColVec<2, T>(law.step(damp::as<T>(r), damp::as<T>(i))));
                CHECK(law.last_qp_status() == QPStatus::Success);
                i = (sampled.A * i) + (sampled.B * v);
                largest = std::fmax(largest, std::sqrt(i.dot(i)));
            }
            return largest;
        };
        const double octagon = run(design::mpc<10, 3>(kMotor, kPeriod, cost, kVoltage, design::TrackedOutputs{}, kCurrent));
        CHECK(octagon <= kMax * (1.0 + (std::is_same_v<T, float> ? 1e-5 : 1e-9)));
        CHECK(octagon > 0.99 * kMax); // and as far as its corners
        const design::OutputLimits box{.outputs = {0, 1}, .lower = {-kMax, -kMax}, .upper = {kMax, kMax}, .softness = {.lower = {0.0, 0.0}, .upper = {0.0, 0.0}}};
        const double               square = run(design::mpc<10, 3>(kMotor, kPeriod, cost, kVoltage, design::TrackedOutputs{}, box));
        CHECK(square > 1.3 * kMax);
    }

    TEST_CASE_TEMPLATE("two actuators share a budget, and one lowered at run time is reached as fast as the rate allows", T, double, float) {
        static constexpr auto kRes = design::mpc<10, 3>(
            kTanks, kTs, design::MPCCost{.Qy = {}, .Rdu = diag(0.1, 0.1)}, design::TrackedOutputs{}, design::ActuatorLimits{.lower = {0.0, 0.0}, .upper = {4.0, 4.0}},
            design::ActuatorRateLimits{.lower = {-2.0, -2.0}, .upper = {2.0, 2.0}}, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .lower = {0.0}, .upper = {5.0}}
        );
        static_assert(kRes.success);
        Law<kRes, T> law;
        const T      slip = T{64} * eps<T>();
        const auto   sampled = discretize(kTanks, kTs).sys;
        ColVec<2>    x{};
        ColVec<2, T> before{};
        double       largest = 0.0;
        const auto   tick = [&] {
            const ColVec<2, T> u = law.step({T{3}, T{2}}, damp::as<T>(x));
            CHECK(damp::abs(u(0) - before(0)) <= static_cast<T>(0.2) + slip);
            CHECK(damp::abs(u(1) - before(1)) <= static_cast<T>(0.2) + slip);
            x = (sampled.A * x) + (sampled.B * damp::as<double>(u));
            before = u;
            return u(0) + u(1);
        };
        for (int k = 0; k < 40; ++k) {
            const T total = tick();
            CHECK(law.last_qp_status() == QPStatus::Success);
            CHECK(total <= T{5} + slip);
            largest = std::fmax(largest, static_cast<double>(total));
        }
        CHECK(largest > 4.999); // the budget binds

        auto lim = law.coupled_limits();
        lim.upper[0] = T{2};
        REQUIRE(law.set_limits(lim));
        CHECK(law.coupled_limits().upper[0] == T{2});
        for (int k = 0; k < 7; ++k) {
            const T total = tick(); // 3 over, 0.4 a tick from both: no plan meets it for 7 ticks
            CHECK(law.last_qp_status() == QPStatus::Infeasible);
            CHECK(total == doctest::Approx(5.0 - (0.4 * (k + 1))).epsilon(1e-4));
        }
        for (int k = 0; k < 20; ++k) {
            CHECK(tick() <= T{2} + slip);
            CHECK(law.last_qp_status() == QPStatus::Success);
        }

        // an end that starts unbounded, and what set_limits refuses
        lim.upper[0] = damp::numeric_limits<T>::max();
        REQUIRE(law.set_limits(lim));
        for (int k = 0; k < 30; ++k) {
            tick();
        }
        CHECK(before(0) + before(1) > T{6});
        auto bad = lim;
        bad.lower[0] = T{3};
        bad.upper[0] = T{2};
        CHECK(!law.set_limits(bad));
        bad.lower[0] = runtime_nan<T>();
        CHECK(!law.set_limits(bad));
        CHECK(law.coupled_limits().upper[0] == lim.upper[0]);
        CHECK(law.coupled_limits().lower[0] == T{0});
    }

    TEST_CASE_TEMPLATE("a tick without a plan moves the input held onto an octagon that shrank around it", T, double, float) {
        const auto res = design::mpc<10, 3>(
            kTanks, kTs, design::MPCCost{.Qy = {}, .Rdu = diag(0.1, 0.1)}, design::TrackedOutputs{}, design::QPIterations{1}, kUnitCircle
        );
        REQUIRE(res.success);
        for (const double angle : {0.1, 0.39, 0.8, 2.4, 4.0, 5.9}) {
            MPC                law{damp::as<T>(res)};
            const ColVec<2, T> u{static_cast<T>(3.0 * std::cos(angle)), static_cast<T>(3.0 * std::sin(angle))};
            law.back_calculate(u);
            law.update(ColVec<2, T>{});
            const ColVec<2, T> out = law.control({T{5}, T{5}});
            CHECK(law.last_qp_status() == QPStatus::MaxIterations); // one change of the active set, not enough
            CHECK(std::sqrt(static_cast<double>(out.dot(out))) < 1.02);
            CHECK(static_cast<double>(out.dot(u)) > 2.4); // and toward the input it held: 3 A at the octagon's edge, or a little less
        }
        // inside it, the input is held
        MPC law{damp::as<T>(res)};
        law.back_calculate(ColVec<2, T>{static_cast<T>(0.5), static_cast<T>(-0.25)});
        law.update(ColVec<2, T>{});
        const ColVec<2, T> out = law.control({T{500}, T{500}});
        CHECK(law.last_qp_status() == QPStatus::MaxIterations);
        CHECK(out == ColVec<2, T>{static_cast<T>(0.5), static_cast<T>(-0.25)});
    }

    TEST_CASE_TEMPLATE("a hard row on an output without a plan holds the input, as a hard OutputLimits does", T, double, float) {
        const auto a_res = design::mpc<8, 3>(
            kPlant, kCost, kSlack, kBox, design::TrackedOutputs{}, design::CoupledLimits{.Ey = Matrix{{1.0, 0.0}}, .upper = {0.1}, .softness = {.lower = {0.0}, .upper = {0.0}}}
        );
        const auto b_res = design::mpc<8, 3>(
            kPlant, kCost, kSlack, kBox, design::TrackedOutputs{}, design::OutputLimits{.outputs = {0}, .upper = {0.1}, .softness = {.lower = {0.0}, .upper = {0.0}}}
        );
        REQUIRE(a_res.success);
        REQUIRE(b_res.success);
        MPC             a{damp::as<T>(a_res)};
        MPC             b{damp::as<T>(b_res)};
        const ColVec<2> u{0.25, -0.5};
        CHECK(command_at<T>(a, ColVec{3.0, 0.0}, u, ColVec{0.0, 0.0}) == u);
        CHECK(command_at<T>(b, ColVec{3.0, 0.0}, u, ColVec{0.0, 0.0}) == u);
        CHECK(a.last_qp_status() == QPStatus::Infeasible);
        CHECK(b.last_qp_status() == QPStatus::Infeasible);
        CHECK(command_at<T>(a, ColVec{static_cast<double>(runtime_nan<T>()), 0.0}, u, ColVec{0.0, 0.0}) == u); // and on data that is not finite
        CHECK(a.last_qp_status() == QPStatus::NonFinite);
    }

    TEST_CASE_TEMPLATE("integer inputs under a shared count: two relays and a valve, never past it", T, double, float) {
        // two relays of 0 to 3 stages and a valve: at most 4.3 kW, 1 kW a stage
        constexpr StateSpace kHeat{.A = Matrix{{-0.1}}, .B = Matrix{{1.0, 1.0, 1.0}}, .C = Matrix{{1.0}}};
        const auto           res = design::mpc<5, 2>(
            kHeat, 1.0, kHeatCost, design::ActuatorLimits{.lower = {0.0, 0.0, 0.0}, .upper = {1.0, 3.0, 3.0}}, design::IntegerInputs{1, 2}, design::TrackedOutputs{},
            design::CoupledLimits{.Eu = Matrix{{0.0, 1.0, 1.0}, {1.0, 1.0, 1.0}}, .lower = {0.0, 0.0}, .upper = {4.0, 4.3}}
        );
        REQUIRE(res.success);
        MPC    law{damp::as<T>(res)};
        double temp = 0.0;
        double most = 0.0;
        double largest = 0.0;
        for (int k = 0; k < 60; ++k) {
            const ColVec<3, T> u = law.step(static_cast<T>(60.0), static_cast<T>(temp));
            CHECK(law.last_qp_status() == QPStatus::Success);
            CHECK(u(1) == std::round(u(1)));
            CHECK(u(2) == std::round(u(2)));
            CHECK(u(1) + u(2) <= T{4});
            const double total = static_cast<double>(u(0) + u(1) + u(2));
            most = std::fmax(most, static_cast<double>(u(1) + u(2)));
            largest = std::fmax(largest, total);
            temp = (0.9 * temp) + (0.95 * total);
        }
        CHECK(most == 4.0); // the count reached exactly
        CHECK(largest == doctest::Approx(4.3).epsilon(1e-5));

        // a count lowered below the stages on, no plan at a rate of one stage a tick: whole stages off
        const auto slow = design::mpc<5, 2>(
            kHeat, 1.0, kHeatCost, design::ActuatorLimits{.lower = {0.0, 0.0, 0.0}, .upper = {1.0, 3.0, 3.0}}, design::IntegerInputs{1, 2}, design::TrackedOutputs{},
            design::ActuatorRateLimits{.lower = {-1.0, -1.0, -1.0}, .upper = {1.0, 1.0, 1.0}}, design::CoupledLimits{.Eu = Matrix{{0.0, 1.0, 1.0}}, .upper = {1.0}}
        );
        REQUIRE(slow.success);
        MPC staged{damp::as<T>(slow)};
        staged.back_calculate(ColVec<3, T>{T{0}, T{3}, T{3}});
        staged.update(T{0});
        CHECK(staged.control(T{60}) == ColVec<3, T>{T{0}, T{2}, T{2}});
        CHECK(!(staged.last_qp_status() == QPStatus::Success));
        staged.predict();
        staged.update(T{0});
        CHECK(staged.control(T{60}) == ColVec<3, T>{T{0}, T{1}, T{1}});
        staged.predict();
        staged.update(T{0});
        const ColVec<3, T> met = staged.control(T{60});
        CHECK(met(1) + met(2) <= T{1});
        CHECK(staged.last_qp_status() == QPStatus::Success);
    }

    TEST_CASE("an explicit MPC holds the coupled limits in its regions") {
        const auto res = design::mpc<6, 1>(
            kPlant, kCost, kSlack, kBox, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {0.5, 0.0}}, .Ey = Matrix{{0.0, 0.0}, {0.5, 0.0}}, .lower = {-0.8, -0.5}, .upper = {0.8, 0.5}}
        );
        REQUIRE(res.success);
        const auto ex = design::explicit_mpc<32, 12>(res, design::ExplicitRange{
                                                              .state = Bounds{.lower = ColVec{-1.5, -1.5}, .upper = ColVec{1.5, 1.5}},
                                                              .input = Bounds{.lower = ColVec{-0.8, -0.8}, .upper = ColVec{0.8, 0.8}},
                                                          });
        CAPTURE(static_cast<int>(ex.status));
        REQUIRE(ex.success);
        MPC    online{res};
        MPC    law{ex};
        Spread spread{};
        int    limited = 0;
        for (int i = 0; i < 100; ++i) {
            CAPTURE(i);
            const ColVec<2> x{spread.next(1.5), spread.next(1.5)};
            const ColVec<2> u{spread.next(0.8), spread.next(0.8)};
            const auto      command = [&](auto& ctrl) {
                ctrl.back_calculate(u);
                ctrl.update(x);
                return ctrl.control();
            };
            const ColVec<2> a = command(online);
            const ColVec<2> b = command(law);
            limited += (std::fabs(a(0) + a(1)) > 0.799 || online.last_slack() > 1e-6) ? 1 : 0;
            CHECK(std::fabs(a(0) - b(0)) < 1e-6);
            CHECK(std::fabs(a(1) - b(1)) < 1e-6);
            CHECK(std::fabs(law.last_slack() - online.last_slack()) < 1e-6);
        }
        CHECK(limited > 10);
    }

    TEST_CASE("another solver, and the Law, ::Tunable, and ::Dense of one design, hold the same limits") {
        static constexpr auto kRes = design::mpc<8, 3>(
            kPlant, kCost, kSlack, design::TrackedOutputs{}, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {0.0, 0.0}}, .Ey = Matrix{{0.0, 0.0}, {1.0, -1.0}}, .lower = {-0.6, -0.3}, .upper = {0.6, 0.3}}
        );
        static_assert(kRes.success);
        Law<kRes, double>          law; // without its u rows: no ActuatorLimits
        Law<kRes, double>::Tunable tunable;
        Law<kRes, double>::Dense   dense{kRes};
        MPC                        cold{kRes, ActiveSetSolver{}}; // on both sides of each row, starting afresh
        check_same_commands(law, dense, 1e-9);
        check_same_commands(tunable, dense, 1e-9);
        check_same_commands(cold, dense, 1e-8);
    }

    TEST_CASE("the design's sizes come from the braces, its ends are the law's limits, and left out it takes no room") {
        constexpr design::CoupledLimits kThree{.Eu = Matrix{{1.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}}, .upper = {1.0, 2.0, 3.0}};
        static_assert(decltype(kThree)::listed == 3);
        constexpr design::CoupledLimits kSingle{.Eu = 2.0, .upper = {1.0}}; // a number: one limit on one input
        static_assert(decltype(kSingle)::listed == 1);
        constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
        constexpr auto       kOne = design::mpc<6, 2>(kLag, kTs, design::MPCCost{}, kSingle);
        static_assert(kOne.success && kOne.mpc.coupling.Eu(0, 0) == 2.0);

        constexpr auto kRes = design::mpc<6, 2>(kTanks, kTs, kCost, kSlack, kThree);
        static_assert(kRes.success);
        static_assert(kRes.limits.coupled.upper == ColVec{1.0, 2.0, 3.0});
        static_assert(kRes.limits.coupled.lower(0) == -damp::numeric_limits<double>::max());
        constexpr auto kFloat = damp::as<float>(kRes);
        static_assert(kFloat.limits.coupled.lower(0) == -damp::numeric_limits<float>::max());

        constexpr auto kPlain = design::mpc<6, 2>(kTanks, kTs, kCost);
        static_assert(std::is_empty_v<decltype(kPlain.mpc.coupling)> && std::is_empty_v<decltype(kPlain.limits.coupled)>);
        static_assert(sizeof(detail::MPCLimits<MpcShape{.nu = 1}, float>) == sizeof(Bounds<1, float>) + (4 * sizeof(Bounds<0, float>)));
    }

    TEST_CASE("the design refuses a row that reads nothing, data that is not finite, and an end or a softness out of its domain") {
        const auto status = [](const auto& limits) { return design::mpc<6, 2>(kTanks, kTs, kCost, kSlack, limits).status; };
        using design::DesignStatus;
        const double nan = runtime_nan<double>();
        CHECK(status(design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {1.0}}) == DesignStatus::ok);
        CHECK(status(design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}}) == DesignStatus::ok); // unbounded, for set_limits
        CHECK(status(design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {0.0, 0.0}}, .upper = {1.0, 1.0}}) == DesignStatus::invalid_parameter);
        CHECK(status(design::CoupledLimits{.Eu = Matrix{{1.0, nan}}, .upper = {1.0}}) == DesignStatus::invalid_parameter);
        CHECK(status(design::CoupledLimits{.Ey = Matrix{{1.0, nan}}, .upper = {1.0}}) == DesignStatus::invalid_parameter);
        CHECK(status(design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {nan}}) == DesignStatus::invalid_parameter);
        CHECK(status(design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .lower = {2.0}, .upper = {1.0}}) == DesignStatus::invalid_parameter);
        CHECK(status(design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {1.0}, .softness = {.upper = {-1.0}}}) == DesignStatus::bad_weights);
        CHECK(status(design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {1.0}, .softness = {.upper = {nan}}}) == DesignStatus::bad_weights);

        // an output with feedthrough, not weighed, that a row reads
        constexpr StateSpace through{.A = Matrix{{0.9}}, .B = Matrix{{0.1}}, .C = Matrix{{1.0}, {1.0}}, .D = Matrix{{0.0}, {0.5}}, .Ts = kTs};
        const auto           cost = design::MPCCost{.Qy = diag(1.0, 0.0)};
        CHECK(design::mpc<6, 2>(through, cost, design::CoupledLimits{.Ey = Matrix{{1.0, 0.0}}, .upper = {1.0}}).status == DesignStatus::ok);
        CHECK(design::mpc<6, 2>(through, cost, design::CoupledLimits{.Ey = Matrix{{0.0, 1.0}}, .upper = {1.0}}).status == DesignStatus::bad_weights);
    }

    TEST_CASE_TEMPLATE("a hard row of inputs alone that no input inside their limits meets is refused, by the design and by set_limits", T, double, float) {
        using design::DesignStatus;
        constexpr design::OperatingPoint point{.x = {0.0, 0.0}, .u = {0.25, 0.5}, .y = {0.0, 0.0}};
        constexpr double                 wide = damp::numeric_limits<double>::max();

        const auto plant = damp::as<T>(kPlant);
        const auto status = [&](const auto& box, const auto& limits) { return design::mpc<6, 2>(plant, kCost, kSlack, box, limits, design::TrackedOutputs{}).status; };
        const auto about = [&](const auto& limits) { return design::mpc<6, 2>(plant, kCost, kSlack, kBox, limits, design::TrackedOutputs{}, point); };
        const auto sum_above = [](double lower) { return design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .lower = {lower}}; };

        // u₀ + u₁ ≥ 5 with each input within ±1 (#717): every tick's QP would be infeasible
        CHECK(status(kBox, sum_above(5.0)) == DesignStatus::invalid_parameter);
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{0.5, -1.0}}, .upper = {-1.75}}) == DesignStatus::invalid_parameter);
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{0.5, -1.0}}, .upper = {-1.5}}) == DesignStatus::ok); // met at the corner (−1, 1) alone
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{0.1, 0.7}}, .lower = {0.8}}) == DesignStatus::ok);   // to the rounding of the sum, 0.7999999999999999 in double

        // what the box does not settle: a soft end, a row with an output, and an input with no limit on the side the row needs
        const design::Softness<1> hard{.lower = ColVec{0.0}, .upper = ColVec{0.0}};
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .lower = {5.0}, .softness = {.lower = {1.0}, .upper = {1.0}}}) == DesignStatus::ok);
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .Ey = Matrix{{1.0, 0.0}}, .lower = {5.0}, .softness = hard}) == DesignStatus::ok);
        CHECK(status(design::ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {1.0, wide}}, sum_above(5.0)) == DesignStatus::ok);
        CHECK(status(design::ActuatorLimits{.lower = {-1.0, -wide}, .upper = {1.0, 1.0}}, sum_above(5.0)) == DesignStatus::invalid_parameter);

        // about a point the limits are absolute, and the QP's less the point: met at u = (1, 1) alone
        CHECK(about(sum_above(2.0)).status == DesignStatus::ok);
        CHECK(about(sum_above(2.5)).status == DesignStatus::invalid_parameter);

        // set_limits refuses the same, a lowered box or a raised end, and keeps the limits in force
        const auto res = design::mpc<6, 2>(plant, kCost, kSlack, kBox, sum_above(1.0), design::TrackedOutputs{});
        const auto at_point = about(sum_above(1.0));
        REQUIRE(res.success);
        REQUIRE(at_point.success);
        const auto refuses = [](auto law) {
            auto row = law.coupled_limits();
            row.lower[0] = T{5};
            CHECK(!law.set_limits(row));
            auto box = law.actuator_limits();
            box.upper[0] = static_cast<T>(0.25);
            box.upper[1] = static_cast<T>(0.5);
            CHECK(!law.set_limits(box));
            CHECK((law.actuator_limits().upper[0] == T{1} && law.actuator_limits().upper[1] == T{1}));
            CHECK(law.coupled_limits().lower[0] == T{1});
            box.upper[0] = T{0.5};
            CHECK(law.set_limits(box)); // met at u = (0.5, 0.5) alone
            CHECK((law.actuator_limits().upper[0] == T{0.5} && law.actuator_limits().upper[1] == T{0.5}));
        };
        refuses(MPC{res});
        refuses(MPC{at_point});
    }

    TEST_CASE_TEMPLATE("hard rows of inputs alone that each meet the box and not together are refused by the design", T, double, float) {
        using design::DesignStatus;
        constexpr double wide = damp::numeric_limits<double>::max();
        const auto       plant = damp::as<T>(kPlant);
        const auto       status = [&](const auto&... opts) { return design::mpc<6, 2>(plant, kCost, kSlack, design::TrackedOutputs{}, opts...).status; };

        // u₀ + u₁ ≥ 1.5 beside u₀ + u₁ ≤ 1 (#732), with the box or without one
        const design::CoupledLimits conflict{.Eu = Matrix{{1.0, 1.0}, {1.0, 1.0}}, .lower = {1.5, -wide}, .upper = {wide, 1.0}};
        CHECK(status(kBox, conflict) == DesignStatus::invalid_parameter);
        CHECK(status(conflict) == DesignStatus::invalid_parameter);
        // three rows, two of which always meet: a triangle that closes at 0.4
        const auto triangle = [](double side) {
            return design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {-1.0, 0.0}, {0.0, -1.0}}, .upper = {-side, 0.2, 0.2}};
        };
        CHECK(status(kBox, triangle(0.5)) == DesignStatus::invalid_parameter);
        CHECK(status(kBox, triangle(0.3)) == DesignStatus::ok);
        CHECK(status(kBox, triangle(0.4)) == DesignStatus::ok); // met at (−0.2, −0.2) alone
        // the box is a side too: u₀ + u₁ ≥ 1.5 needs both inputs above 0.5, and u₁ ≤ 0.4 does not meet it there
        const auto cornered = [](double top) { return design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {0.0, 3.0}}, .lower = {1.5, -wide}, .upper = {wide, 3.0 * top}}; };
        CHECK(status(kBox, cornered(0.4)) == DesignStatus::invalid_parameter);
        CHECK(status(kBox, cornered(0.5)) == DesignStatus::ok); // at (1, 0.5) alone
        CHECK(status(cornered(0.4)) == DesignStatus::ok);       // with no box, u₀ goes further
        // two equations cross at a point
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {1.0, -1.0}}, .lower = {0.7, 0.1}, .upper = {0.7, 0.1}}) == DesignStatus::ok);
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {1.0, -1.0}}, .lower = {1.7, 1.1}, .upper = {1.7, 1.1}}) == DesignStatus::invalid_parameter);

        // a soft end gives, and a row with a move is not the inputs' alone
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {1.0, 1.0}}, .lower = {1.5, -wide}, .upper = {wide, 1.0}, .softness = {.lower = {0.0, 0.0}, .upper = {0.0, 1.0}}}) == DesignStatus::ok);
        CHECK(status(kBox, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {1.0, 1.0}}, .Edu = Matrix{{0.0, 0.0}, {0.1, 0.0}}, .lower = {1.5, -wide}, .upper = {wide, 1.0}}) == DesignStatus::ok);

        // about a point the limits are absolute; and inputs far from 0 in units far apart
        const design::OperatingPoint point{.x = {0.0, 0.0}, .u = {0.25, 0.5}, .y = {0.0, 0.0}};
        CHECK(status(kBox, conflict, point) == DesignStatus::invalid_parameter);
        CHECK(status(kBox, triangle(0.3), point) == DesignStatus::ok);
        const design::ActuatorLimits far{.lower = {1000.0, 0.0}, .upper = {1001.0, 0.002}};
        const auto                   sum = [](double lower, double upper) {
            return design::CoupledLimits{.Eu = Matrix{{1.0, 1000.0}, {1.0, -1000.0}}, .lower = {lower, -wide}, .upper = {wide, upper}};
        };
        CHECK(status(far, sum(1002.5, 998.4)) == DesignStatus::invalid_parameter); // the two need 1000·u₁ ≥ 2.05
        CHECK(status(far, sum(1002.5, 998.6)) == DesignStatus::ok);                // and here 1.95

        // set_limits tests each row alone, and the tick then says what the QP says
        const auto res = design::mpc<6, 2>(plant, kCost, kSlack, kBox, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {1.0, 1.0}}, .lower = {-1.0, -wide}, .upper = {wide, 1.0}}, design::TrackedOutputs{});
        REQUIRE(res.success);
        MPC  law{res};
        auto lim = law.coupled_limits();
        lim.lower[0] = T{1.5};
        CHECK(law.set_limits(lim));
        static_cast<void>(law.step(ColVec<2, T>{}, ColVec<2, T>{}));
        CHECK(law.last_qp_status() == QPStatus::Infeasible);
    }
}
