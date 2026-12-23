// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_hold_steps.cpp
 * @brief An MPC that holds its planned moves for several periods (design::HoldSteps, #454): its commands
 *        against a dense QP with a move at every period, its QP against the full one's, the holds of a design
 *        without it, the refusals, and the integer inputs and explicit laws it runs beside.
 */

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.1;

/// A lightly damped second-order plant with a DC gain, sampled.
constexpr StateSpace kPlant{
    .A = Matrix{{0.98, 0.095}, {-0.19, 0.9}},
    .B = Matrix{{0.01}, {0.2}},
    .C = Matrix{{1.0, 0.0}},
    .Ts = kTs,
};

/// A double integrator, continuous.
constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};

constexpr size_t                     kNP = 10;
constexpr damp::array<size_t, 4>     kHolds{1, 1, 2, 6};
constexpr design::HoldSteps          kHoldSteps{1, 1, 2, 6};
constexpr design::ActuatorLimits     kInput{.lower = {-1.0}, .upper = {1.0}};
constexpr design::ActuatorRateLimits kRate{.lower = {-6.0}, .upper = {6.0}}; // 0.6 a tick
constexpr design::MPCCost            kMoves{.Qy = 1.0, .Rdu = 0.02, .slack_weight = 100.0};
constexpr design::MPCCost            kPulled{.Qy = 1.0, .Rdu = 0.02, .Ru = 0.05, .slack_weight = 100.0};

/// The move that holds the input at period @p k.
constexpr size_t move_at(size_t k) {
    size_t end = 0;
    for (size_t j = 0; j < kHolds.size(); ++j) {
        end += kHolds[j];
        if (k < end) {
            return j;
        }
    }
    return kHolds.size() - 1;
}

/// Whether the plan makes a move at period @p k.
constexpr bool moves_at(size_t k) {
    return k == 0 || move_at(k) != move_at(k - 1);
}

/**
 * The plan with a move at every one of the kNP periods, those inside a hold constrained to 0, solved as a
 * dense QP on [Δu; ε]. The cost is simulated from its definition, with no part of the law's QP.
 */
struct FullPlan {
    double Qy{1.0};
    double Rdu{0.0};
    double Ru{0.0};
    double slack{100.0};
    double y_max{0.35};

    static constexpr size_t NV = kNP + 1;

    damp::array<double, kNP> y_ref{};    ///< The reference at each period
    damp::array<double, kNP> u_target{}; ///< Ru's at each period

    /** @brief The cost of the moves and the slack @p z from @p x, the input held at @p u before them. */
    [[nodiscard]] double cost(ColVec<2> x, double u, const ColVec<NV>& z) const {
        double J = slack * z(kNP) * z(kNP);
        for (size_t k = 0; k < kNP; ++k) {
            u += z(k);
            x = (kPlant.A * x) + (kPlant.B * ColVec{u});
            const double e = x(0) - y_ref[k];
            const double du = u - u_target[k];
            J += (Qy * e * e) + (Rdu * z(k) * z(k)) + (Ru * du * du);
        }
        return J;
    }

    /** @brief The first input of the plan from @p x and the input @p u before it. */
    [[nodiscard]] double command(const ColVec<2>& x, double u) const {
        const auto unit = [](size_t i) {
            ColVec<NV> e{};
            e(i) = 1.0;
            return e;
        };
        const double   J0 = cost(x, u, ColVec<NV>{});
        Matrix<NV, NV> H{};
        ColVec<NV>     f{};
        for (size_t i = 0; i < NV; ++i) {
            const double Ji = cost(x, u, unit(i));
            for (size_t j = 0; j < NV; ++j) {
                H(i, j) = cost(x, u, unit(i) + unit(j)) - Ji - cost(x, u, unit(j)) + J0;
            }
            f(i) = Ji - J0 - (0.5 * H(i, i));
        }
        // u and Δu at every period, y ≤ y_max + ε at every period, ε ≥ 0
        constexpr size_t NI = (5 * kNP) + 1;
        Matrix<NI, NV>   A{};
        ColVec<NI>       b{};
        const auto       y_free = outputs(x, u, ColVec<NV>{});
        for (size_t k = 0; k < kNP; ++k) {
            for (size_t j = 0; j <= k; ++j) {
                A(k, j) = 1.0;
                A(kNP + k, j) = -1.0;
            }
            b(k) = 1.0 - u;
            b(kNP + k) = 1.0 + u;
            A((2 * kNP) + k, k) = 1.0;
            A((3 * kNP) + k, k) = -1.0;
            b((2 * kNP) + k) = 0.6;
            b((3 * kNP) + k) = 0.6;
            for (size_t j = 0; j < kNP; ++j) {
                A((4 * kNP) + k, j) = outputs(ColVec<2>{}, 0.0, unit(j))(k);
            }
            A((4 * kNP) + k, kNP) = -1.0;
            b((4 * kNP) + k) = y_max - y_free(k);
        }
        A(NI - 1, kNP) = -1.0;
        Matrix<kNP - kHolds.size(), NV> held{};
        size_t                          row = 0;
        for (size_t k = 0; k < kNP; ++k) {
            if (!moves_at(k)) {
                held(row++, k) = 1.0;
            }
        }
        const auto plan = design::solve_qp(H, f, A, b, held, ColVec<kNP - kHolds.size()>{});
        REQUIRE(plan.success);
        return u + plan.x(0);
    }

private:
    [[nodiscard]] static ColVec<kNP> outputs(ColVec<2> x, double u, const ColVec<NV>& z) {
        ColVec<kNP> y{};
        for (size_t k = 0; k < kNP; ++k) {
            u += z(k);
            x = (kPlant.A * x) + (kPlant.B * ColVec{u});
            y(k) = x(0);
        }
        return y;
    }
};

/// The input that holds y = 1 on kPlant.
double input_per_output() {
    const auto x = mat::solve(Matrix<2, 2>::identity() - kPlant.A, kPlant.B);
    REQUIRE(x);
    return 1.0 / (*x)(0, 0);
}

/// A spread of states, inputs, and references, the same on every run.
struct Spread {
    unsigned state{1u};

    double next(double size) {
        state = (state * 1103515245u) + 12345u;
        return size * ((static_cast<double>((state >> 16) & 0x7fffu) / 16383.5) - 1.0);
    }
};

/// How the holds of @p steps collect the moves (or the input targets) of a plan with one at every period.
template<size_t FULL, size_t NC, size_t NU, bool Every>
Matrix<FULL * NU, NC * NU> spread_of(const damp::array<size_t, NC>& steps) {
    Matrix<FULL * NU, NC * NU> M{};
    size_t                     from = 0;
    for (size_t j = 0; j < NC; ++j) {
        for (size_t k = from; k < from + (Every ? steps[j] : 1) && k < FULL; ++k) {
            for (size_t i = 0; i < NU; ++i) {
                M((k * NU) + i, (j * NU) + i) = 1.0;
            }
        }
        from += steps[j];
    }
    return M;
}

} // namespace

TEST_SUITE("MPC with held moves") {
    TEST_CASE_TEMPLATE("the command is that of a move at every period, those inside a hold at 0", T, float, double) {
        const double tol = std::is_same_v<T, float> ? 2e-4 : 1e-8;
        const double Nu = input_per_output();

        const auto res = design::mpc<kNP, 4>(
            kPlant, kMoves, kHoldSteps, kInput, kRate, design::TrackedOutputs{},
            design::OutputLimits{.outputs = {0}, .upper = {0.35}}, design::TerminalCost{}
        );
        REQUIRE(res.success);
        MPC      law{damp::as<T>(res)};
        FullPlan full{.Rdu = 0.02};

        // Ru too, on the target's input at each period of a Preview, or on an input target for each move
        const auto pulled_res = design::mpc<kNP, 4>(
            kPlant, kPulled, kHoldSteps, kInput, kRate, design::TrackedOutputs{},
            design::OutputLimits{.outputs = {0}, .upper = {0.35}}, design::TerminalCost{}
        );
        REQUIRE(pulled_res.success);
        MPC      pulled{damp::as<T>(pulled_res)};
        MPC      targeted{damp::as<T>(pulled_res)};
        FullPlan full_pulled{.Rdu = 0.02, .Ru = 0.05};
        FullPlan full_targeted{.Rdu = 0.02, .Ru = 0.05};

        Spread spread{};
        size_t limited = 0;
        size_t softened = 0;
        for (int i = 0; i < 60; ++i) {
            CAPTURE(i);
            const ColVec<2> x{spread.next(0.5), spread.next(1.0)};
            const double    u = spread.next(1.0);
            const double    r = spread.next(0.5);

            full.y_ref.fill(r);
            const auto held = [&](auto& ctrl, const auto& ref) {
                ctrl.back_calculate(ColVec<1, T>{static_cast<T>(u)});
                ctrl.update(damp::as<T>(x));
                const auto out = static_cast<double>(ctrl.control(ref));
                CHECK(ctrl.last_qp_status() == QPStatus::Success);
                return out;
            };
            const double command = held(law, static_cast<T>(r));
            CHECK(command == doctest::Approx(full.command(x, u)).epsilon(tol));
            limited += (damp::abs(command - u) > 0.599 || damp::abs(command) > 0.999) ? 1U : 0U;
            softened += law.last_slack() > static_cast<T>(1e-3) ? 1U : 0U;

            typename decltype(pulled)::Preview      ahead{};
            typename decltype(pulled)::InputPreview targets{};
            for (size_t k = 0; k < kNP; ++k) {
                const double rk = r + spread.next(0.3); // it changes inside the holds too
                ahead[k] = ColVec<1, T>{static_cast<T>(rk)};
                full_pulled.y_ref[k] = rk;
                full_pulled.u_target[k] = Nu * rk;
            }
            CHECK(held(pulled, ahead) == doctest::Approx(full_pulled.command(x, u)).epsilon(tol));

            damp::array<double, 4> target{};
            for (size_t j = 0; j < 4; ++j) {
                target[j] = spread.next(1.0);
                targets[j] = ColVec<1, T>{static_cast<T>(target[j])};
            }
            for (size_t k = 0; k < kNP; ++k) {
                full_targeted.y_ref[k] = r;
                full_targeted.u_target[k] = target[move_at(k)];
            }
            REQUIRE(targeted.set_input_target(targets));
            CHECK(held(targeted, static_cast<T>(r)) == doctest::Approx(full_targeted.command(x, u)).epsilon(tol));
        }
        CHECK(limited > 10); // the limits are met, and the soft one gives
        CHECK(limited < 50);
        CHECK(softened > 5);
    }

    TEST_CASE("the QP is the one of a move at every period, its moves inside a hold left out") {
        // two inputs, a delay of a period and a half, the DARE cost, and a limited state
        constexpr StateSpace             plant{.A = Matrix{{0.0, 1.0}, {-2.0, -0.4}}, .B = Matrix{{0.0, 0.3}, {1.0, 0.1}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
        constexpr design::InputDelay<2>  delay{0.15};
        constexpr design::StateLimits    speed{.states = {1}, .lower = {-0.4}, .upper = {0.4}};
        constexpr design::ActuatorLimits box{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}};

        const auto against = [&]<size_t FULL>(damp::integral_constant<size_t, FULL>, const auto& cost, const auto& terminal) {
            const auto held = design::mpc<kNP, 4>(plant, kTs, cost, delay, speed, box, terminal, kHoldSteps);
            const auto full = design::mpc<kNP, FULL>(plant, kTs, cost, delay, speed, box, terminal);
            REQUIRE(held.success);
            REQUIRE(full.success);
            const auto M = spread_of<FULL, 4, 2, false>(kHolds);
            const auto E = spread_of<FULL, 4, 2, true>(kHolds);
            const auto Mt = M.transpose();

            const auto H = mat::block<2 * FULL, 2 * FULL>(full.mpc.H, 0, 0);
            CHECK(within_ulps(Matrix<8, 8>(mat::block<8, 8>(held.mpc.H, 0, 0)), Matrix<8, 8>(Mt * (H * M)), 64.0));
            CHECK(within_ulps(held.mpc.F_x, Matrix<8, 8>(Mt * full.mpc.F_x), 64.0));
            CHECK(within_ulps(held.mpc.F_r, Matrix<8, 20>(Mt * full.mpc.F_r), 64.0));
            CHECK(within_ulps(held.mpc.F_ut, Matrix<8, 8>(Mt * (full.mpc.F_ut * E)), 64.0));

            // the state's rows, after the u rows, at every period of the horizon
            const Matrix<kNP, 8>        rows = mat::block<kNP, 8>(held.mpc.A_con.A, 8, 0);
            const Matrix<kNP, 2 * FULL> full_rows = mat::block<kNP, 2 * FULL>(full.mpc.A_con.A, 2 * FULL, 0);
            CHECK(within_ulps(rows, Matrix<kNP, 8>(full_rows * M), 64.0));
            CHECK(within_ulps(held.mpc.B_map, full.mpc.B_map, 64.0));
        };
        const design::MPCCost plain{.Qy = diag(4.0, 0.5), .Rdu = diag(0.05, 0.1)};
        const design::MPCCost pulled{.Qy = diag(4.0, 0.5), .Rdu = diag(0.05, 0.1), .Ru = Matrix{{0.3, 0.1}, {0.1, 0.2}}};
        against(damp::integral_constant<size_t, kNP>{}, plain, design::DareCost{});
        against(damp::integral_constant<size_t, kNP>{}, plain, design::TerminalCost{});
        against(damp::integral_constant<size_t, kNP>{}, pulled, design::DareCost{});
        against(damp::integral_constant<size_t, 5>{}, pulled, design::DareCost{}); // whose last move, 1 + 1 + 2 periods in, is held to the end as the last hold is
    }

    TEST_CASE("Ru weighs the input at every period of the horizon, the last move's hold included") {
        // no limit, so the command is the minimum of a cost summed by hand: one input over ten periods, or three moves
        // and the last held for eight, with the reference and so Ru's anchor moving inside that hold
        constexpr double      Ru = 0.4;
        constexpr double      Rdu = 0.02;
        const design::MPCCost weights{.Qy = 1.0, .Rdu = Rdu, .Ru = Ru}; // outside the template, where clang deduces its fields
        const auto            check = [&]<size_t NC>(damp::integral_constant<size_t, NC>) {
            const auto res = design::mpc<kNP, NC>(kPlant, weights, design::TrackedOutputs{}, design::TerminalCost{});
            REQUIRE(res.success);
            MPC                             law{res};
            const double                    Nu = res.target.target_y_ref(2, 0);
            const ColVec                    x0{0.3, -0.2};
            const double                    u0 = 0.25;
            typename decltype(law)::Preview ahead{};
            const auto                      cost = [&](const ColVec<NC>& moves) {
                double    J = 0.0;
                double    u = u0;
                ColVec<2> x = x0;
                for (size_t k = 0; k < kNP; ++k) {
                    if (k < NC) {
                        u += moves(k);
                        J += Rdu * moves(k) * moves(k);
                    }
                    x = (kPlant.A * x) + (kPlant.B * ColVec{u});
                    const double e = x(0) - ahead[k](0);
                    const double du = u - (Nu * ahead[k](0));
                    J += (e * e) + (Ru * du * du);
                }
                return J;
            };
            for (const double step : {0.0, 0.1}) { // held, then a ramp
                for (size_t k = 0; k < kNP; ++k) {
                    ahead[k](0) = 0.5 + (step * static_cast<double>(k));
                }
                const auto unit = [](size_t i) {
                    ColVec<NC> e{};
                    e(i) = 1.0;
                    return e;
                };
                Matrix<NC, NC> H{};
                ColVec<NC>     f{};
                const double   J0 = cost(ColVec<NC>{});
                for (size_t i = 0; i < NC; ++i) {
                    for (size_t j = 0; j < NC; ++j) {
                        H(i, j) = cost(unit(i) + unit(j)) - cost(unit(i)) - cost(unit(j)) + J0;
                    }
                    f(i) = cost(unit(i)) - J0 - (0.5 * H(i, i));
                }
                const double expected = u0 - (*mat::solve(H, f))(0, 0);
                law.back_calculate(u0);
                law.update(x0);
                CHECK(damp::abs(law.control(ahead) - expected) < 1e-10);
                if (step == 0.0) {
                    law.back_calculate(u0);
                    CHECK(damp::abs(law.control(0.5) - expected) < 1e-10);
                }
            }
        };
        check(damp::integral_constant<size_t, 1>{});
        check(damp::integral_constant<size_t, 3>{});
        check(damp::integral_constant<size_t, kNP>{});
    }

    TEST_CASE("holds of 1 and the rest are the design without them, bit for bit") {
        constexpr design::MPCCost      cost{.Qy = 4.0, .Rdu = 0.05, .Ru = 0.3};
        constexpr design::OutputLimits top{.outputs = {0}, .upper = {0.8}};
        const auto                     same = [](const auto& a, const auto& b) {
            return a.H == b.H && a.F_x == b.F_x && a.F_r == b.F_r && a.F_ut == b.F_ut && a.A_con.A == b.A_con.A && a.b_bound.upper == b.b_bound.upper && a.b_bound.lower == b.b_bound.lower
                && a.B_map == b.B_map && a.P == b.P && a.success && b.success;
        };
        constexpr auto kHeld = design::mpc<8, 3>(kCart, kTs, cost, kInput, kRate, top, design::TrackedOutputs{}, design::HoldSteps{1, 1, 6});
        constexpr auto kPlain = design::mpc<8, 3>(kCart, kTs, cost, kInput, kRate, top, design::TrackedOutputs{});
        static_assert(same(kHeld.mpc, kPlain.mpc));
        constexpr auto kHeldDiscrete = design::mpc<8, 3>(kPlant, cost, kInput, top, design::TerminalCost{}, design::HoldSteps{1, 1, 6});
        constexpr auto kPlainDiscrete = design::mpc<8, 3>(kPlant, cost, kInput, top, design::TerminalCost{});
        static_assert(same(kHeldDiscrete.mpc, kPlainDiscrete.mpc));

        // left out, the list of the moves takes no room
        static_assert(std::is_empty_v<decltype(kPlain.mpc.move_starts)> && kPlain.shape.nh == 0 && kHeld.shape.nh == 3);
        static_assert(sizeof(kHeld.mpc) > sizeof(kPlain.mpc));

        // an InvariantSet has NC = NP, where each hold is 1
        constexpr design::OutputLimits band{.outputs = {0}, .lower = {-1.0}, .upper = {1.0}};
        const auto                     cart = discretize(kCart, kTs).sys;
        const auto                     set = design::mpc<4, 4>(cart, design::MPCCost{.Rdu = 0.01}, kInput, band, design::TrackedOutputs{}, design::InvariantSet<64>{}, design::HoldSteps{1, 1, 1, 1});
        const auto                     set_plain = design::mpc<4, 4>(cart, design::MPCCost{.Rdu = 0.01}, kInput, band, design::TrackedOutputs{}, design::InvariantSet<64>{});
        REQUIRE(set.success);
        CHECK(set.mpc.n_terminal == set_plain.mpc.n_terminal);
        CHECK(within_ulps(set.mpc.H, set_plain.mpc.H, 64.0));
    }

    TEST_CASE("holds that are not the horizon are refused, constant or at run time") {
        const auto status_of = [](const design::HoldSteps<3>& holds) { return design::mpc<8, 3>(kPlant, design::MPCCost{}, kInput, holds).status; };
        static_assert(!design::mpc<8, 3>(kPlant, design::MPCCost{}, design::HoldSteps{1, 1, 5}).success);

        CHECK(status_of(design::HoldSteps{1, 2, 5}) == design::DesignStatus::ok);
        CHECK(status_of(design::HoldSteps{{3, 3, 2}}) == design::DesignStatus::ok);
        CHECK(status_of(design::HoldSteps{.steps = {6, 1, 1}}) == design::DesignStatus::ok);
        CHECK(status_of(design::HoldSteps{1, 1, 5}) == design::DesignStatus::invalid_parameter);
        CHECK(status_of(design::HoldSteps{1, 1, 7}) == design::DesignStatus::invalid_parameter);
        CHECK(status_of(design::HoldSteps{0, 2, 6}) == design::DesignStatus::invalid_parameter);
        CHECK(status_of(design::HoldSteps{2, 6, 0}) == design::DesignStatus::invalid_parameter);
        constexpr size_t kHuge = damp::numeric_limits<size_t>::max(); // a sum that wraps to 8
        CHECK(status_of(design::HoldSteps<3>{{kHuge, 8, 1}}) == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("over a long horizon that sees a step ahead, four held moves are near forty, and four at the start are not") {
        constexpr size_t kLong = 40;
        const auto       cart = discretize(kCart, kTs).sys;
        const auto       y_ref = [](size_t k) { return ((k / 40) % 2 == 1) ? 1.0 : 0.0; };
        constexpr double kRdu = 0.01;
        const auto       closed_loop = [&](const auto& res) {
            REQUIRE(res.success);
            MPC       law{damp::as<float>(res)};
            ColVec<2> x{};
            double    u_prev = 0.0;
            double    J = 0.0;
            for (size_t k = 0; k < 320; ++k) {
                typename decltype(law)::Preview ahead{};
                for (size_t i = 0; i < kLong; ++i) {
                    ahead[i] = ColVec<1, float>{static_cast<float>(y_ref(k + i + 1))};
                }
                const auto u = static_cast<double>(law.step(ahead, damp::as<float>(x)));
                x = (cart.A * x) + (cart.B * ColVec{u});
                const double e = x(0) - y_ref(k + 1);
                J += (e * e) + (kRdu * (u - u_prev) * (u - u_prev));
                u_prev = u;
            }
            return J;
        };
        constexpr design::MPCCost cost{.Qy = 1.0, .Rdu = kRdu};
        const double              every = closed_loop(design::mpc<kLong, kLong>(cart, cost, kInput, design::TrackedOutputs{}));
        const double              held = closed_loop(design::mpc<kLong, 4>(cart, cost, kInput, design::TrackedOutputs{}, design::HoldSteps{2, 8, 12, 18}));
        const double              start = closed_loop(design::mpc<kLong, 4>(cart, cost, kInput, design::TrackedOutputs{}));
        CAPTURE(every);
        CAPTURE(held);
        CAPTURE(start);
        CHECK(held < 1.15 * every);
        CHECK(start > 1.7 * held);
    }

    TEST_CASE("held moves of an integer input: the best of every integer plan") {
        constexpr StateSpace tank{.A = Matrix{{0.95}}, .B = Matrix{{0.3}}, .C = Matrix{{1.0}}, .Ts = kTs};
        constexpr double     kRdu = 0.05;
        const auto           res = design::mpc<8, 3>(
            tank, design::MPCCost{.Qy = 1.0, .Rdu = kRdu}, design::ActuatorLimits{.lower = {0.0}, .upper = {3.0}}, design::IntegerInputs{0}, design::HoldSteps{1, 2, 5},
            design::TrackedOutputs{}, design::TerminalCost{}
        );
        REQUIRE(res.success);
        MPC        law{damp::as<float>(res)};
        const auto cost = [&](double x, double u, double r, const damp::array<int, 3>& plan) {
            double J = 0.0;
            for (size_t k = 0; k < 8; ++k) {
                const double now = plan[(k < 1) ? 0 : ((k < 3) ? 1 : 2)];
                x = (0.95 * x) + (0.3 * now);
                J += ((x - r) * (x - r)) + (kRdu * (now - u) * (now - u));
                u = now;
            }
            return J;
        };
        double x = 0.0;
        double u = 0.0;
        size_t changes = 0;
        for (int k = 0; k < 80; ++k) {
            CAPTURE(k);
            const double r = (k < 40) ? 9.2 : 4.1;
            double       least = damp::numeric_limits<double>::max();
            double       taken = least; // the least cost of a plan that starts with the law's command
            const auto   command = static_cast<double>(law.step(static_cast<float>(r), ColVec<1, float>{static_cast<float>(x)}));
            for (int p = 0; p < 64; ++p) {
                const damp::array<int, 3> plan{p % 4, (p / 4) % 4, p / 16};
                const double              J = cost(x, u, r, plan);
                least = damp::min(least, J);
                taken = (static_cast<double>(plan[0]) == command) ? damp::min(taken, J) : taken;
            }
            CHECK(taken <= least + 1e-5);
            changes += command != u ? 1 : 0;
            u = command;
            x = (0.95 * x) + (0.3 * u);
        }
        CHECK(changes > 5);
    }

    TEST_CASE("an explicit MPC of held moves is the online law's command") {
        const auto res = design::mpc<20, 2>(kCart, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.01}, kInput, design::HoldSteps{4, 16});
        const auto ex = design::explicit_mpc<32, 16>(res, design::ExplicitRange{.state = Bounds{.lower = ColVec{-2.0, -1.5}, .upper = ColVec{2.0, 1.5}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
        REQUIRE(ex.success);
        CHECK(ex.regions.regions > 3);
        MPC    online{damp::as<float>(res)};
        MPC    table{damp::as<float>(ex)};
        Spread spread{};
        for (int i = 0; i < 100; ++i) {
            CAPTURE(i);
            const ColVec<1, float> u{static_cast<float>(spread.next(1.0))};
            const ColVec<2, float> x{static_cast<float>(spread.next(2.0)), static_cast<float>(spread.next(1.5))};
            online.back_calculate(u);
            table.back_calculate(u);
            online.update(x);
            table.update(x);
            CHECK(table.control() == doctest::Approx(online.control()).epsilon(1e-4));
        }
    }

    TEST_CASE("a constexpr design with holds deploys as every Law, through a filter too") {
        static constexpr auto kRes = design::mpc<12, 3>(
            kCart, kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.01}, kInput, design::HoldSteps{1, 3, 8}, design::TrackedOutputs{}, design::KalmanNoise{.Q = diag(1e-4, 1e-2), .R = 1e-4}
        );
        Law<kRes, float>        law;
        Law<kRes, float>::Dense dense{kRes.as<float>()};
        for (int k = 0; k < 50; ++k) {
            const float y = 0.01f * static_cast<float>(k);
            CHECK(within_ulps(law.step(0.5f, y), dense.step(0.5f, y), 256.0f, 1.0f));
        }
    }
}
