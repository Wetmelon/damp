// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_disturbance_preview.cpp
 * @brief An MPC that takes its measured disturbance over the horizon (design::DisturbancePreview, #454):
 *        its commands against a dense QP on a plan simulated from its definition, with every limit, a
 *        filter, a delay, integers, and a terminal set; a constant preview against the held d; and a load
 *        seen ahead in closed loop.
 */

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/math.hpp"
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

/// A lightly damped second-order plant with a DC gain, sampled, both states its outputs.
constexpr StateSpace kPlant{
    .A = Matrix{{0.98, 0.095}, {-0.19, 0.9}},
    .B = Matrix{{0.01}, {0.2}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
    .Ts = kTs,
};
constexpr Matrix<2, 1>                kBd{{0.02}, {-0.15}};
constexpr design::MeasuredDisturbance kMeasured{.Bd = kBd};
constexpr design::DisturbancePreview  kAhead{};

constexpr size_t                     kNP = 10;
constexpr damp::array<size_t, 4>     kStarts{0, 1, 2, 4}; // the period of each planned move
constexpr design::HoldSteps          kHolds{1, 1, 2, 6};
constexpr design::ActuatorLimits     kInput{.lower = {-1.0}, .upper = {1.0}};
constexpr design::ActuatorRateLimits kRate{.lower = {-6.0}, .upper = {6.0}}; // 0.6 a tick
constexpr design::OutputLimits       kPosition{.outputs = {0}, .lower = {-0.6}, .upper = {0.3}};
constexpr design::StateLimits        kSpeed{.states = {1}, .lower = {-0.5}, .upper = {0.4}};
constexpr design::CoupledLimits      kPower{.Eu = 0.5, .Ey = Matrix{{0.0, 1.0}}, .lower = {-0.7}, .upper = {0.5}};
constexpr design::MPCCost            kCost{.Qy = diag(1.0, 0.2), .Rdu = 0.02, .Ru = 0.05};
constexpr design::SlackWeight        kSlack{100.0};
constexpr design::MPCCost            kMoveCost{.Qy = {}, .Rdu = 0.1};

/// A short horizon as a constant, with the position's limits, and with no limit at all.
inline constexpr auto kLimited = design::mpc<6, 3>(kPlant, kMoveCost, kInput, kPosition, design::TrackedOutputs{0}, kMeasured, kAhead);
inline constexpr auto kFree = design::mpc<6, 3>(kPlant, kMoveCost, design::TrackedOutputs{0}, kMeasured, kAhead);

/// Values the same on every run.
struct Spread {
    unsigned state{1u};

    double next(double size) {
        state = (state * 1103515245u) + 12345u;
        return size * ((static_cast<double>((state >> 16) & 0x7fffu) / 16383.5) - 1.0);
    }
};

/// The minimizer of the quadratic @p cost over @p rows(z) ≤ 0, both read by their values alone.
template<size_t NV, size_t NI, typename Cost, typename Rows>
ColVec<NV> minimizer(const Cost& cost, const Rows& rows) {
    const auto unit = [](size_t i) {
        ColVec<NV> e{};
        e(i) = 1.0;
        return e;
    };
    const double            J0 = cost(ColVec<NV>{});
    damp::array<double, NV> J{};
    for (size_t i = 0; i < NV; ++i) {
        J[i] = cost(unit(i));
    }
    Matrix<NV, NV> H{};
    ColVec<NV>     f{};
    for (size_t i = 0; i < NV; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            H(i, j) = cost(unit(i) + unit(j)) - J[i] - J[j] + J0;
            H(j, i) = H(i, j);
        }
        f(i) = J[i] - J0 - (0.5 * H(i, i));
    }
    if constexpr (NI == 0) {
        static_cast<void>(rows);
        const auto z = mat::cholesky_solve(H, f);
        REQUIRE(z);
        return ColVec<NV>(-*z);
    } else {
        const ColVec<NI> at_zero = rows(ColVec<NV>{});
        Matrix<NI, NV>   A{};
        for (size_t j = 0; j < NV; ++j) {
            const ColVec<NI> column = rows(unit(j)) - at_zero;
            for (size_t i = 0; i < NI; ++i) {
                A(i, j) = column(i);
            }
        }
        const auto plan = design::solve_qp(H, f, A, ColVec<NI>(-at_zero));
        REQUIRE(plan.success);
        return plan.x;
    }
}

/// The steady state [x; u] of kPlant with its first output at @p y_ref under @p d and an input load @p load.
ColVec<3> steady_state(double y_ref, double d, double load) {
    Matrix<3, 3> M{};
    mat::block<2, 2>(M, 0, 0) = kPlant.A - Matrix<2, 2>::identity();
    M(0, 2) = kPlant.B(0, 0);
    M(1, 2) = kPlant.B(1, 0);
    M(2, 0) = 1.0;
    const auto s = mat::solve(M, ColVec{-(kPlant.B(0, 0) * load) - (kBd(0, 0) * d), -(kPlant.B(1, 0) * load) - (kBd(1, 0) * d), y_ref});
    REQUIRE(s);
    return ColVec<3>(*s);
}

/**
 * The plan of an MPC on kPlant with kCost, kHolds, and a TerminalCost, simulated from its definition with y_ref
 * and d given at each period: the moves, then the slack.
 */
struct Plan {
    static constexpr size_t NV = 5;

    ColVec<2>                x{};     ///< The state now
    double                   u{0.0};  ///< The input before the first move
    double                   load{0}; ///< At the input, unmeasured
    damp::array<double, kNP> y_ref{};
    damp::array<double, kNP> d{};

    /** @brief Calls @p visit(k, move, u, x now, x after) at each period of the plan @p z. */
    template<typename Visit>
    void run(const ColVec<NV>& z, const Visit& visit) const {
        ColVec<2> xk = x;
        double    uk = u;
        size_t    j = 0;
        for (size_t k = 0; k < kNP; ++k) {
            double move = 0.0;
            if (j < kStarts.size() && kStarts[j] == k) {
                move = z(j++);
            }
            uk += move;
            const ColVec<2> after = (kPlant.A * xk) + (kPlant.B * ColVec{uk + load}) + (kBd * ColVec{d[k]});
            visit(k, move, uk, xk, after);
            xk = after;
        }
    }

    [[nodiscard]] double cost(const ColVec<NV>& z) const {
        double J = 100.0 * z(4) * z(4);
        run(z, [&](size_t k, double move, double uk, const ColVec<2>&, const ColVec<2>& after) {
            const ColVec<3> t = steady_state(y_ref[k], d[k], load);
            const double    e0 = after(0) - t(0);
            const double    e1 = after(1) - t(1);
            J += (e0 * e0) + (0.2 * e1 * e1) + (0.02 * move * move) + (0.05 * (uk - t(2)) * (uk - t(2)));
        });
        return J;
    }

    static constexpr size_t NI = (8 * kNP) + (2 * (kNP + 1)) + 1;

    /** @brief u, Δu, the position, the speed, and the coupled limit at every sample, each ≤ 0. */
    [[nodiscard]] ColVec<NI> rows(const ColVec<NV>& z) const {
        ColVec<NI> g{};
        size_t     row = 0;
        const auto within = [&](double v, double lower, double upper, double slack) {
            g(row++) = v - upper - slack;
            g(row++) = lower - v - slack;
        };
        run(z, [&](size_t k, double move, double uk, const ColVec<2>& now, const ColVec<2>& after) {
            within(uk, -1.0, 1.0, 0.0);
            within(move, -0.6, 0.6, 0.0);
            within(after(0), -0.6, 0.3, z(4));
            within(after(1), -0.5, 0.4, z(4));
            within((0.5 * uk) + now(1), -0.7, 0.5, z(4));
            if (k == kNP - 1) {
                within((0.5 * uk) + after(1), -0.7, 0.5, z(4));
            }
        });
        g(row++) = -z(4);
        REQUIRE(row == NI);
        return g;
    }

    /** @brief The first input of the plan. */
    [[nodiscard]] double command() const {
        return u + minimizer<NV, NI>([this](const ColVec<NV>& z) { return cost(z); }, [this](const ColVec<NV>& z) { return rows(z); })(0);
    }
};

/// @p values as a law's preview of one signal.
template<typename Preview, size_t N>
Preview ahead_of(const damp::array<double, N>& values) {
    Preview out{};
    using T = std::remove_cvref_t<decltype(out[0](0))>;
    for (size_t k = 0; k < N; ++k) {
        out[k](0) = static_cast<T>(values[k]);
    }
    return out;
}

const auto plan_design = [](const auto&... opts) {
    const auto res = design::mpc<kNP, 4>(kPlant, kCost, kSlack, kHolds, kInput, kRate, kPosition, kSpeed, kPower, design::TerminalCost{}, kMeasured, kAhead, opts...);
    REQUIRE(res.success);
    return res;
};

/// A damped spring in continuous time, for the integrated cost and a delay, and a load that pushes on it.
constexpr StateSpace                 kSpring{.A = Matrix{{0.0, 1.0}, {-4.0, -1.2}}, .B = Matrix{{0.0}, {4.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr Matrix<2, 1>               kPush{{0.0}, {-3.0}};
constexpr StateSpace                 kPushed{.A = kSpring.A, .B = Matrix{{0.0, 0.0}, {4.0, -3.0}}, .C = kSpring.C}; // on [u; d]
constexpr double                     kDelay = 0.15;                                                                 // one period and a half
constexpr design::MPCCost            kLoadCost{.Qy = 1.0, .Rdu = 0.02};
constexpr design::ActuatorRateLimits kSlew{.lower = {-2.0}, .upper = {2.0}};

/**
 * The first input of a plan on kSpring with a move at each of N periods, no limit, and kDelay at the input: its
 * integrated output error and its moves, simulated on 20 steps a period. d stays at its last value.
 */
template<size_t N>
double free_command(const ColVec<2>& x0, double u_before, double u_last, double y_ref, const damp::array<double, 8>& d, double Ru) {
    constexpr size_t kSteps = 20;
    const auto       fine = discretize(kPushed, kTs / static_cast<double>(kSteps));
    REQUIRE(fine);
    const auto cost = [&](const ColVec<N>& z) {
        ColVec<2> x = x0;
        double    older = u_before;
        double    last = u_last;
        double    J = 0.0;
        for (size_t k = 0; k < N; ++k) {
            const double now = last + z(k);
            const double dk = d[damp::min(k, d.size() - 1)];
            const double e_u = now - (y_ref + (0.75 * dk)); // the input that holds y_ref: 4 y = 4 u − 3 d
            J += (0.01 * z(k) * z(k) / kTs) + (Ru * e_u * e_u * kTs);
            for (size_t s = 0; s <= kSteps; ++s) { // Simpson's rule, a kink of the input at an even step
                const double e = x(0) - y_ref;
                const double w = (s == 0 || s == kSteps) ? 1.0 : ((s % 2 == 1) ? 4.0 : 2.0);
                J += e * e * w * kTs / (3.0 * static_cast<double>(kSteps));
                if (s < kSteps) {
                    x = (fine->A * x) + (fine->B * ColVec{(s < kSteps / 2) ? older : last, dk});
                }
            }
            older = last;
            last = now;
        }
        return J;
    };
    return u_last + minimizer<N, 0>(cost, 0)(0);
}

} // namespace

TEST_SUITE("MPC with its measured disturbance ahead") {
    TEST_CASE_TEMPLATE("the command is the simulated plan's, y_ref and d given at each period, within every limit", T, float, double) {
        const double tol = std::is_same_v<T, float> ? 1e-3 : 1e-7;
        const auto   res = plan_design(design::TrackedOutputs{0});
        MPC          law{damp::as<T>(res)};
        using Law = decltype(law);

        Spread spread{};
        size_t limited = 0;
        size_t softened = 0;
        for (int i = 0; i < 80; ++i) {
            CAPTURE(i);
            Plan         plan{.x = {spread.next(0.4), spread.next(0.4)}, .u = spread.next(1.0)};
            const double r = spread.next(0.4);
            const double swing = (i % 2 == 0) ? 0.4 : 1.5;
            for (size_t k = 0; k < kNP; ++k) {
                plan.d[k] = spread.next(swing); // it changes inside the holds too
                plan.y_ref[k] = r;
            }
            const auto d_ahead = ahead_of<typename Law::MeasuredPreview>(plan.d);
            const auto from = [&](const auto& ref) {
                law.back_calculate(static_cast<T>(plan.u));
                law.update(damp::as<T>(plan.x));
                const auto u = static_cast<double>(law.control(ref, d_ahead));
                CHECK(law.last_qp_status() == QPStatus::Success);
                return u;
            };
            const double held = from(static_cast<T>(r));
            CHECK(std::abs(held - plan.command()) < tol);
            limited += (std::abs(held - plan.u) > 0.599 || std::abs(held) > 0.999) ? 1u : 0u;
            softened += (law.last_slack() > static_cast<T>(1e-3)) ? 1u : 0u;

            for (size_t k = 0; k < kNP; ++k) {
                plan.y_ref[k] = r + spread.next(0.3); // both ahead
            }
            CHECK(std::abs(from(ahead_of<typename Law::Preview>(plan.y_ref)) - plan.command()) < tol);
        }
        CHECK(limited > 5);
        CHECK(limited < 60);
        CHECK(softened > 5);
        CHECK(softened < 75);
    }

    TEST_CASE("through a filter with a disturbance model: the plan from its estimate, the measured channel after d̂'s") {
        const auto res = plan_design(design::KalmanNoise{.Q = diag(1e-3, 1e-3), .R = diag(1e-4, 1e-4)}, design::InputDisturbance{.outputs = {0}, .walk = 1e-2});
        MPC        law{res};
        using Law = decltype(law);
        Spread    spread{};
        ColVec<2> x{};
        for (int i = 0; i < 60; ++i) {
            CAPTURE(i);
            Plan plan{};
            for (size_t k = 0; k < kNP; ++k) {
                plan.d[k] = spread.next(0.6);
                plan.y_ref[k] = 0.1;
            }
            law.predict();
            law.update(x);
            plan.x = law.state_estimate();
            plan.load = law.disturbance_estimate();
            plan.u = law.last_command();
            const double u = law.control(0.1, ahead_of<Law::MeasuredPreview>(plan.d));
            CHECK(law.last_qp_status() == QPStatus::Success);
            CHECK(std::abs(u - plan.command()) < 1e-6);
            x = (kPlant.A * x) + (kPlant.B * ColVec{u + 0.2}) + (kBd * ColVec{plan.d[0]}); // d[0] acts over this period: the filter's next predict takes it
        }
        CHECK(std::abs(law.disturbance_estimate() - 0.2) < 1e-6); // so d̂ is the load alone
    }

    TEST_CASE("the DARE terminal cost is about the steady state of the last d and the last y_ref: the plan of a horizon seven times as long") {
        //! With P about the steady state under d_0, the plan would end in a pull toward an input and a
        //! state that the plant leaves: the commands below are then off by up to 0.02.
        for (const double Ru : {0.0, 0.3}) {
            CAPTURE(Ru);
            const design::MPCCost cost{.Qy = 1.0, .Rdu = 0.01, .Ru = Ru};
            const auto            res = design::mpc<8, 8>(
                kSpring, kTs, cost, design::TrackedOutputs{}, design::InputDelay<2>{kDelay}, design::MeasuredDisturbance{.Bd = kPush}, kAhead
            );
            const auto twice = design::mpc<16, 16>(
                kSpring, kTs, cost, design::TrackedOutputs{}, design::InputDelay<2>{kDelay}, design::MeasuredDisturbance{.Bd = kPush}, kAhead
            );
            REQUIRE(res.success);
            REQUIRE(twice.success);
            Spread spread{};
            for (int i = 0; i < 6; ++i) {
                CAPTURE(i);
                const ColVec<2>        x{spread.next(0.5), spread.next(1.0)};
                const double           u_before = spread.next(1.0);
                const double           u_last = spread.next(1.0);
                const double           r = spread.next(0.5);
                damp::array<double, 8> d{};
                double                 level = 0.0;
                for (size_t k = 0; k < d.size(); ++k) {
                    level += spread.next(0.5);
                    d[k] = level;
                }
                const auto from = [&](const auto& design, const auto& d_values) {
                    MPC law{design};
                    law.back_calculate(u_before);
                    law.predict();
                    law.back_calculate(u_last);
                    return law.step(r, ahead_of<typename decltype(law)::MeasuredPreview>(d_values), x);
                };
                damp::array<double, 16> longer{};
                for (size_t k = 0; k < longer.size(); ++k) {
                    longer[k] = d[damp::min(k, d.size() - 1)];
                }
                const double u = from(res, d);
                CHECK(std::abs(u - from(twice, longer)) < 1e-9);
                CHECK(std::abs(u - free_command<56>(x, u_before, u_last, r, d, Ru)) < 2e-5);

                // a preview of y_ref beside it, at r for the last periods or not
                const auto both = [&](const auto& design, const auto& d_values) {
                    MPC law{design};
                    law.back_calculate(u_before);
                    law.predict();
                    law.back_calculate(u_last);
                    typename decltype(law)::Preview y_ref{};
                    for (size_t k = 0; k < y_ref.size(); ++k) {
                        y_ref[k](0) = r + (0.1 * static_cast<double>(damp::min(k, d.size() - 1)));
                    }
                    return law.step(y_ref, ahead_of<typename decltype(law)::MeasuredPreview>(d_values), x);
                };
                CHECK(std::abs(both(res, d) - both(twice, longer)) < 1e-9);
            }
        }
    }

    TEST_CASE("an InvariantSet's rows are about the steady state of the last d") {
        //! The plan simulated here, held in the design's own set and priced with its own P at the end.
        constexpr StateSpace plant{.A = kPlant.A, .B = kPlant.B, .C = Matrix{{1.0, 0.0}}, .Ts = kTs};
        constexpr size_t     N = 2;
        const auto           res = design::mpc<N, N>(
            plant, design::MPCCost{.Qy = 1.0, .Rdu = 0.05}, kInput, design::OutputLimits{.outputs = {0}, .lower = {-0.4}, .upper = {0.4}},
            design::InvariantSet<96>{}, design::TrackedOutputs{}, kMeasured, kAhead
        );
        REQUIRE(res.success);
        const auto& art = res.mpc;
        Spread      spread{};
        int         bound = 0;
        for (int i = 0; i < 200; ++i) {
            CAPTURE(i);
            const ColVec<2>        x{spread.next(0.5), spread.next(0.5)};
            const double           u = spread.next(0.3);
            const double           r = spread.next(0.35);
            damp::array<double, N> d{};
            for (double& dk : d) {
                dk = spread.next(0.6);
            }
            const ColVec<3> t = steady_state(r, d[N - 1], 0.0);
            const auto      run = [&](const ColVec<N + 1>& z, const auto& visit) {
                ColVec<2> xk = x;
                double    uk = u;
                for (size_t k = 0; k < N; ++k) {
                    uk += z(k);
                    xk = (kPlant.A * xk) + (kPlant.B * ColVec{uk}) + (kBd * ColVec{d[k]});
                    visit(k, uk, xk);
                }
                return ColVec<3>{xk(0) - t(0), xk(1) - t(1), (uk - t(2)) / art.scale_u(0)};
            };
            const auto cost = [&](const ColVec<N + 1>& z) {
                double     J = 1e5 * z(N) * z(N);
                const auto end = run(z, [&](size_t k, double, const ColVec<2>& xk) { J += (k + 1 < N) ? (xk(0) - r) * (xk(0) - r) : 0.0; });
                for (size_t k = 0; k < N; ++k) {
                    J += 0.05 * z(k) * z(k);
                }
                return J + end.dot(art.P * end);
            };
            const auto rows = [&](const ColVec<N + 1>& z) {
                ColVec<(4 * N) + 97> g{};
                const auto           end = run(z, [&](size_t k, double uk, const ColVec<2>& xk) {
                    g(4 * k) = uk - 1.0;
                    g((4 * k) + 1) = -1.0 - uk;
                    g((4 * k) + 2) = xk(0) - 0.4 - z(N);
                    g((4 * k) + 3) = -0.4 - xk(0) - z(N);
                });
                const ColVec<96>     in_set = (art.G_terminal * end) + (art.G_terminal_target * ColVec{t(0), t(2)});
                for (size_t row = 0; row < 96; ++row) {
                    g((4 * N) + row) = (row < art.n_terminal) ? in_set(row) - art.h_terminal(row) : -1.0;
                }
                g((4 * N) + 96) = -z(N);
                return g;
            };
            MPC law{res};
            law.back_calculate(u);
            law.update(x);
            const double command = law.control(r, ahead_of<decltype(law)::MeasuredPreview>(d));
            if (law.last_qp_status() != QPStatus::Success) {
                continue; // the set is out of reach in two steps
            }
            const auto z = minimizer<N + 1, (4 * N) + 97>(cost, rows);
            CHECK(std::abs(command - (u + z(0))) < 1e-5);
            const auto g = rows(z);
            for (size_t row = 0; row < art.n_terminal; ++row) {
                if (std::abs(g((4 * N) + row)) < 1e-7) {
                    ++bound;
                    break;
                }
            }
        }
        CHECK(bound >= 5); // and the set does shape the plan
    }

    TEST_CASE("integer inputs: the best of every integer plan") {
        constexpr StateSpace plant{.A = kPlant.A, .B = kPlant.B * 0.3, .C = Matrix{{1.0, 0.0}}, .Ts = kTs};
        const auto           res = design::mpc<6, 3>(
            plant, design::MPCCost{.Qy = 1.0, .Rdu = 1e-4}, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}}, design::IntegerInputs{0},
            design::TerminalCost{}, design::TrackedOutputs{}, kMeasured, kAhead
        );
        REQUIRE(res.success);
        MPC    law{res};
        Spread spread{};
        for (int i = 0; i < 40; ++i) {
            CAPTURE(i);
            const ColVec<2>        x{spread.next(0.3), spread.next(0.3)};
            damp::array<double, 6> d{};
            for (double& dk : d) {
                dk = spread.next(1.0);
            }
            const auto cost = [&](int u0, int u1, int u2) {
                ColVec<2>                    xk = x;
                const damp::array<double, 6> u{double(u0), double(u1), double(u2), double(u2), double(u2), double(u2)};
                double                       J = 1e-4 * (double(u0 * u0) + double((u1 - u0) * (u1 - u0)) + double((u2 - u1) * (u2 - u1)));
                for (size_t k = 0; k < 6; ++k) {
                    xk = (plant.A * xk) + (plant.B * ColVec{u[k]}) + (kBd * ColVec{d[k]});
                    J += (xk(0) - 0.1) * (xk(0) - 0.1);
                }
                return J;
            };
            double best = 1e9;
            int    first = 0;
            for (int a = -2; a <= 2; ++a) {
                for (int b = -2; b <= 2; ++b) {
                    for (int c = -2; c <= 2; ++c) {
                        if (cost(a, b, c) < best) {
                            best = cost(a, b, c);
                            first = a;
                        }
                    }
                }
            }
            law.back_calculate(0.0);
            CHECK(law.step(0.1, ahead_of<decltype(law)::MeasuredPreview>(d), x) == static_cast<double>(first));
        }
    }

    TEST_CASE_TEMPLATE("a constant preview is the held d, on every form of the tick", T, float, double) {
        const auto same = [](const auto& res, auto measured, const auto&... before_d) {
            MPC held{damp::as<T>(res)};
            MPC ahead{damp::as<T>(res)};
            using Law = decltype(held);
            for (int k = 0; k < 30; ++k) {
                CAPTURE(k);
                const ColVec<1, T>            d{static_cast<T>(0.05 * ((k % 7) - 3))};
                typename Law::MeasuredPreview constant{};
                constant.fill(d);
                measured(0) = static_cast<T>(0.02 * (k % 5));
                if (k % 10 == 9) {
                    held.track(static_cast<T>(0.1), before_d..., d, measured);
                    ahead.track(static_cast<T>(0.1), before_d..., constant, measured);
                    CHECK(held.last_command() == ahead.last_command());
                    continue;
                }
                const T u = held.step(before_d..., d, measured);
                const T v = ahead.step(before_d..., constant, measured);
                CHECK(within_ulps(u, v, T{64}, T{1})); // the moves of d are 0: to the rounding of two compiled ticks
                CHECK(within_ulps(held.input_target(), ahead.input_target(), T{64}, T{1}));
                CHECK(held.last_qp_status() == ahead.last_qp_status());
            }
        };
        const auto         r = static_cast<T>(0.1);
        const ColVec<2, T> x_ref{static_cast<T>(0.02), static_cast<T>(0.01)};
        const auto         u_ref = static_cast<T>(0.05);
        const ColVec<2, T> m{T{0}, static_cast<T>(0.1)};
        const auto         tracked = plan_design(design::TrackedOutputs{0});
        same(tracked, m, r);
        same(tracked, m, r, x_ref, u_ref);
        const auto filtered = plan_design(design::KalmanNoise{.Q = diag(1e-3, 1e-3), .R = diag(1e-4, 1e-4)}, design::InputDisturbance{.outputs = {0}, .walk = 1e-2});
        same(filtered, m, r);
        same(filtered, m, r, x_ref, u_ref);
        constexpr StateSpace one_output{.A = kPlant.A, .B = kPlant.B, .C = Matrix{{1.0, 0.0}}, .Ts = kTs};
        const auto           regulator = design::mpc<kNP, 4>(one_output, kMoveCost, kInput, kMeasured, kAhead);
        REQUIRE(regulator.success);
        same(regulator, m);
        same(regulator, m, x_ref, u_ref);
    }

    TEST_CASE("a load seen ahead: the output's peak falls, and the filter learns nothing from the load it was told") {
        const auto truth = discretize(kPushed, kTs);
        REQUIRE(truth);
        const auto load_at = [](size_t k) { return (k < 40) ? 0.0 : 0.8; };
        const auto peak_of = [&]<size_t N, size_t NC>(damp::integral_constant<size_t, N>, damp::integral_constant<size_t, NC>, bool told) {
            const auto res = design::mpc<N, NC>(
                kSpring, kTs, kLoadCost, kInput, kSlew,
                design::KalmanNoise{.Q = diag(1e-4, 1e-2), .R = Matrix{{1e-4}}}, design::InputDisturbance{.walk = 1e-1}, design::MeasuredDisturbance{.Bd = kPush}, kAhead
            );
            REQUIRE(res.success);
            MPC       law{damp::as<float>(res)};
            ColVec<2> x{};
            double    peak = 0.0;
            double    learned = 0.0;
            for (size_t k = 0; k < 120; ++k) {
                typename decltype(law)::MeasuredPreview ahead{};
                for (size_t j = 0; j < ahead.size(); ++j) {
                    ahead[j](0) = static_cast<float>(load_at(k + j));
                }
                const auto  y = static_cast<float>(x(0));
                const float u = told ? law.step(0.0f, ahead, y) : law.step(0.0f, ahead[0], y);
                CHECK(law.last_qp_status() == QPStatus::Success);
                x = (truth->A * x) + (truth->B * ColVec{static_cast<double>(u), load_at(k)});
                peak = std::max(peak, std::abs(x(0)));
                learned = std::max(learned, std::abs(static_cast<double>(law.disturbance_estimate())));
            }
            CHECK(learned < 1e-4);
            CHECK(std::abs(x(0)) < 1e-4);
            CHECK(std::abs(static_cast<double>(law.last_command()) - 0.6) < 1e-3); // the input that holds 0 against the load
            return peak;
        };
        constexpr damp::integral_constant<size_t, 12> every{};
        const double                                  held = peak_of(every, every, false);
        const double                                  told = peak_of(every, every, true);
        CAPTURE(held);
        CAPTURE(told);
        CHECK(told < 0.6 * held);

        //! A plan whose moves end at period 6 of 20 has none left for a load it sees at period 15: it moves
        //! early, to an input between the two, and does worse than the plan that is not told.
        constexpr damp::integral_constant<size_t, 20> far{};
        constexpr damp::integral_constant<size_t, 6>  few{};
        CHECK(peak_of(far, few, true) > peak_of(far, few, false));
    }

    TEST_CASE_TEMPLATE("an entry that is not finite ends the tick NonFinite, wherever it is, and the next tick is whole", T, float, double) {
        const auto checked = []<typename L>(L law, L clean) {
            volatile unsigned long long nan64 = 0x7ff8000000000000ull;
            volatile unsigned           nan32 = 0x7fc00000u;
            const T                     bad = std::is_same_v<T, float> ? static_cast<T>(damp::bit_cast<float>(static_cast<unsigned>(nan32)))
                                                                       : static_cast<T>(damp::bit_cast<double>(static_cast<unsigned long long>(nan64)));
            const ColVec<2, T>          x{static_cast<T>(0.1), T{0}};
            typename L::MeasuredPreview d{};
            const T                     u = law.step(static_cast<T>(0.2), d, x);
            static_cast<void>(clean.step(static_cast<T>(0.2), d, x));
            for (size_t k = 0; k < d.size(); ++k) {
                CAPTURE(k);
                auto spoiled = d;
                spoiled[k](0) = bad;
                CHECK(law.step(static_cast<T>(0.2), spoiled, x) == u); // the input held
                CHECK(law.last_qp_status() == QPStatus::NonFinite);
            }
            CHECK(within_ulps(law.step(static_cast<T>(0.2), d, x), clean.step(static_cast<T>(0.2), d, x), T{64}, T{1}));
            CHECK(law.last_qp_status() == QPStatus::Success);
        };
        checked(Law<kLimited, T>{}, Law<kLimited, T>{});
        checked(Law<kFree, T>{}, Law<kFree, T>{}); // no rows: its first move is a gain on the gradient
    }

    TEST_CASE("a constexpr design deploys as every Law, and a design without the option holds nothing of it") {
        static constexpr auto kRes = design::mpc<6, 3>(kPlant, kMoveCost, kPosition, design::TrackedOutputs{0}, kMeasured, kAhead);
        static constexpr auto kWithout = design::mpc<6, 3>(kPlant, kMoveCost, kPosition, design::TrackedOutputs{0}, kMeasured);
        static_assert(kRes.success && kRes.shape.nmp == 1 && kWithout.shape.nmp == 0);
        static_assert(std::is_empty_v<decltype(kWithout.mpc.preview)>);
        static_assert(sizeof(Law<kRes, float>) == sizeof(Law<kWithout, float>)); // the maps are constants of the type
        static_assert(sizeof(Law<kRes, float>::Tunable) - sizeof(Law<kWithout, float>::Tunable) == sizeof(kRes.as<float>().mpc.preview));

        static constinit Law<kRes, float> law;
        Law<kRes, float>::Dense           dense{kRes.as<float>()};
        Law<kWithout, float>              without;
        ColVec<2, float>                  x{0.1f, -0.1f};
        for (int k = 0; k < 20; ++k) {
            decltype(dense)::MeasuredPreview d{};
            for (size_t j = 0; j < d.size(); ++j) {
                d[j](0) = 0.1f * static_cast<float>((k + static_cast<int>(j)) % 4);
            }
            if (k % 3 == 2) { // a tick on one d is the one of the design without the option
                without.back_calculate(law.last_command());
                const float u = law.step(0.2f, d[0], x);
                CHECK(within_ulps(u, without.step(0.2f, d[0], x), 64.0f, 1.0f));
                static_cast<void>(dense.step(0.2f, d[0], x));
            } else {
                CHECK(within_ulps(law.step(0.2f, d, x), dense.step(0.2f, d, x), 256.0f, 1.0f));
            }
            x(0) = 0.9f * x(0) + 0.02f;
        }
    }
}
