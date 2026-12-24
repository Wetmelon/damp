// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_held_outputs.cpp
 * @brief The outputs an MPC's target holds at r (TrackedOutputs, or a disturbance model's list) apart
 *        from the outputs its QP weighs, every one; Ru measured from the target's input; at most
 *        one held output per input, in every design with a target; and with neither, the
 *        regulator, as an LQR is.
 */

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.1;

/// Two lags in a row, both read: x₁' = −x₁ + u, x₂' = x₁ − x₂; at rest x₂ = x₁ = u. Sampled at kTs.
constexpr auto kLags = discretize(StateSpace<2, 1, 2>{.A = {{-1.0, 0.0}, {1.0, -1.0}}, .B = {{1.0}, {0.0}}, .C = Matrix<2, 2>::identity()}, kTs);

/// The same with noise on both states and both readings, for a filter.
constexpr StateSpace<2, 1, 2, double, 2, 2> kNoisyLags{.A = kLags->A, .B = kLags->B, .C = kLags->C, .Ts = kTs};

/// The lags with an input on each, both read: as many outputs as inputs. Sampled at kTs.
constexpr auto kTwoInputs = discretize(StateSpace<2, 2, 2>{.A = {{-1.0, 0.0}, {1.0, -1.0}}, .B = Matrix<2, 2>::identity(), .C = Matrix<2, 2>::identity()}, kTs);

/// The same with noise on both states and both readings, for a filter.
constexpr StateSpace<2, 2, 2, double, 2, 2> kNoisyTwo{.A = kTwoInputs->A, .B = kTwoInputs->B, .C = kTwoInputs->C, .Ts = kTs};

/// A load on the second lag, per step: x₂ takes kTs·w more each period.
constexpr Matrix<2, 1> kLoadOnX2{{0.0}, {kTs}};

/// Both outputs weighed, the second the more; Ru damps the input.
auto both_weighed(double ru = 0.5) {
    design::MPCCost w{.Qy = diag(1.0, 10.0), .Rdu = 0.1, .Ru = ru};
    return w;
}

/// The plant a step on: the lags under @p u, the load @p w on x₂.
ColVec<2> lags_step(const ColVec<2>& x, double u, double w = 0.0) {
    return (kLags->A * x) + (kLags->B * ColVec<1>{u}) + (kLoadOnX2 * ColVec<1>{w});
}

/// Both readings of the two-input lags weighed, the second the more; a move and an input weight on each input.
auto two_weighed() {
    design::MPCCost w{.Qy = diag(1.0, 10.0), .Rdu = Matrix<2, 2>::identity() * 0.1, .Ru = Matrix<2, 2>::identity() * 0.2};
    return w;
}

/// The two-input lags a step on, the load @p w on x₂.
ColVec<2> two_step(const ColVec<2>& x, const ColVec<2>& u, double w = 0.0) {
    return (kTwoInputs->A * x) + (kTwoInputs->B * u) + (kLoadOnX2 * ColVec<1>{w});
}

/// Whether two maps agree to roundoff: different instantiations of one formula may round apart.
template<size_t R, size_t C>
bool same_map(const Matrix<R, C>& a, const Matrix<R, C>& b) {
    return Matrix<R, C>(a - b).norm() <= 1e-12 * (1.0 + a.norm());
}

/// x_t, u_t of a design's target for @p r under @p d: [x_t; u_t] = N_d·d + N_r·r.
template<typename Target>
ColVec<3> target_point(const Target& t, double r, double d = 0.0) {
    ColVec<3> s{};
    for (size_t i = 0; i < 3; ++i) {
        s(i) = t.target_y_ref(i, 0) * r;
        if constexpr (std::remove_cvref_t<decltype(t.target_d)>::cols() > 0) {
            s(i) += t.target_d(i, 0) * d;
        }
    }
    return s;
}

} // namespace

TEST_SUITE("MPC held outputs") {
    TEST_CASE("an offset-free MPC holds the output its disturbance model lists and weighs both: step(r, y) alone, the other output where the target puts it") {
        //! The load on x₂ moves the steady state: x₂ = r needs x₁ = r − w, so the first output
        //! cannot sit at r. CustomDisturbance{.outputs = {1}} holds the second at r; the QP weighs
        //! both, the first toward the target's x₁, and Ru toward the target's input, by default.
        const design::KalmanNoise noise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
        const auto                art = design::mpc<20, 5>(kNoisyLags, both_weighed(), noise, design::CustomDisturbance{.Bd = kLoadOnX2, .outputs = {1}, .walk = 1e-2});
        REQUIRE(art.success);
        static_assert(decltype(MPC{art})::ND == 1);
        static_assert(std::is_same_v<decltype(MPC{art})::Preview, damp::array<ColVec<1>, 20>>); // r on the one held output

        MPC          law{art};
        ColVec<2>    x{};
        const double r = 1.0;
        const double w = 0.4;
        for (size_t k = 0; k < 600; ++k) {
            x = lags_step(x, law.step(r, kLags->C * x), w);
        }
        const ColVec<3> t = target_point(art.target, r, w);
        CHECK(x(1) == doctest::Approx(r).epsilon(1e-6));                       // held at r, offset-free
        CHECK(x(0) == doctest::Approx(t(0)).epsilon(1e-6));                    // the other where the target puts it
        CHECK(std::abs(x(0) - r) > 0.3);                                       // which is not r
        CHECK(law.disturbance_estimate() == doctest::Approx(w).epsilon(1e-6)); // the load found
        CHECK(law.last_command() == doctest::Approx(t(2)).epsilon(1e-6));      // and the input the target's
        CHECK(law.input_target() == doctest::Approx(t(2)).epsilon(1e-6));      // Ru's anchor, followed
        CHECK(law.last_qp_status() == QPStatus::Success);
    }

    TEST_CASE("Ru measures the input from the target's: no offset by default; set_input_target's leaves one, clear_input_target returns") {
        //! One lag, y = x, gain 2: r = 1 takes u = 0.5. Ru on u − 0 would pull the plant short of r.
        constexpr auto  lag = discretize(StateSpace<1, 1, 1>{.A = {{-1.0}}, .B = {{2.0}}, .C = {{1.0}}}, kTs);
        design::MPCCost w{.Qy = 1.0, .Rdu = 0.1, .Ru = 1.0};
        const auto      art = design::mpc<20, 5>(*lag, w, design::TrackedOutputs{});
        REQUIRE(art.success);
        const double u_t = art.target.target_y_ref(1, 0);
        CHECK(u_t == doctest::Approx(0.5).epsilon(1e-12));

        MPC        law{art};
        MPC        by_hand{art};
        double     x = 0.0;
        double     x_hand = 0.0;
        const auto settle = [&](auto& m, double& state) {
            for (size_t k = 0; k < 400; ++k) {
                state = (lag->A(0, 0) * state) + (lag->B(0, 0) * m.step(1.0, ColVec<1>{state}));
            }
        };
        CHECK(by_hand.set_input_target(u_t)); // the target's input written out: the same law
        for (size_t k = 0; k < 400; ++k) {
            const double u = law.step(1.0, ColVec<1>{x});
            CHECK(u == doctest::Approx(by_hand.step(1.0, ColVec<1>{x_hand})).epsilon(1e-12));
            x = (lag->A(0, 0) * x) + (lag->B(0, 0) * u);
            x_hand = x;
        }
        CHECK(x == doctest::Approx(1.0).epsilon(1e-9)); // no offset
        CHECK(law.input_target() == doctest::Approx(u_t).epsilon(1e-12));

        CHECK(law.set_input_target(0.0)); // an operating point the application prefers: Ru trades it against r
        settle(law, x);
        CHECK(x < 0.95);
        CHECK(law.input_target() == 0.0);

        law.clear_input_target(); // back to the target's input
        settle(law, x);
        CHECK(x == doctest::Approx(1.0).epsilon(1e-9));
        CHECK(law.input_target() == doctest::Approx(u_t).epsilon(1e-12));
    }

    TEST_CASE("the measured-state MPC with TrackedOutputs: r on the listed output, every output weighed") {
        const auto art = design::mpc<20, 5>(*kLags, both_weighed(), design::TrackedOutputs{{1}});
        REQUIRE(art.success);
        static_assert(std::is_same_v<decltype(MPC{art})::Preview, damp::array<ColVec<1>, 20>>);
        //! The target is the LQR's with the same TrackedOutputs: one path, steady_state_target's.
        const auto lqr = design::state_feedback(*kLags, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::TrackedOutputs{{1}});
        REQUIRE(lqr.success);
        CHECK(same_map(art.target.target_y_ref, lqr.target.target_y_ref));
        CHECK(art.target.target_y_ref(1, 0) == doctest::Approx(1.0).epsilon(1e-12));

        MPC       law{art};
        ColVec<2> x{};
        for (size_t k = 0; k < 400; ++k) {
            x = lags_step(x, law.step(0.7, x));
        }
        CHECK(x(1) == doctest::Approx(0.7).epsilon(1e-9));
        CHECK(x(0) == doctest::Approx(0.7).epsilon(1e-9)); // the target's x₁: at rest both lags agree

        SUBCASE("under a measured disturbance, the target under it") {
            const auto md = design::mpc<20, 5>(*kLags, both_weighed(), design::MeasuredDisturbance{kLoadOnX2}, design::TrackedOutputs{{1}});
            REQUIRE(md.success);
            const auto same = design::detail::steady_state_target(*kLags, design::TrackedOutputs{{1}}, design::MeasuredDisturbance{kLoadOnX2});
            CHECK(same_map(md.target.target_d, same.target_d));
            CHECK(same_map(md.target.target_y_ref, same.target_y_ref));
            MPC          ml{md};
            ColVec<2>    z{};
            const double w = 0.4;
            for (size_t k = 0; k < 400; ++k) {
                z = lags_step(z, ml.step(0.7, ColVec<1>{w}, z), w);
            }
            const ColVec<3> t = target_point(md.target, 0.7, w);
            CHECK(z(1) == doctest::Approx(0.7).epsilon(1e-9));
            CHECK(z(0) == doctest::Approx(t(0)).epsilon(1e-9));
            CHECK(ml.last_command() == doctest::Approx(t(2)).epsilon(1e-9));
        }
    }

    TEST_CASE("the reference preview drives each step's target: the held output's preview, the other at the target's") {
        //! A law that holds x₂ with r previewed equals one that holds x₁, handed the target's x₁
        //! for that preview: each step's reference on the output r does not hold and each move's
        //! input target are the steady state of that step's r.
        const auto tracked = design::mpc<20, 5>(*kLags, both_weighed(0.2), design::TrackedOutputs{{1}});
        const auto other = design::mpc<20, 5>(*kLags, both_weighed(0.2), design::TrackedOutputs{{0}});
        REQUIRE(tracked.success);
        REQUIRE(other.success);
        MPC       held{tracked};
        MPC       given{other};
        MPC       blind{tracked};
        ColVec<2> xa{};
        ColVec<2> xb{};
        ColVec<2> xc{};
        double    gap = 0.0;
        double    lead = 0.0;
        for (int k = 0; k < 120; ++k) {
            decltype(held)::Preview  r{};
            decltype(given)::Preview y_r{};
            for (size_t j = 0; j < 20; ++j) {
                const double rk = (k + static_cast<int>(j) < 40) ? 0.0 : 0.02 * static_cast<double>(k + static_cast<int>(j) - 40); // a ramp from step 40
                r[j] = ColVec<1>{rk};
                y_r[j] = ColVec<1>{tracked.target.target_y_ref(0, 0) * rk}; // C = I: the target's x₁
            }
            const double ua = held.step(r, xa);
            const double ub = given.step(y_r, xb);
            const double uc = blind.step(r[0], xc); // the same law, told r now only
            gap = damp::max(gap, std::abs(ua - ub));
            lead = (k == 35) ? ua - uc : lead;
            xa = lags_step(xa, ua);
            xb = lags_step(xb, ub);
            xc = lags_step(xc, uc);
        }
        CHECK(gap < 1e-9);
        CHECK(lead > 0.01); // the preview moves the input before the ramp starts
    }

    TEST_CASE("a held reference is its preview of equal steps, to rounding: with fewer outputs held, no reference term, with an input target or without") {
        //! A held r is a compile-time fact: the tick forms no r'_dev and no F_r product when the
        //! target holds fewer outputs than the QP reads (every step's reference is the target's
        //! output), and no F_ut product while Ru follows the target. The preview of NP equal steps
        //! forms both; the commands agree to the rounding of their terms.
        const auto art = design::mpc<20, 5>(*kLags, both_weighed(0.2), design::ActuatorLimits{.lower = {-0.6}, .upper = {0.6}}, design::TrackedOutputs{{1}});
        REQUIRE(art.success);
        for (const bool targeted : {false, true}) {
            MPC       held{art};
            MPC       preview{art};
            ColVec<2> xa{};
            ColVec<2> xb{};
            if (targeted) {
                CHECK(held.set_input_target(0.1));
                CHECK(preview.set_input_target(0.1));
            }
            for (int k = 0; k < 80; ++k) {
                const double               r = (k < 30) ? 0.5 : -0.2;
                decltype(preview)::Preview ahead{};
                for (auto& step : ahead) {
                    step = ColVec<1>{r};
                }
                const double ua = held.step(r, xa);
                const double ub = preview.step(ahead, xb);
                CHECK(within_ulps(ua, ub, 256.0, 1.0));
                CHECK(held.input_target() == doctest::Approx(preview.input_target()).epsilon(1e-12));
                xa = lags_step(xa, ua, 0.1);
                xb = lags_step(xb, ub, 0.1);
            }
        }
    }

    TEST_CASE("TrackedOutputs on a filtered MPC without a disturbance: the target holds the listed output") {
        const design::KalmanNoise noise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
        const auto                art = design::mpc<20, 5>(kNoisyLags, both_weighed(), noise, design::TrackedOutputs{{1}});
        REQUIRE(art.success);
        static_assert(std::is_same_v<decltype(art.target.target_y_ref), Matrix<3, 1>>); // [x_t; u_t] per unit r on the one held output
        const auto lqg = design::state_feedback(kNoisyLags, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, noise, design::TrackedOutputs{{1}});
        REQUIRE(lqg.success);
        CHECK(same_map(art.target.target_y_ref, lqg.target.target_y_ref)); // the LQG's with the same TrackedOutputs
    }

    TEST_CASE("TrackedOutputs{} is every output, the list of all of them in order; out of order it is refused") {
        //! With every output held the runtime takes r itself as the QP's reference on each, so a
        //! full list is read in the plant's order: {{1, 0}} would hand each r to the other output.
        const auto every = design::mpc<10, 4>(*kTwoInputs, design::MPCCost{}, design::TrackedOutputs{});
        const auto listed = design::mpc<10, 4>(*kTwoInputs, design::MPCCost{}, design::TrackedOutputs{{0, 1}});
        static_assert(std::is_same_v<decltype(every), decltype(listed)>);
        REQUIRE(every.success);
        REQUIRE(listed.success);
        CHECK(same_map(every.target.target_y_ref, listed.target.target_y_ref));
        CHECK(design::mpc<10, 4>(*kTwoInputs, design::MPCCost{}, design::TrackedOutputs{{1, 0}}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::state_feedback(*kTwoInputs, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = Matrix<2, 2>::identity()}, design::TrackedOutputs{{1, 0}}).success); // an LQ law has no QP to read r
    }

    TEST_CASE("a target holds at most one output per input: the count each design's options hold") {
        //! What check_held_outputs counts, and refuses past NU, in state_feedback, mpc and
        //! steady_state_target alike: a disturbance model's list, else a TrackedOutputs', every output when
        //! the list is empty; with neither the design is a regulator, with no target, or under a
        //! measured d every output held at 0, or an LQI's integrated ones. Past NU it does not
        //! compile, a static_assert naming TrackedOutputs{{i, ...}} and the disturbance model's .outputs; there
        //! is no compile-fail harness, so each refusal (a regulator under d, a TrackedOutputs{} or
        //! {{0, 1}}, an InputDisturbance{}, an LQI of both outputs under d) was checked by hand, on
        //! g++ and clang.
        using design::detail::held_count;
        using design::detail::reference_outputs;
        using M = design::MeasuredDisturbance<2, 1>;
        static_assert(held_count<1, 2, 0>() == 0);    // a regulator with no target: design::mpc(*kLags, w) compiles
        static_assert(held_count<1, 2, 0, M>() == 2); // a regulator under d: every output at 0, refused
        static_assert(held_count<1, 2, 1, M>() == 1); // an LQI under d: its one integrated output at 0
        static_assert(held_count<1, 2, 0, design::TrackedOutputs<>>() == 2);
        static_assert(held_count<1, 2, 0, design::TrackedOutputs<1>, M>() == 1);
        static_assert(held_count<1, 2, 0, design::InputDisturbance<>>() == 2);
        static_assert(held_count<1, 2, 0, design::InputDisturbance<1>, M>() == 1);
        static_assert(held_count<1, 2, 0, design::CustomDisturbance<2, 0, 1, 1>>() == 1);
        static_assert(held_count<2, 2, 0, design::TrackedOutputs<>>() == 2); // as many as the inputs: kTwoInputs
        //! The outputs r is on: none for a regulator.
        static_assert(reference_outputs<design::detail::Absent, 2> == 0);
        static_assert(reference_outputs<design::TrackedOutputs<>, 2> == 2 && reference_outputs<design::TrackedOutputs<1>, 2> == 1);
        static_assert(reference_outputs<design::InputDisturbance<>, 2> == 2);

        //! The designs that compile on the lags, one input and two readings: one output listed.
        const design::KalmanNoise load{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
        const M                   d{kLoadOnX2};
        static_assert(std::is_same_v<decltype(design::mpc<10, 4>(*kLags, both_weighed(), design::TrackedOutputs{{1}}).target), detail::SteadyStateTargetResult<2, 1, 0, 1, double>>);
        static_assert(std::is_same_v<decltype(design::mpc<10, 4>(kNoisyLags, both_weighed(), load, design::InputDisturbance{.outputs = {0}, .walk = 1e-2}, d).target), detail::SteadyStateTargetResult<2, 1, 2, 1, double>>);
        static_assert(std::is_same_v<decltype(design::state_feedback(*kLags, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::TrackedOutputs{{0}}, d).target), detail::SteadyStateTargetResult<2, 1, 1, 1, double>>);
        static_assert(std::is_same_v<decltype(design::state_feedback(*kLags, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::IntegralAction{.Q = 1.0, .outputs = {1}}, d).target), detail::SteadyStateTargetResult<2, 1, 1, 1, double>>);
        static_assert(std::is_same_v<decltype(design::detail::steady_state_target(*kLags, design::TrackedOutputs{{1}}, d)), detail::SteadyStateTargetResult<2, 1, 1, 1, double>>);
        //! A regulator with no measured d has no target: every output read, nothing held.
        static_assert(std::is_same_v<decltype(design::state_feedback(*kLags, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0})), design::StateFeedbackResult<LqShape{.nx = 2, .nu = 1}, double>>);
        static_assert(std::is_same_v<decltype(design::mpc<10, 4>(*kLags, both_weighed()).target), detail::SteadyStateTargetResult<2, 1, 0, 0, double>>);
    }

    TEST_CASE("as many held outputs as inputs: every output held at r by TrackedOutputs{}, in all three designs") {
        //! kTwoInputs: two inputs, two readings, so the target holds both, square and unique.
        const auto tg = design::detail::steady_state_target(*kTwoInputs, design::TrackedOutputs{});
        const auto mpc = design::mpc<20, 5>(*kTwoInputs, design::MPCCost{}, design::TrackedOutputs{});
        const auto lqr = design::state_feedback(*kTwoInputs, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = Matrix<2, 2>::identity()}, design::TrackedOutputs{});
        REQUIRE(tg.success);
        REQUIRE(mpc.success);
        REQUIRE(lqr.success);
        static_assert(std::is_same_v<decltype(tg), const detail::SteadyStateTargetResult<2, 2, 0, 2, double>>);
        CHECK(same_map(tg.target_y_ref, mpc.target.target_y_ref));
        CHECK(same_map(tg.target_y_ref, lqr.target.target_y_ref));
        const ColVec    r{0.7, -0.2};
        const ColVec<4> s = tg.target_y_ref * r;
        CHECK(s(0) == doctest::Approx(0.7).epsilon(1e-12)); // both readings at their r
        CHECK(s(1) == doctest::Approx(-0.2).epsilon(1e-12));

        MPC       law{mpc};
        ColVec<2> x{};
        for (size_t k = 0; k < 400; ++k) {
            x = (kTwoInputs->A * x) + (kTwoInputs->B * law.step(r, x));
        }
        CHECK(x(0) == doctest::Approx(0.7).epsilon(1e-9));
        CHECK(x(1) == doctest::Approx(-0.2).epsilon(1e-9));
    }

    TEST_CASE("at r = 0 the list does not move an MPC: the commands it gave holding both outputs") {
        //! Regulated to 0 the target is 0 whichever outputs it holds, so listing one gives the
        //! commands of the design that held both, recorded before it was refused, and again where Ru
        //! came to weigh the last move over its whole hold (#726).
        const auto first = design::mpc<20, 5>(*kLags, both_weighed(), design::TrackedOutputs{{0}}, design::TerminalCost{}); // the plain cost they were recorded on
        const auto second = design::mpc<20, 5>(*kLags, both_weighed(), design::TrackedOutputs{{1}}, design::TerminalCost{});
        REQUIRE(first.success);
        REQUIRE(second.success);
        MPC    a{first};
        MPC    b{second};
        ColVec x{1.0, -0.5};
        for (size_t k = 0; k < 30; ++k) {
            const double u = a.step(0.0, x);
            CHECK(b.step(0.0, x) == doctest::Approx(u).epsilon(1e-12)); // the same QP: r = 0 holds every output at 0
            if (k == 0) {
                CHECK(u == doctest::Approx(-0.64810531866456267).epsilon(1e-12));
            } else if (k == 5) {
                CHECK(u == doctest::Approx(-0.48795981069116717).epsilon(1e-12));
            } else if (k == 20) {
                CHECK(u == doctest::Approx(-0.0063202488950461757).epsilon(1e-10));
            }
            x = lags_step(x, u);
        }
        CHECK(x(0) == doctest::Approx(-0.0030876758650775788).epsilon(1e-9));
        CHECK(x(1) == doctest::Approx(0.00089324064767268003).epsilon(1e-9));
    }

    TEST_CASE("a held output past the plant's or listed twice is refused, as a disturbance model's is") {
        CHECK(design::mpc<10, 4>(*kLags, both_weighed(), design::TrackedOutputs{{2}}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::mpc<10, 4>(*kTwoInputs, design::MPCCost{}, design::TrackedOutputs{{1, 1}}).status == design::DesignStatus::bad_index_lists); // two listed: a plant with two inputs
        const design::KalmanNoise noise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
        CHECK(design::mpc<10, 4>(kNoisyLags, both_weighed(), noise, design::TrackedOutputs{{3}}).status == design::DesignStatus::bad_index_lists);
        const design::KalmanNoise load{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
        CHECK(design::mpc<10, 4>(kNoisyLags, both_weighed(), load, design::CustomDisturbance{.Bd = kLoadOnX2, .outputs = {2}, .walk = 1e-2}).status == design::DesignStatus::bad_index_lists);
        //! A refused design still deploys and holds its input.
        MPC refused{design::mpc<10, 4>(*kLags, both_weighed(), design::TrackedOutputs{{2}})};
        CHECK_FALSE(refused.valid());
        CHECK(refused.step(1.0, ColVec<2>{}) == 0.0);
    }

    TEST_CASE("a reading with feedthrough is measured, not weighed: refused only where the QP weighs or bounds it") {
        //! The QP predicts y = C·x. Before every output was the QP's, a disturbance model's list left such a reading out.
        auto through = *kLags;
        through.D(1, 0) = 0.5;
        design::MPCCost first_only{.Qy = diag(1.0, 0.0), .Rdu = 0.1};
        CHECK(design::mpc<10, 4>(through, first_only, design::TrackedOutputs{{0}}).success);
        CHECK(design::mpc<10, 4>(through, both_weighed(), design::TrackedOutputs{{0}}).status == design::DesignStatus::bad_weights);
        CHECK(design::mpc<10, 4>(through, first_only, design::TrackedOutputs{{0}}, design::OutputLimits{.outputs = {1}, .upper = {1.0}}).status == design::DesignStatus::bad_weights);
    }
}

TEST_SUITE("MPC regulator") {
    TEST_CASE("an MPC with no TrackedOutputs is a regulator: no r, and the commands of TrackedOutputs{} at r = 0") {
        //! As an LQR: nothing is held at r, so the runtime takes none, and the QP is posed about
        //! x = 0, u = 0, the target TrackedOutputs{} gives at r = 0.
        const auto reg = design::mpc<20, 5>(*kTwoInputs, two_weighed());
        const auto every = design::mpc<20, 5>(*kTwoInputs, two_weighed(), design::TrackedOutputs{});
        REQUIRE(reg.success);
        REQUIRE(every.success);
        static_assert(std::is_same_v<decltype(reg.target), detail::SteadyStateTargetResult<2, 2, 0, 0, double>>); // no map at all
        MPC    a{reg};
        MPC    b{every};
        MPC    fed_a{reg};
        MPC    fed_b{every};
        ColVec x{1.0, -0.5};
        ColVec xf{1.0, -0.5};
        for (size_t k = 0; k < 40; ++k) {
            const ColVec<2> u = a.step(x);
            const ColVec<2> v = b.step(ColVec<2>{}, x);
            CHECK(u(0) == doctest::Approx(v(0)).epsilon(1e-12));
            CHECK(u(1) == doctest::Approx(v(1)).epsilon(1e-12));
            x = two_step(x, u);
            //! About a planned point, the feedforward form without r.
            const ColVec    x_ref{0.2, 0.1};
            const ColVec    u_ref{0.2, -0.1};
            const ColVec<2> uf = fed_a.step(x_ref, u_ref, xf);
            const ColVec<2> vf = fed_b.step(ColVec<2>{}, x_ref, u_ref, xf);
            CHECK(uf(0) == doctest::Approx(vf(0)).epsilon(1e-12));
            CHECK(uf(1) == doctest::Approx(vf(1)).epsilon(1e-12));
            xf = two_step(xf, uf);
        }
        CHECK(Matrix<2, 1>(x).norm() < 1e-3); // regulated to 0
        a.update(x);
        b.update(x);
        CHECK(a.control()(1) == doctest::Approx(b.control(ColVec<2>{})(1)).epsilon(1e-12));

        //! It stores no map of r, and no target: the (x + u) × y entries of TrackedOutputs{}'s go.
        static_assert(sizeof(a) + ((2 + 2) * 2 * sizeof(double)) <= sizeof(b));
    }

    TEST_CASE("a regulator under a measured disturbance: the steady state that holds every output at 0, TrackedOutputs{}'s at r = 0") {
        const design::MeasuredDisturbance load{kLoadOnX2};
        const auto                        reg = design::mpc<20, 5>(*kTwoInputs, two_weighed(), load);
        const auto                        every = design::mpc<20, 5>(*kTwoInputs, two_weighed(), design::TrackedOutputs{}, load);
        REQUIRE(reg.success);
        REQUIRE(every.success);
        static_assert(std::is_same_v<decltype(reg.target), detail::SteadyStateTargetResult<2, 2, 1, 0, double>>); // d's map, no r's
        //! The same target as steady_state_target's, the LQR regulator's, and TrackedOutputs{}'s at r = 0.
        const auto tg = design::detail::steady_state_target(*kTwoInputs, load);
        const auto lqr = design::state_feedback(*kTwoInputs, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = Matrix<2, 2>::identity()}, load);
        REQUIRE(tg.success);
        REQUIRE(lqr.success);
        CHECK(same_map(reg.target.target_d, tg.target_d));
        CHECK(same_map(reg.target.target_d, lqr.target.target_d));
        CHECK(same_map(reg.target.target_d, every.target.target_d));

        MPC          a{reg};
        MPC          b{every};
        ColVec       x{0.4, -0.3};
        const double w = 0.5;
        for (size_t k = 0; k < 400; ++k) {
            const ColVec<2> u = a.step(ColVec<1>{w}, x);
            const ColVec<2> v = b.step(ColVec<2>{}, ColVec<1>{w}, x);
            CHECK(u(0) == doctest::Approx(v(0)).epsilon(1e-12));
            CHECK(u(1) == doctest::Approx(v(1)).epsilon(1e-12));
            x = two_step(x, u, w);
        }
        CHECK(Matrix<2, 1>(x).norm() < 1e-9); // both outputs at 0 under the load
        a.update(x);
        b.update(x);
        CHECK(a.control(ColVec<1>{w})(0) == doctest::Approx(b.control(ColVec<2>{}, ColVec<1>{w})(0)).epsilon(1e-12));
        CHECK(a.control(ColVec<2>{}, ColVec<2>{}, ColVec<1>{w})(1) == doctest::Approx(b.control(ColVec<2>{}, ColVec<2>{}, ColVec<2>{}, ColVec<1>{w})(1)).epsilon(1e-12));
        static_assert(sizeof(a) + ((2 + 2) * 2 * sizeof(double)) <= sizeof(b)); // no map of r: the (x + u) × y entries
    }

    TEST_CASE("on a plant with more outputs than inputs a regulator needs no list") {
        //! The lags read both states on one input: nothing held, so nothing refused. Under a
        //! measured d it would hold both at 0 and does not compile: TrackedOutputs{{i}} with r = 0.
        const auto reg = design::mpc<20, 5>(*kLags, both_weighed());
        REQUIRE(reg.success);
        MPC    law{reg};
        ColVec x{1.0, -0.5};
        for (size_t k = 0; k < 300; ++k) {
            x = lags_step(x, law.step(x));
        }
        CHECK(Matrix<2, 1>(x).norm() < 1e-6);
    }

    TEST_CASE("through a filter: the regulator's design is TrackedOutputs{}'s QP and filter, with no map of r") {
        //! design::mpc with a KalmanNoise and no disturbance model: the QP and the filter do not depend on the
        //! target, so they are those of the design that holds every output. Neither has a runtime:
        //! MPC runs with a disturbance model, whose outputs it holds at r.
        const design::KalmanNoise noise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
        const auto                reg = design::mpc<10, 4>(kNoisyTwo, two_weighed(), noise);
        const auto                every = design::mpc<10, 4>(kNoisyTwo, two_weighed(), noise, design::TrackedOutputs{});
        REQUIRE(reg.success);
        REQUIRE(every.success);
        static_assert(std::is_same_v<decltype(reg.target), detail::SteadyStateTargetResult<2, 2, 0, 0, double>>);
        CHECK(same_map(reg.mpc.H, every.mpc.H));
        CHECK(same_map(reg.estimator.M, every.estimator.M));
        const design::MeasuredDisturbance load{kLoadOnX2};
        const auto                        reg_d = design::mpc<10, 4>(kNoisyTwo, two_weighed(), noise, load);
        const auto                        every_d = design::mpc<10, 4>(kNoisyTwo, two_weighed(), noise, design::TrackedOutputs{}, load);
        REQUIRE(reg_d.success);
        REQUIRE(every_d.success);
        static_assert(std::is_same_v<decltype(reg_d.target), detail::SteadyStateTargetResult<2, 2, 1, 0, double>>);
        CHECK(same_map(reg_d.target.target_d, every_d.target.target_d));
        CHECK(same_map(reg_d.target.target_d, design::detail::steady_state_target(kNoisyTwo, load).target_d));
    }

    TEST_CASE_TEMPLATE("every output tracked and one corrected: the other is in feedforward alone, and the tick is unconstrained_law's, with a held y_ref or a preview (#494)", T, double, float) {
        //! As many references as outputs, and a disturbance model on the second alone: d̂ moves the
        //! target off y_ref on the first, and the QP's reference there is the target's output.
        const design::KalmanNoise noise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
        const auto                res = design::mpc<20, 5>(kNoisyTwo, two_weighed(), noise, design::TrackedOutputs{}, design::CustomDisturbance{.Bd = kLoadOnX2, .outputs = {1}, .walk = 1e-2});
        REQUIRE(res.success);
        const auto art = damp::as<T>(res);
        const auto block = art.unconstrained_law(); // state u_prev, in [y_ref; d̂; x̂]
        MPC        held{art};
        MPC        equal{art}; // the preview of equal steps
        MPC        ahead{art}; // a step the preview sees coming
        MPC        calm{art};  // the same two without a load: what the preview adds
        MPC        calm_ahead{art};
        using Preview = decltype(held)::Preview;

        const T            tol = (sizeof(T) == 4) ? static_cast<T>(2e-3) : static_cast<T>(1e-9);
        const ColVec<2, T> r{static_cast<T>(0.5), T{1}};
        ColVec<2>          x{};
        ColVec<2>          x_calm{};
        for (size_t k = 0; k < 400; ++k) {
            const ColVec<2, T> y = damp::as<T>(x);
            const ColVec<2, T> y_calm = damp::as<T>(x_calm);
            Preview            same{};
            Preview            step{};
            for (size_t j = 0; j < step.size(); ++j) {
                same[j] = r;
                step[j] = (j < 4) ? r : ColVec<2, T>(r * static_cast<T>(1.5));
            }
            const ColVec<2, T> u_prev = held.last_command();
            const ColVec<2, T> u = held.step(r, y);
            const T            d = held.disturbance_estimate();
            const ColVec<2, T> xh = held.state_estimate();
            const ColVec<2, T> u_block = (block.C * u_prev) + (block.D * ColVec<5, T>{r(0), r(1), d, xh(0), xh(1)});
            CHECK((u - u_block).norm() < tol);
            CHECK((u - equal.step(same, y)).norm() < tol);

            const ColVec<2, T> u_ahead = ahead.step(step, y);
            const ColVec<2, T> u_calm = calm.step(r, y_calm);
            const ColVec<2, T> added = calm_ahead.step(step, y_calm) - u_calm;
            CHECK(added.norm() > static_cast<T>(1e-3));
            CHECK((u_ahead - u - added).norm() < tol); // the law is linear: the preview adds the same under any d̂
            for (auto* law : {&equal, &ahead}) {
                law->back_calculate(u); // every law's memory on the input its plant takes
            }
            calm_ahead.back_calculate(u_calm);
            x = two_step(x, damp::as<double>(u), 0.4);
            x_calm = two_step(x_calm, damp::as<double>(u_calm));
        }
        const ColVec<2> x_t = (mat::block<2, 2>(res.target.target_y_ref, 0, 0) * damp::as<double>(r)) + (mat::block<2, 1>(res.target.target_d, 0, 0) * ColVec<1>{0.4});
        const double    rest = (sizeof(T) == 4) ? 2e-3 : 1e-6;
        CHECK(x(1) == doctest::Approx(1.0).epsilon(rest)); // corrected
        CHECK(x(0) == doctest::Approx(x_t(0)).epsilon(rest));
        CHECK(std::abs(x(0) - 0.5) > 0.01); // in feedforward alone: where the target puts it, off y_ref
    }
}
