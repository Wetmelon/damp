// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

// LQG = LQR (state feedback) + Kalman filter (state estimation), tied together
// by the separation principle. design::state_feedback() was previously only covered
// indirectly via test_design/test_api; this exercises the full Tier 2 → Tier 3
// path including the runtime LQG controller built straight from the result
// (which feeds the Kalman filter from result.estimator.sys — the constructor
// dogfooded by lqg.hpp).
//
// @see "Optimal Control" (Anderson & Moore, 1990), §8 (separation principle).

namespace {
// Discrete double integrator at Ts = 0.1 s: x = [position, velocity].
constexpr StateSpace<2, 1, 1, double, 2, 1> make_plant() {
    return StateSpace<2, 1, 1, double, 2, 1>{
        Matrix{{1.0, 0.1}, {0.0, 1.0}}, // A
        Matrix{{0.005}, {0.1}},         // B
        Matrix{{1.0, 0.0}},             // C: measure position only
        Matrix<1, 1>::zeros(),          // D
        Matrix<2, 2>::identity(),       // G: process noise on both states
        Matrix<1, 1>::identity(),       // H
        0.1                             // Ts
    };
}
} // namespace

TEST_SUITE("LQG") {
    TEST_CASE("design succeeds and reports stable closed loop") {
        constexpr auto   sys = make_plant();
        constexpr auto   Q_lqr = Matrix<2, 2>::identity();
        constexpr Matrix R_lqr{{0.1}};
        constexpr Matrix Q_kf{{0.01, 0.0}, {0.0, 0.01}};
        constexpr Matrix R_kf{{0.1}};

        constexpr auto result = design::state_feedback(sys, design::LQRCost{.Q = Q_lqr, .R = R_lqr}, design::KalmanNoise{.Q = Q_kf, .R = R_kf});
        static_assert(result.success, "LQG design must converge at compile time");
        static_assert(result.estimator.success);

        // LQR closed loop A − BK must be inside the unit circle.
        CHECK(result.is_stable());
        // Kalman error covariance is positive on the diagonal.
        CHECK(result.estimator.P(0, 0) > 0.0);
        CHECK(result.estimator.P(1, 1) > 0.0);
    }

    TEST_CASE("runtime LQG regulates output-feedback plant to zero") {
        // The controller only sees the measured position y = x[0]; it must
        // reconstruct velocity through the Kalman filter and still drive the
        // full state to zero. This is the separation principle working end to end.
        const auto   sys = make_plant();
        const auto   Q_lqr = Matrix<2, 2>::identity();
        const Matrix R_lqr{{0.1}};
        const Matrix Q_kf{{0.01, 0.0}, {0.0, 0.01}};
        const Matrix R_kf{{0.1}};

        const auto result = design::state_feedback(sys, design::LQRCost{.Q = Q_lqr, .R = R_lqr}, design::KalmanNoise{.Q = Q_kf, .R = R_kf});
        REQUIRE(result.success);

        // Built straight from the result — exercises kf(result.estimator).
        auto controller = LQG{result};

        ColVec x{1.0, 0.0}; // start displaced by 1 m
        for (int k = 0; k < 200; ++k) {
            const ColVec<1> y{x[0]}; // measure position
            controller.update(y);    // Kalman correct
            const ColVec<1> u = controller.control();
            x = sys.A * x + sys.B * u; // advance true plant
            controller.back_calculate(u);
            controller.predict(); // Kalman predict
        }

        CHECK(x[0] == doctest::Approx(0.0).epsilon(0.02)); // position regulated
        CHECK(x[1] == doctest::Approx(0.0).epsilon(0.02)); // velocity regulated
    }

    TEST_CASE("preferred step(x_ref, u_ref, y) path regulates plant to zero") {
        // Preferred self-contained tick: predict with the last command, update, control.
        const auto sys = make_plant();
        const auto result = design::state_feedback(
            sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1},
            design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        );
        REQUIRE(result.success);

        auto      controller = LQG{result};
        ColVec    x{1.0, 0.0};
        ColVec<1> last_u{};
        for (int k = 0; k < 200; ++k) {
            const ColVec<1> y{x[0]};
            last_u = controller.step(y);
            x = sys.A * x + sys.B * last_u;
        }

        CHECK(x[0] == doctest::Approx(0.0).epsilon(0.02));
        CHECK(x[1] == doctest::Approx(0.0).epsilon(0.02));
        // The tick recorded its command as the input applied; the next step predicts with it.
        CHECK(controller.last_command() == last_u[0]);
    }

    TEST_CASE("step with the applied input: saturation bookkeeping uses what the plant received") {
        // Clamp the raw command and hand the realized input to the next step so
        // the estimator tracks what the plant received.
        const auto sys = make_plant();
        const auto result = design::state_feedback(
            sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1},
            design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        );
        REQUIRE(result.success);

        auto         controller = LQG{result};
        ColVec       x{1.0, 0.0};
        const double u_max = 0.05; // tight clamp forces saturation early on
        ColVec<1>    u_applied{};
        for (int k = 0; k < 50; ++k) {
            const ColVec<1> y{x[0]};
            controller.back_calculate(u_applied);
            CHECK(controller.last_command() == u_applied[0]); // the next predict takes last tick's clamped input
            ColVec<1> u = controller.step(y);
            CHECK(controller.last_command() == u[0]); // then the command, until a back_calculate reports another
            if (u[0] > u_max) {
                u[0] = u_max;
            }
            if (u[0] < -u_max) {
                u[0] = -u_max;
            }
            u_applied = u;
            x = sys.A * x + sys.B * u;
        }
        // Still makes progress toward the origin under the clamp.
        CHECK(damp::abs(x[0]) < 1.0);
    }

    TEST_CASE("step is predict, update, control in that order; the no-input step predicts with the last command") {
        const auto sys = make_plant();
        const auto result = design::state_feedback(
            sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1},
            design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        );
        REQUIRE(result.success);

        // A clamped loop: the step and the three building blocks agree to rounding (fast-math may contract either differently).
        auto         fused = LQG{result};
        auto         split = LQG{result};
        ColVec       x{1.0, 0.0};
        ColVec<1>    u_applied{};
        const ColVec x_ref{0.2, 0.0};
        for (int k = 0; k < 40; ++k) {
            const ColVec<1> y{x[0]};
            fused.back_calculate(u_applied);
            const ColVec<1> u_fused = fused.step(x_ref, {}, y);
            split.back_calculate(u_applied);
            split.predict();
            split.update(y);
            const ColVec<1> u_split = split.control(x_ref, {});
            CHECK(u_fused[0] == doctest::Approx(u_split[0]).epsilon(1e-12));
            CHECK(fused.estimator.state()[0] == doctest::Approx(split.estimator.state()[0]).epsilon(1e-12));
            CHECK(fused.estimator.state()[1] == doctest::Approx(split.estimator.state()[1]).epsilon(1e-12));
            u_applied = ColVec<1>{damp::clamp(u_fused[0], -0.05, 0.05)};
            x = sys.A * x + sys.B * u_applied;
        }

        // Without an applied input the step predicts with the command it returned last.
        auto   implicit = LQG{result};
        auto   explicit_u = LQG{result};
        ColVec xi{1.0, 0.0};
        ColVec xe{1.0, 0.0};
        for (int k = 0; k < 40; ++k) {
            const ColVec<1> ui = implicit.step(ColVec<1>{xi[0]});
            explicit_u.back_calculate(explicit_u.last_command());
            const ColVec<1> ue = explicit_u.step(ColVec<1>{xe[0]});
            CHECK(ui[0] == doctest::Approx(ue[0]).epsilon(1e-12));
            CHECK(implicit.last_command() == ui[0]);
            xi = sys.A * xi + sys.B * ui;
            xe = sys.A * xe + sys.B * ue;
        }
    }

    TEST_CASE("LQGResult::as<float>() preserves the design") {
        const auto sys = make_plant();
        const auto result = design::state_feedback(
            sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1},
            design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        );
        REQUIRE(result.success);

        const auto rf = result.as<float>();
        CHECK(rf.success);
        CHECK(rf.K(0, 0) == doctest::Approx(static_cast<float>(result.K(0, 0))));
        CHECK(rf.estimator.M(0, 0) == doctest::Approx(static_cast<float>(result.estimator.M(0, 0))));
    }

    TEST_CASE("an LQG design is its halves: the regulator's gain and design::kalman's filter") {
        const auto                sys = make_plant();
        const design::KalmanNoise noise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1};
        const auto                kf = design::kalman(sys, noise);
        const auto                lqr = design::state_feedback(sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1});
        REQUIRE(kf.success);
        REQUIRE(lqr.success);

        const auto lqg = design::state_feedback(sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1}, noise);
        CHECK(lqg.success);
        CHECK(lqg.status == design::DesignStatus::ok);
        CHECK(within_ulps(lqg.K, lqr.K, 64.0)); // two instantiations of one design: to rounding
        CHECK(within_ulps(lqg.estimator.M, kf.M, 64.0));
        CHECK(lqg.Ts == kf.sys.Ts);
    }

    TEST_CASE("LQG uses designed steady-state L (not time-varying P)") {
        const auto sys = make_plant();
        const auto result = design::state_feedback(
            sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1},
            design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        );
        REQUIRE(result.success);

        auto controller = LQG{result};
        // Fixed gain matches design (the law's FixedGainObserver holds M).
        CHECK(controller.estimator.gains()(0, 0) == doctest::Approx(result.estimator.M(0, 0)));
        CHECK(controller.estimator.gains()(1, 0) == doctest::Approx(result.estimator.M(1, 0)));

        // One update applies that L: x̂⁺ = x̂ + L (y − C x̂) from zero state.
        const ColVec y{1.0};
        controller.update(y);
        const ColVec<2> xhat = controller.estimator.state();
        CHECK(xhat[0] == doctest::Approx(result.estimator.M(0, 0) * 1.0));
        CHECK(xhat[1] == doctest::Approx(result.estimator.M(1, 0) * 1.0));
    }

    TEST_CASE("LQGResult::to_state_space matches step and regulates") {
        // Current-estimator realization: one ss step equals LQG::step, and the
        // closed loop regulates a displaced plant.
        const auto sys = make_plant();
        const auto result = design::state_feedback(
            sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1},
            design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        );
        REQUIRE(result.success);

        const auto ss = result.to_state_space();
        const auto direct = -(result.K * result.estimator.M);
        CHECK(ss.D(0, 0) == doctest::Approx(direct(0, 0)));
        CHECK(ss.Ts == doctest::Approx(sys.Ts));

        auto      runtime = LQG{result};
        ColVec    xc{0.0, 0.0};
        ColVec    xp{1.0, 0.0};
        ColVec<2> xp_rt = xp;
        for (int k = 0; k < 8; ++k) {
            const ColVec<1> y{xp[0]};
            const ColVec<1> u = ss.C * xc + ss.D * y;
            const ColVec<1> u_rt = runtime.step(ColVec<1>{xp_rt[0]});
            CHECK(u[0] == doctest::Approx(u_rt[0]));
            xp = sys.A * xp + sys.B * u;
            xp_rt = sys.A * xp_rt + sys.B * u_rt;
            xc = ss.A * xc + ss.B * y;
        }

        for (int k = 0; k < 200; ++k) {
            const ColVec<1> y{xp[0]};
            const ColVec<1> u = ss.C * xc + ss.D * y;
            xp = sys.A * xp + sys.B * u;
            xc = ss.A * xc + ss.B * y;
        }
        CHECK(xp[0] == doctest::Approx(0.0).epsilon(0.02));
        CHECK(xp[1] == doctest::Approx(0.0).epsilon(0.02));
    }

    TEST_CASE("design::state_feedback with a KalmanNoise converges with nonzero gains (smoke)") {
        constexpr Matrix A{{0.9, 0.1}, {0.0, 0.8}};
        constexpr Matrix B{{0.1}, {0.2}};
        constexpr Matrix C{{1.0, 0.0}};
        constexpr Matrix Q_lqr{{1.0, 0.0}, {0.0, 1.0}};
        constexpr Matrix R_lqr{{1.0}};
        constexpr Matrix Q_kf{{0.1, 0.0}, {0.0, 0.1}};
        constexpr Matrix R_kf{{0.5}};

        constexpr auto result = design::state_feedback(
            StateSpace<2, 1, 1, double, 2, 1>{
                A, B, C, Matrix<1, 1>::zeros(), Matrix<2, 2>::identity(), Matrix<1, 1>::identity(), 1.0
            },
            design::LQRCost{.Q = Q_lqr, .R = R_lqr}, design::KalmanNoise{.Q = Q_kf, .R = R_kf}
        );
        static_assert(result.success);
        static_assert(result.estimator.success);
        CHECK(result.K(0, 0) != 0.0);
        CHECK(result.K(0, 1) != 0.0);
        CHECK(result.estimator.M(0, 0) != 0.0);
        CHECK(result.estimator.M(1, 0) != 0.0);
    }

    TEST_CASE("LQGResult::as<U>() conversion") {
        constexpr auto lqg_d = design::state_feedback(
            StateSpace<1, 1, 1, double, 1, 1>{
                Matrix{{1.0}},
                Matrix{{1.0}},
                Matrix{{1.0}},
                Matrix<1, 1>::zeros(),
                Matrix<1, 1>::identity(),
                Matrix<1, 1>::identity(),
                1.0
            },
            design::LQRCost{.Q = 1.0, .R = 1.0},
            design::KalmanNoise{.Q = 0.1, .R = 0.5}
        );
        constexpr auto lqg_f = lqg_d.as<float>();
        static_assert(lqg_f.success);
        CHECK(lqg_f.success);
        CHECK(lqg_f.K(0, 0) != 0.0f);
        CHECK(lqg_f.estimator.M(0, 0) != 0.0f);
    }

    TEST_CASE("LQG deduces sizes and scalar from its design") {
        static constexpr auto res = design::state_feedback(
            make_plant(), design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1},
            design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        );
        static constinit LQG law{res.as<float>()}; // sizes and scalar deduced from the result
        static_assert(std::is_same_v<decltype(law), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>, float>>);
        // A double design does not narrow to the float default.
        static_assert(std::is_same_v<decltype(LQG{res}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>, double>>);
        CHECK(law.K(0, 0) == doctest::Approx(static_cast<float>(res.K(0, 0))));
    }

    TEST_CASE("design::state_feedback with a KalmanNoise with TrackedOutputs holds the output at r") {
        // A damped plant (no integrator): position measured, held at r through the target.
        StateSpace<2, 1, 1, double, 2, 1> sys = make_plant();
        sys.A = Matrix{{1.0, 0.1}, {-0.2, 0.95}};
        const auto res = design::state_feedback(
            sys, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1}, design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1},
            design::TrackedOutputs{}
        );
        REQUIRE(res.success);
        LQG law{res};
        static_assert(std::is_same_v<decltype(law), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>, double>>);
        ColVec<2>    x{};
        const ColVec r{0.5};
        for (int k = 0; k < 600; ++k) {
            const ColVec<1> u = law.step(r, ColVec<1>{x[0]});
            x = (sys.A * x) + (sys.B * u);
        }
        CHECK(x[0] == doctest::Approx(0.5).epsilon(1e-9));
    }

    TEST_CASE("Law names a member's type by its design") {
        static constexpr auto res = design::state_feedback(
            make_plant(), design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.1},
            design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        );
        struct Axis {
            Law<res, float>::Tunable law; // the design's law
            float                    offset{0.0f};
        };
        static constinit Axis axis{};
        static_assert(std::is_same_v<Law<res, float>::Dense, decltype(LQG{res.as<float>()})>);
        const LQG deduced{res.as<float>()};
        CHECK(axis.law.K(0, 0) == deduced.K(0, 0));
        CHECK(axis.law.K(0, 1) == deduced.K(0, 1));

        // A redesign at run time replaces a member of the runtime's type: a constexpr design's Law has its matrices in the type.
        Law<res, float>::Dense replaceable{res.as<float>()};
        replaceable = LQG{design::state_feedback(
                              make_plant(), design::LQRCost{.Q = Matrix<2, 2>::identity() * 10.0, .R = 0.1},
                              design::KalmanNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = 0.1}
        )
                              .as<float>()};
        CHECK(replaceable.K(0, 0) > deduced.K(0, 0));
    }
}

TEST_SUITE("LQG status") {
    TEST_CASE("a continuous plant is refused; the first failure is the result's status") {
        auto continuous = make_plant();
        continuous.Ts = 0.0;
        const auto refused = design::state_feedback(continuous, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0});
        CHECK_FALSE(refused.success);
        CHECK(refused.status == design::DesignStatus::invalid_sample_time);
        CHECK(refused.estimator.status == design::DesignStatus::invalid_sample_time);

        //! Measuring velocity only leaves the position (a mode at z = 1) undetectable.
        auto blind = make_plant();
        blind.C = Matrix{{0.0, 1.0}};
        const auto undetectable = design::state_feedback(blind, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0});
        CHECK_FALSE(undetectable.is_stable()); // a failed design reports no stable closed loop, even when its gain half succeeded
        CHECK_FALSE(undetectable.success);
        CHECK(undetectable.status == design::DesignStatus::not_detectable);

        constexpr auto ok = design::state_feedback(make_plant(), design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0});
        static_assert(ok.success && ok.status == design::DesignStatus::ok && ok.Ts == 0.1);
        CHECK(ok.as<float>().status == design::DesignStatus::ok);
    }

    TEST_CASE("lqg(sys, Ts, w, noise): a continuous plant with continuous cost and a noise density") {
        constexpr StateSpace continuous{
            .A = Matrix{{0.0, 1.0}, {0.0, 0.0}},
            .B = Matrix{{0.0}, {1.0}},
            .C = Matrix{{1.0, 0.0}},
            .G = Matrix{{0.0}, {1.0}},
            .H = Matrix{{1.0}},
        };
        constexpr design::LQRCost<2, 1>     w{.Q = Matrix<2, 2>::identity(), .R = 0.1};
        constexpr design::KalmanNoise<1, 1> noise{.Q = 0.5, .R = 0.01};
        constexpr double                    Ts = 0.05;

        static constexpr auto res = design::state_feedback(continuous, Ts, w, noise);
        static_assert(res.success && res.Ts == Ts && res.estimator.sys.Ts == Ts);

        //! Each half is its own sampled-data design.
        constexpr auto lqr_d = design::state_feedback(continuous, Ts, w);
        constexpr auto kf_d = design::kalman(continuous, Ts, noise);
        static_assert(res.estimator.R == noise.R); // per-reading variance, no R/Ts
        static_assert(res.K == lqr_d.K);
        static_assert(res.estimator.M == kf_d.M);
        CHECK(res.is_stable());

        //! It deploys (float, constant-initialized), and regulates the discretized plant.
        static constinit auto law_f = LQG{res.as<float>()};
        CHECK(law_f.gains()(0, 0) == doctest::Approx(res.K(0, 0)).epsilon(1e-5));
        auto   law = LQG{res};
        ColVec x{1.0, 0.0};
        for (int k = 0; k < 400; ++k) {
            const ColVec<1> u = law.step(ColVec<1>{x[0]});
            x = res.estimator.sys.A * x + res.estimator.sys.B * u;
        }
        CHECK(damp::abs(x[0]) < 1e-3);
        CHECK(damp::abs(x[1]) < 1e-3);

        //! Rows that refuse: a discrete plant (even at the same Ts), a bad Ts.
        auto discrete = continuous;
        discrete.Ts = Ts;
        const auto twice = design::state_feedback(discrete, Ts, w, noise);
        CHECK(twice.status == design::DesignStatus::invalid_sample_time);
        CHECK(design::state_feedback(continuous, 0.0, w, noise).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::state_feedback(continuous, -Ts, w, noise).status == design::DesignStatus::invalid_sample_time);
    }
}
