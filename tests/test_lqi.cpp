// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_cost.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/close_loop.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {
// Discrete double integrator at Ts = 0.1 s, position measured. NX=2, NU=1, NY=1.
constexpr StateSpace<2, 1, 1, double, 1, 1> make_plant() {
    return StateSpace<2, 1, 1, double, 1, 1>{
        .A = Matrix{{1.0, 0.1}, {0.0, 1.0}},
        .B = Matrix{{0.005}, {0.1}},
        .C = Matrix{{1.0, 0.0}}, // measure position
        .Ts = 0.1,
    };
}

constexpr auto design_lqi() {
    return design::state_feedback(make_plant(), design::LQRCost{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0}, design::IntegralAction{.Q = 500.0});
}
} // namespace

TEST_SUITE("LQI") {
    TEST_CASE("LQIResult::as<U>() conversion") {
        constexpr auto lqi_d = design::state_feedback(StateSpace<1, 1, 1, double, 1, 1>{.A = Matrix{{1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}, .Ts = 1.0}, design::LQRCost{.Q = 1.0, .R = 1.0}, design::IntegralAction{.Q = 1.0});

        constexpr auto lqi_f = lqi_d.as<float>();

        static_assert(lqi_f.success);
        CHECK(lqi_f.success);
        CHECK(lqi_f.K(0, 0) != 0.0f);
        CHECK(lqi_f.K(0, 1) != 0.0f);
    }

    TEST_CASE("own integrator matches manual augmented state") {
        constexpr auto r = design_lqi();
        auto           a = LQI{r}; // uses internal integrator
        auto           b = LQI{r}; // fed a manual augmented vector

        ColVec          xi{0.0};
        const ColVec<2> states[] = {{0.5, 0.0}, {0.4, -0.1}, {0.2, 0.05}};
        const double    refs[] = {1.0, 1.0, 1.0};
        for (int k = 0; k < 3; ++k) {
            const ColVec<1> y{states[k][0]};
            const ColVec<1> rf{refs[k]};

            const ColVec<3> x_aug{states[k][0], states[k][1], xi[0]};
            const ColVec<1> ub = (r.reference_gain() * rf) - (b.K * x_aug); // manual: the feedforward, then the gain
            const ColVec<1> ua = a.step(rf, states[k]);                     // owns xi: integrates last tick's error, then the law
            CHECK(ua[0] == doctest::Approx(ub[0]).epsilon(1e-12));
            CHECK(a.integral.xi[0] == doctest::Approx(xi[0]).epsilon(1e-12));

            xi[0] += make_plant().Ts * (refs[k] - y[0]); // mirror the controller's update (xi += Ts·e), which the next step applies
        }
    }

    TEST_CASE("closed loop drives output to the reference with zero steady-state error") {
        const auto sys = make_plant();
        const auto r = design_lqi();
        REQUIRE(r.success);

        auto         ctrl = LQI{r};
        ColVec       x{0.0, 0.0};
        const ColVec ref{1.0};
        for (int k = 0; k < 500; ++k) {
            const ColVec<1> y{x[0]};
            const ColVec<1> u = ctrl.step(ref, x);
            x = sys.A * x + sys.B * u;
        }
        CHECK(x[0] == doctest::Approx(1.0).epsilon(1e-3)); // tracks position
        CHECK(x[1] == doctest::Approx(0.0).epsilon(1e-3)); // at rest

        ctrl.reset();
        CHECK(ctrl.integral.xi[0] == doctest::Approx(0.0));
    }

    TEST_CASE("LQIResult::to_state_space realizes the runtime, and closed around the plant has the design's poles") {
        const auto sys = make_plant();
        const auto res = design_lqi();
        REQUIRE(res.success);

        const auto ss = res.to_state_space(); // state xi, in [r; x], out u
        CHECK(ss.Ts == doctest::Approx(sys.Ts));
        auto      runtime = LQI{res};
        ColVec<1> xc{};
        ColVec    xp{0.3, -0.1};
        for (int k = 0; k < 8; ++k) {
            const ColVec    r{1.0};
            const ColVec<3> in{r[0], xp[0], xp[1]};
            const ColVec<1> u = ss.C * xc + ss.D * in;
            CHECK(u[0] == doctest::Approx(runtime.step(r, xp)).epsilon(1e-12));
            xc = ss.A * xc + ss.B * in;
            xp = sys.A * xp + sys.B * u;
        }

        // The plant reports [0; x] so the law's inputs [r; x] close by unity positive feedback.
        const StateSpace plant_out{
            .A = sys.A,
            .B = sys.B,
            .C = Matrix{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}},
            .Ts = sys.Ts,
        };
        StateSpace<0, 3, 3> positive{.Ts = sys.Ts};
        positive.D = -Matrix<3, 3>::identity();
        const auto loop = series(ss, plant_out);
        REQUIRE(loop.has_value());
        const auto cl = feedback(*loop, positive);
        REQUIRE(cl.has_value());

        const auto poles = mat::compute_eigenvalues(cl->A).values; // [xi; x]
        for (size_t i = 0; i < 3; ++i) {
            double nearest = std::numeric_limits<double>::max();
            for (size_t j = 0; j < 3; ++j) {
                nearest = damp::min(nearest, (poles[j] - res.e[i]).abs());
            }
            CHECK(nearest < 1e-9);
        }

        // Integral action: unit DC gain from r to y.
        const auto x_dc = mat::solve(Matrix<3, 3>::identity() - cl->A, cl->B);
        REQUIRE(x_dc.has_value());
        const auto dc = cl->C * (*x_dc) + cl->D;
        CHECK(dc(1, 0) == doctest::Approx(1.0).epsilon(1e-9));
    }

    TEST_CASE("integrating a subset of outputs matches a hand-built single-output model") {
        // Same double integrator, two sensors (position, velocity); integrate position only.
        constexpr StateSpace sys2{
            .A = Matrix{{1.0, 0.1}, {0.0, 1.0}},
            .B = Matrix{{0.005}, {0.1}},
            .C = Matrix<2, 2>::identity(),
            .Ts = 0.1
        };
        constexpr design::LQRCost w{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = {1.0}}; // design_lqi's
        constexpr auto            picked = design::state_feedback(sys2, w, design::IntegralAction{.Q = 500.0, .outputs = {0}});
        constexpr auto            by_hand = design_lqi(); // C = [1 0]
        static_assert(picked.success);
        for (size_t j = 0; j < 3; ++j) {
            CHECK(picked.K(0, j) == doctest::Approx(by_hand.K(0, j)).epsilon(1e-12));
        }
        CHECK(picked.integral.Ci(0, 0) == 1.0);
        CHECK(picked.integral.Ci(0, 1) == 0.0);

        // The selector form takes the reference for the integrated output and the measured state (y = x here, C = I).
        auto         ctrl = LQI{picked.as<float>()};
        ColVec<2>    x{};
        const ColVec r{1.0};
        for (int k = 0; k < 500; ++k) {
            const ColVec<2, float> y{static_cast<float>(x[0]), static_cast<float>(x[1])};
            const ColVec<1, float> u = ctrl.step(r.as<float>(), y);
            x = sys2.A * x + sys2.B * u.as<double>();
        }
        CHECK(x[0] == doctest::Approx(1.0).epsilon(1e-3));

        // An index past the last output is an inconsistent design input.
        constexpr auto bad = design::state_feedback(sys2, w, design::IntegralAction{.Q = 500.0, .outputs = {2}});
        static_assert(!bad.success && bad.status == design::DesignStatus::bad_index_lists);
        // A zero Q on the integrators: they are modes at z = 1 the cost does not see (the DARE
        // would give Kᵢ = 0 and closed-loop poles on the unit circle).
        constexpr auto unweighted = design::state_feedback(sys2, design::LQRCost{.Q = w.Q, .R = w.R}, design::IntegralAction{.Q = 0.0, .outputs = {0}});
        static_assert(!unweighted.success && unweighted.status == design::DesignStatus::bad_weights);
        auto idle = LQI{bad};
        idle.update(ColVec<2>{});
        CHECK(idle.control(ColVec{1.0}) == 0.0); // failed design: zero output
    }

    TEST_CASE("control / predict hold the integrator while the actuator is clamped") {
        const auto sys = make_plant();
        const auto r = design_lqi();
        REQUIRE(r.success);
        const double u_max = 0.2;
        const auto   clamp_u = [&](const ColVec<1>& u) { return ColVec<1>{damp::clamp(u[0], -u_max, u_max)}; };

        const auto run = [&](bool aware) {
            auto      ctrl = LQI{r};
            ColVec<2> x{};
            double    peak = 0.0;
            double    xi_peak = 0.0;
            for (int k = 0; k < 2000; ++k) {
                const ColVec<1> y{x[0]};
                ctrl.update(x);
                const ColVec<1> u_req = ctrl.control(ColVec{1.0});
                const ColVec<1> u = clamp_u(u_req);
                ctrl.back_calculate(aware ? u : u_req);
                ctrl.predict(); // the unaware loop reports the unclamped command
                x = sys.A * x + sys.B * u;
                peak = damp::max(peak, x[0]);
                xi_peak = damp::max(xi_peak, damp::abs(ctrl.integral.xi[0]));
            }
            return damp::array<double, 3>{peak, xi_peak, x[0]};
        };
        const auto naive = run(false);
        const auto aware = run(true);
        CHECK(aware[0] < naive[0]);                            // less overshoot
        CHECK(aware[1] < naive[1]);                            // the integral stays smaller
        CHECK(aware[2] == doctest::Approx(1.0).epsilon(1e-3)); // still offset-free

        // Feedforward before the clamp is not mistaken for saturation.
        auto         a = LQI{r};
        auto         b = LQI{r};
        const ColVec x{0.1, 0.0};
        const ColVec u_ff{0.05};
        a.update(x);
        const ColVec<1> ua = a.control(ColVec{0.2});
        a.back_calculate(ua);
        a.predict();
        b.update(x);
        const ColVec<1> ub = b.control(ColVec{0.2});
        b.back_calculate(ub + u_ff, u_ff);
        b.predict();
        CHECK(a.integral.xi[0] != 0.0);
        CHECK(b.integral.xi[0] == doctest::Approx(a.integral.xi[0]));
    }

    TEST_CASE("asymmetric clamp in both directions, then recovery to r") {
        const auto sys = make_plant();
        const auto r = design_lqi();
        REQUIRE(r.success);
        auto       ctrl = LQI{r};
        ColVec<2>  x{};
        const auto clamp_u = [](double u) { return damp::clamp(u, -0.15, 0.4); };
        bool       hit_hi = false;
        bool       hit_lo = false;
        for (int k = 0; k < 400; ++k) {
            ctrl.update(x);
            const double u = clamp_u(ctrl.control(ColVec{3.0}));
            hit_hi = hit_hi || (u == 0.4);
            ctrl.back_calculate(ColVec<1>{u});
            ctrl.predict();
            x = sys.A * x + sys.B * ColVec<1>{u};
        }
        CHECK(hit_hi);
        const double xi_hi = damp::abs(ctrl.integral.xi[0]);
        for (int k = 0; k < 400; ++k) {
            ctrl.update(x);
            const double u = clamp_u(ctrl.control(ColVec{-3.0}));
            hit_lo = hit_lo || (u == -0.15);
            ctrl.back_calculate(ColVec<1>{u});
            ctrl.predict();
            x = sys.A * x + sys.B * ColVec<1>{u};
        }
        CHECK(hit_lo);
        for (int k = 0; k < 2500; ++k) {
            const double u = ctrl.step(ColVec{1.0}, x);
            x = sys.A * x + sys.B * ColVec<1>{u};
        }
        CHECK(x[0] == doctest::Approx(1.0).epsilon(1e-3));
        CHECK(damp::abs(ctrl.integral.xi[0]) < xi_hi);
    }

    TEST_CASE("LQI deduces sizes and scalar from its design") {
        static constexpr auto res = design_lqi();
        static constinit auto law = LQI{res.as<float>()}; // sizes and scalar deduced from the result
        static_assert(std::is_same_v<decltype(law), LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, float>>);
        // A double design does not narrow to the float default.
        static_assert(std::is_same_v<decltype(LQI{res}), LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, double>>);
        CHECK(law.K(0, 0) == doctest::Approx(static_cast<float>(res.K(0, 0))));
    }
}

TEST_CASE("LQI weights: the cross term N reaches the augmented DARE") {
    const auto   sys = make_plant();
    const Matrix Qx{{10.0, 0.0}, {0.0, 1.0}};
    const Matrix Qi{{5.0}};
    const Matrix R{{1.0}};
    const Matrix N{{0.1}, {0.2}};
    Matrix<3, 3> Q{}; // on [x; xi]: Q and the IntegralAction's Q on the diagonal
    Q.block<2, 2>(0, 0) = Qx;
    Q(2, 2) = Qi(0, 0);
    Matrix<3, 1> N_aug{};
    N_aug.block<2, 1>(0, 0) = N;
    Matrix<3, 3> A_aug{};
    A_aug.block<2, 2>(0, 0) = sys.A;
    A_aug.block<1, 2>(2, 0) = -sys.Ts * sys.C; // xi += Ts·e
    A_aug(2, 2) = 1.0;
    Matrix<3, 1> B_aug{};
    B_aug.block<2, 1>(0, 0) = sys.B;

    const auto by_hand = design::detail::discrete_lqr(A_aug, B_aug, Q, R, N_aug);
    const auto got = design::state_feedback(sys, design::LQRCost{.Q = Qx, .R = R, .N = N}, design::IntegralAction{.Q = Qi});
    REQUIRE(by_hand.success);
    REQUIRE(got.success);
    CHECK(within_ulps(got.K, by_hand.K, 64.0));                                                                                     // two instantiations of one design: to rounding
    CHECK((got.K - design::state_feedback(sys, design::LQRCost{.Q = Qx, .R = R}, design::IntegralAction{.Q = Qi}).K).norm() > 0.0); // N is not dropped
}

TEST_SUITE("LQI status") {
    TEST_CASE("a continuous plant is refused; Ts and status ride on the result") {
        auto continuous = make_plant();
        continuous.Ts = 0.0;
        const auto refused = design::state_feedback(continuous, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::IntegralAction{.Q = 1.0});
        CHECK_FALSE(refused.success);
        CHECK(refused.status == design::DesignStatus::invalid_sample_time);

        constexpr auto ok = design_lqi();
        static_assert(ok.success && ok.status == design::DesignStatus::ok && ok.Ts == 0.1);
        CHECK(ok.as<float>().status == design::DesignStatus::ok);
        CHECK(ok.as<float>().Ts == 0.1f);

        constexpr auto bad_index = design::state_feedback(make_plant(), design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::IntegralAction{.Q = 1.0, .outputs = {1}});
        static_assert(!bad_index.success && bad_index.status == design::DesignStatus::bad_index_lists);
    }
}

namespace {
// Continuous double integrator, position measured: the plant of the sampled-data LQI tests.
constexpr StateSpace<2, 1, 1> make_continuous_plant() {
    return StateSpace{
        .A = Matrix{{0.0, 1.0}, {0.0, 0.0}},
        .B = Matrix{{0.0}, {1.0}},
        .C = Matrix{{1.0, 0.0}},
    };
}

// Continuous cost on [position; velocity] and u.
constexpr design::LQRCost<2, 1> continuous_weights() {
    return {.Q = Matrix<2, 2>::diagonal({10.0, 1.0}), .R = 1.0};
}

// Its integral action: the cost on ∫e dt.
constexpr design::IntegralAction<double> continuous_integral() {
    return {.Q = 100.0};
}

// Closed-loop poles mapped to the s-plane, s = log(z)/Ts.
template<size_t N>
damp::array<std::complex<double>, N> s_plane(const damp::array<damp::complex<double>, N>& z, double Ts) {
    damp::array<std::complex<double>, N> s{};
    for (size_t i = 0; i < N; ++i) {
        s[i] = std::log(std::complex<double>(z[i].real(), z[i].imag())) / Ts;
    }
    return s;
}

// Largest relative distance from a pole of a to the nearest pole of b.
template<size_t N>
double pole_mismatch(const damp::array<std::complex<double>, N>& a, const damp::array<std::complex<double>, N>& b) {
    double worst = 0.0;
    for (const auto& sa : a) {
        double nearest = std::numeric_limits<double>::max();
        for (const auto& sb : b) {
            nearest = std::min(nearest, std::abs(sa - sb) / std::abs(sa));
        }
        worst = std::max(worst, nearest);
    }
    return worst;
}
} // namespace

TEST_SUITE("LQI sampled-data (continuous plant, Ts)") {
    TEST_CASE("the discrete weights are the cost integral over one sample of the runtime's loop") {
        //! Between samples: the plant on the held u, xi ramping on the held error −y_k (r = 0).
        constexpr auto plant = make_continuous_plant();
        const auto     w = design::LQRCost<3, 1>{.Q = Matrix{{10.0, 0.5, 0.2}, {0.5, 1.0, 0.0}, {0.2, 0.0, 100.0}}, .R = 2.0, .N = Matrix{{0.3}, {0.1}, {0.4}}};
        const double   Ts = 0.05;
        const auto     cost = design::detail::sampled_integral_cost(plant.A, plant.B, plant.C, plant.D, Matrix{{1.0}}, w, Ts).value(); // with x–∫e cross terms

        const double p0 = 0.7, v0 = -1.3, xi0 = 0.4, u = 0.9;
        const auto   integrand = [&](double t) {
            const ColVec<3> z{p0 + v0 * t + 0.5 * u * t * t, v0 + u * t, xi0 - p0 * t};
            return (z.t() * w.Q * z)(0, 0) + 2.0 * (z.t() * w.N)(0, 0) * u + w.R(0, 0) * u * u;
        };
        const int n = 2000; // Simpson: the integrand is a quartic in t
        double    sum = integrand(0.0) + integrand(Ts);
        for (int k = 1; k < n; ++k) {
            sum += ((k % 2) != 0 ? 4.0 : 2.0) * integrand(Ts * k / n);
        }
        const double    exact = sum * Ts / (3.0 * n);
        const ColVec<3> z0{p0, v0, xi0};
        const double    discrete = (z0.t() * cost.Q * z0)(0, 0) + 2.0 * (z0.t() * cost.N)(0, 0) * u + cost.R(0, 0) * u * u;
        CHECK(discrete == doctest::Approx(exact).epsilon(1e-12));
    }

    TEST_CASE("the same continuous weights give the same continuous closed loop at 1 kHz and 10 kHz") {
        constexpr auto plant = make_continuous_plant();
        const auto     fast = design::state_feedback(plant, 1e-4, continuous_weights(), continuous_integral());
        const auto     slow = design::state_feedback(plant, 1e-3, continuous_weights(), continuous_integral());
        REQUIRE(fast.success);
        REQUIRE(slow.success);
        CHECK(fast.integral.step == 1e-4);
        CHECK(slow.integral.step == 1e-3);
        CHECK(fast.Ts == 1e-4);

        const auto   s_fast = s_plane(fast.e, 1e-4);
        const auto   s_slow = s_plane(slow.e, 1e-3);
        const double mismatch = pole_mismatch(s_slow, s_fast);
        for (size_t i = 0; i < 3; ++i) {
            MESSAGE("s at 10 kHz: " << s_fast[i] << ", at 1 kHz: " << s_slow[i]);
        }
        MESSAGE("Ts form, 1 kHz vs 10 kHz: worst relative pole gap " << mismatch);
        CHECK(mismatch < 1e-5);
        const auto   coarse = design::state_feedback(plant, 1e-2, continuous_weights(), continuous_integral()); // 100 Hz, still ~30× the loop bandwidth
        const double coarse_mismatch = pole_mismatch(s_plane(coarse.e, 1e-2), s_fast);
        MESSAGE("Ts form, 100 Hz vs 10 kHz: worst relative pole gap " << coarse_mismatch);
        CHECK(coarse_mismatch < 1e-4); // the gap shrinks as Ts²

        //! The discrete-plant form integrates with xi += Ts·e too, so the same numbers give the same loop at each rate.
        const auto discrete_plant = [&](double Ts) {
            const auto zoh = discretize(plant, Ts, DiscretizationMethod::ZOH);
            return design::state_feedback(*zoh, continuous_weights(), continuous_integral());
        };
        const auto   d_fast = discrete_plant(1e-4);
        const auto   d_slow = discrete_plant(1e-3);
        const double d_mismatch = pole_mismatch(s_plane(d_slow.e, 1e-3), s_plane(d_fast.e, 1e-4));
        MESSAGE("discrete-plant form, 1 kHz vs 10 kHz: worst relative pole gap " << d_mismatch);
        CHECK(d_mismatch < 1e-5);
    }

    TEST_CASE("it deploys constinit in float and holds the output at r against an input disturbance") {
        static constexpr auto res = design::state_feedback(make_continuous_plant(), 1e-3, continuous_weights(), continuous_integral());
        static constinit auto law = LQI{res.as<float>()};
        static_assert(res.success && res.integral.step == 1e-3);
        CHECK(law.integral.step.value() == 1e-3f);

        //! SIL: the plant itself, sampled exactly (ZOH), with a constant input disturbance.
        const auto   plant_d = *discretize(make_continuous_plant(), 1e-3, DiscretizationMethod::ZOH);
        const ColVec r{1.0};
        ColVec<2>    x{};
        for (int k = 0; k < 20000; ++k) {
            const ColVec<1> u{static_cast<double>(law.step(r.as<float>(), x.as<float>()))};
            x = plant_d.A * x + plant_d.B * (u + ColVec{0.5});
        }
        CHECK(x[0] == doctest::Approx(1.0).epsilon(1e-4));
        CHECK(damp::abs(x[1]) < 1e-4);
        //! xi = ∫e dt, so the integral term carries the disturbance alone, the feedforward the reference: −Ki·xi = −0.5.
        CHECK(static_cast<double>(law.integral.xi[0]) * res.K(0, 2) == doctest::Approx(0.5).epsilon(1e-3));
    }

    TEST_CASE("Ts form: selectors, and the rows that refuse") {
        constexpr auto plant = make_continuous_plant();
        constexpr auto by_index = design::state_feedback(plant, 1e-3, continuous_weights(), design::IntegralAction{.Q = continuous_integral().Q, .outputs = {0}});
        constexpr auto every = design::state_feedback(plant, 1e-3, continuous_weights(), continuous_integral()); // Ci = I on the one output
        static_assert(by_index.success && every.success && by_index.K == every.K);
        static_assert(design::state_feedback(plant, 1e-3, continuous_weights(), design::IntegralAction{.Q = continuous_integral().Q, .outputs = {1}}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::state_feedback(plant.as<float>(), 1e-3f, design::LQRCost{.Q = continuous_weights().Q.as<float>(), .R = 1.0f}, design::IntegralAction{.Q = static_cast<float>(continuous_integral().Q)}).success);

        //! The discrete-plant form integrates with forward Euler at the plant's Ts, as MATLAB®'s lqi does.
        CHECK(design_lqi().integral.step == make_plant().Ts);

        auto discrete = plant;
        discrete.Ts = 1e-3;
        CHECK(design::state_feedback(discrete, 1e-3, continuous_weights(), continuous_integral()).status == design::DesignStatus::invalid_sample_time);
        for (const double bad : {0.0, -1e-3, runtime_nan(), runtime_inf()}) {
            const auto refused = design::state_feedback(plant, bad, continuous_weights(), continuous_integral());
            CHECK_FALSE(refused.success);
            CHECK(refused.status == design::DesignStatus::invalid_sample_time);
        }
    }
}

namespace {
// ẋ = −x + u, y = x + D·u: a first-order plant with feedthrough, continuous and sampled (ZOH) at 0.1 s.
constexpr StateSpace<1, 1, 1, double, 1, 1> feedthrough_plant(double D, double Ts) {
    const double a = (Ts > 0.0) ? damp::exp(-Ts) : -1.0;
    const double b = (Ts > 0.0) ? 1.0 - a : 1.0;
    return {.A = Matrix<1, 1>{{a}}, .B = Matrix<1, 1>{{b}}, .C = Matrix{{1.0}}, .D = Matrix<1, 1>{{D}}, .Ts = Ts};
}

// Its LQI and LQGI at D = 0.5, whose integrated output reads the input (Ci·D ≠ 0).
constexpr design::LQRCost<1, 1>  kFedCost{.Q = 1.0, .R = 1.0};
constexpr design::IntegralAction kFedIntegral{.Q = 10.0};
constexpr auto                   kFedLqi = design::state_feedback(feedthrough_plant(0.5, 0.1), kFedCost, kFedIntegral);
constexpr auto                   kFedLqgi = design::state_feedback(feedthrough_plant(0.5, 0.1), kFedCost, design::KalmanNoise<1, 1>{.Q = 1.0, .R = 0.01}, kFedIntegral);
static_assert(kFedLqi.success && kFedLqgi.success);

/**
 * @brief A second predict with no control since the first (a missed tick) integrates nothing, and
 *        a feedforward reported between the two its feedthrough alone, −h·Ci·D·u_ff (#403)
 */
template<typename T, typename Law>
void check_second_predict(Law& law) {
    const T            h = static_cast<T>(kFedLqi.integral.step);
    const T            fed = static_cast<T>(kFedLqi.integral.Ci_u(0, 0)); // Ci·D
    const ColVec<1, T> r{T{1}};
    const ColVec<1, T> reading{static_cast<T>(0.3)};
    for (int k = 0; k < 3; ++k) {
        law.update(reading);
        const T u = law.control(r);
        law.predict();
        const T xi = law.integral.xi(0);
        law.predict();
        CHECK(within_ulps(law.integral.xi(0), xi, T{8}, h * fed * damp::abs(u))); // −h·Ci·D·u where the held error was 0
    }
    law.update(reading);
    const T u = law.control(r);
    law.predict();
    const T xi = law.integral.xi(0);
    const T ff = static_cast<T>(0.25);
    law.back_calculate(ColVec<1, T>{u + ff}, ColVec<1, T>{ff}); // a feedforward added outside the law, over the next period
    law.predict();
    CHECK(within_ulps(law.integral.xi(0), xi - (h * fed * ff), T{8}, h * fed * damp::abs(u)));
}

/**
 * @brief The command at the integrators' new ξ, reported between two predicts with no control
 *        (a missed tick), is the law's own: no clamp, so conditional integration takes the second
 *        predict's whole step, −h·Ci·D·Δu for the input it moved (#403)
 */
template<typename T, typename Law>
void check_report_between_predicts(Law& law) {
    const T            h = static_cast<T>(kFedLqi.integral.step);
    const T            fed = static_cast<T>(kFedLqi.integral.Ci_u(0, 0)); // Ci·D
    const T            du_dxi = static_cast<T>(-kFedLqi.K(0, 1));         // ∂u/∂ξ, the integrator's column of −K
    const ColVec<1, T> r{T{1}};
    const ColVec<1, T> reading{static_cast<T>(0.3)};
    for (int k = 0; k < 3; ++k) {
        law.update(reading);
        const T u = law.control(r);
        const T xi = law.integral.xi(0);
        law.predict(); // no clamp: the whole step
        const T moved = law.integral.xi(0);
        REQUIRE(moved != xi);
        const T at_xi = u + (du_dxi * (moved - xi)); // the command the law asks at the new ξ and the same state
        law.back_calculate(ColVec<1, T>{at_xi});     // the law's own command over the next period
        law.predict();
        const T step = -h * fed * (at_xi - u); // the feedthrough's move, integrated whole
        CHECK(within_ulps(law.integral.xi(0) - moved, step, T{8}, damp::abs(moved)));
    }
}
} // namespace

TEST_SUITE("LQI on a plant with feedthrough") {
    TEST_CASE("the design and the runtime integrate the same output: the deployed loop has the design's poles and y holds r") {
        for (const double D : {0.5, -2.0}) {
            const auto                   plant = feedthrough_plant(D, 0.1);
            const auto                   w = design::LQRCost<1, 1>{.Q = 1.0, .R = 1.0};
            const design::IntegralAction ia{.Q = 10.0};
            for (const bool sampled : {false, true}) {
                const auto res = sampled ? design::state_feedback(feedthrough_plant(D, 0.0), 0.1, w, ia) : design::state_feedback(plant, w, ia);
                REQUIRE(res.success);
                REQUIRE(res.is_stable());
                // Plant + to_state_space at r = 0: [x; ξ]⁺ with u = C_c ξ + D_c·[r; x].
                const auto   c = res.to_state_space();
                Matrix<2, 2> Acl{};
                Acl(0, 0) = plant.A(0, 0) + (plant.B(0, 0) * c.D(0, 1));
                Acl(0, 1) = plant.B(0, 0) * c.C(0, 0);
                Acl(1, 0) = c.B(0, 1);
                Acl(1, 1) = c.A(0, 0);
                const auto ev = mat::compute_eigenvalues(Acl);
                REQUIRE(ev.success);
                for (const auto& p : ev.values) {
                    const bool matched = (p - res.e[0]).abs() < 1e-9 || (p - res.e[1]).abs() < 1e-9;
                    CHECK(matched);
                }
                // The runtime around the plant: the output y = x + D·u, not just C·x, reaches r.
                auto   law = LQI{res};
                double x = 0.0;
                double y = 0.0;
                for (int k = 0; k < 2000; ++k) {
                    const double u = law.step(ColVec{1.0}, ColVec<1>{x});
                    y = x + (D * u);
                    x = (plant.A(0, 0) * x) + (plant.B(0, 0) * u);
                }
                CHECK(y == doctest::Approx(1.0).epsilon(1e-9));
            }
        }
    }

    TEST_CASE_TEMPLATE("a second predict with no control between integrates nothing: LQI and LQGI, the Law and ::Dense (#403)", T, float, double) {
        //! integrate() took the applied input's feedthrough off a held error it had set to 0: a
        //! second predict integrated −h·Ci·D·u, a kick by the feedthrough alone.
        Law<kFedLqi, T> lqi;
        check_second_predict<T>(lqi);
        typename Law<kFedLqi, T>::Dense lqi_dense{kFedLqi.as<T>()};
        check_second_predict<T>(lqi_dense);
        Law<kFedLqgi, T> lqgi;
        check_second_predict<T>(lqgi);
        typename Law<kFedLqgi, T>::Dense lqgi_dense{kFedLqgi.as<T>()};
        check_second_predict<T>(lqgi_dense);
    }

    TEST_CASE_TEMPLATE("the command at the new ξ reported between two predicts is no clamp: the second predict integrates its whole step, LQI and LQGI, the Law and ::Dense (#403)", T, float, double) {
        //! Conditional integration left the command asked where it was before the predict, while
        //! back-calculation moved it with ξ: back_calculate and the second predict compared the
        //! input with the command at the old ξ, read the law's own command at the new one as a
        //! clamp of ∂u/∂ξ·Δξ, and held the second step.
        Law<kFedLqi, T> lqi;
        check_report_between_predicts<T>(lqi);
        typename Law<kFedLqi, T>::Dense lqi_dense{kFedLqi.as<T>()};
        check_report_between_predicts<T>(lqi_dense);
        Law<kFedLqgi, T> lqgi;
        check_report_between_predicts<T>(lqgi);
        typename Law<kFedLqgi, T>::Dense lqgi_dense{kFedLqgi.as<T>()};
        check_report_between_predicts<T>(lqgi_dense);
    }

    TEST_CASE("a failed design is not reported stable") {
        // C = I on a double integrator, integrating the velocity: no stabilizing gain holds it.
        const StateSpace plant{.A = Matrix{{1.0, 0.1}, {0.0, 1.0}}, .B = Matrix{{0.005}, {0.1}}, .C = Matrix<2, 2>::identity(), .Ts = 0.1};
        const auto       res = design::state_feedback(plant, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::IntegralAction{.Q = 1.0, .outputs = {1}});
        CHECK_FALSE(res.success);
        CHECK_FALSE(res.is_stable());
    }
}

namespace {
//! #258: a cost takes a scalar for a 1 × 1 weight, named or inline, and an
//! index list one pair of braces as Poles{…} does ({{…}} still deduces). At namespace scope, in a
//! function template and in a generic lambda: inside a template clang deduces nothing from a
//! designated field without a guide (llvm/llvm-project#114870), and these have guides.
constexpr auto   kQ2 = diag(10.0, 1.0);
constexpr double kQ1 = 1.0;
constexpr double kR1 = 0.1;

constexpr design::LQRCost kScalarR{.Q = kQ2, .R = 0.5};
static_assert(damp::is_same_v<decltype(kScalarR), const design::LQRCost<2, 1>> && kScalarR.R(0, 0) == 0.5);
constexpr design::LQRCost kScalarRf{.Q = diag(10.0f, 1.0f), .R = 0.5f};
static_assert(damp::is_same_v<decltype(kScalarRf), const design::LQRCost<2, 1, float>> && kScalarRf.R(0, 0) == 0.5f);
constexpr design::LQRCost kScalars{.Q = kQ1, .R = kR1};
static_assert(damp::is_same_v<decltype(kScalars), const design::LQRCost<1, 1>> && kScalars.Q(0, 0) == 1.0 && kScalars.R(0, 0) == 0.1);
constexpr design::LQRCost kScalarsN{.Q = 1.0f, .R = 0.5f, .N = 0.25f};
static_assert(damp::is_same_v<decltype(kScalarsN), const design::LQRCost<1, 1, float>> && kScalarsN.N(0, 0) == 0.25f);
constexpr design::LQRCost kIntegers{.Q = 1, .R = 2}; // Q gives the scalar, an integer's double, as a Matrix literal's
static_assert(damp::is_same_v<decltype(kIntegers), const design::LQRCost<1, 1>> && kIntegers.R(0, 0) == 2.0);
constexpr design::LQRCost kScalarQ{.Q = 1.0, .R = diag(1.0, 2.0), .N = Matrix{{0.1, 0.2}}};
static_assert(damp::is_same_v<decltype(kScalarQ), const design::LQRCost<1, 2>> && kScalarQ.N(0, 1) == 0.2);
constexpr design::LQRCost kScalarRN{.Q = kQ2, .R = 0.5, .N = {{0.1}, {0.2}}};
static_assert(damp::is_same_v<decltype(kScalarRN), const design::LQRCost<2, 1>> && kScalarRN.N(1, 0) == 0.2);

//! 0.4.0's spellings, which went through the aggregate's own deduction, deduce as they did: a
//! guide reads the fields in order, so R is told from N by its shape.
constexpr design::LQRCost kRowR{.Q = kQ2, .R = {{0.5}}};
static_assert(damp::is_same_v<decltype(kRowR), const design::LQRCost<2, 1>> && kRowR.R(0, 0) == 0.5);
constexpr design::LQRCost kNoR{.Q = kQ2, .N = Matrix{{0.1}, {0.2}}};
static_assert(damp::is_same_v<decltype(kNoR), const design::LQRCost<2, 1>> && kNoR.R(0, 0) == 0.0 && kNoR.N(1, 0) == 0.2);
constexpr design::LQRCost kNoRBraced{.Q = kQ2, .N = {{0.1}, {0.2}}};
static_assert(damp::is_same_v<decltype(kNoRBraced), const design::LQRCost<2, 1>> && kNoRBraced.N(1, 0) == 0.2);
constexpr design::LQRCost kNoQ{.R = diag(1.0, 2.0), .N = Matrix<3, 2>{}};
static_assert(damp::is_same_v<decltype(kNoQ), const design::LQRCost<3, 2>> && kNoQ.Q(0, 0) == 0.0 && kNoQ.R(1, 1) == 2.0);
constexpr design::LQRCost kSquareNoR{.Q = kQ2, .N = kQ2};
static_assert(damp::is_same_v<decltype(kSquareNoR), const design::LQRCost<2, 2>> && kSquareNoR.R(0, 0) == 0.0 && kSquareNoR.N(0, 0) == 10.0);
constexpr design::LQRCost kAllBraced{.Q = kQ2, .R = {{0.5}}, .N = {{0.1}, {0.2}}};
static_assert(damp::is_same_v<decltype(kAllBraced), const design::LQRCost<2, 1>>);

//! A lone weight, Q or R, is square either way, and a guide cannot tell which: it sizes both
//! (NX = NU), and the field named takes it.
constexpr design::LQRCost kLoneR{.R = diag(1.0, 2.0)};
static_assert(damp::is_same_v<decltype(kLoneR), const design::LQRCost<2, 2>> && kLoneR.R(1, 1) == 2.0 && kLoneR.Q == Matrix<2, 2>{});
constexpr design::LQRCost kLoneQ{.Q = kQ2};
static_assert(damp::is_same_v<decltype(kLoneQ), const design::LQRCost<2, 2>> && kLoneQ.Q(0, 0) == 10.0 && kLoneQ.R == Matrix<2, 2>{});
constexpr design::LQRCost kLoneScalar{.R = 0.5f};
static_assert(damp::is_same_v<decltype(kLoneScalar), const design::LQRCost<1, 1, float>> && kLoneScalar.R(0, 0) == 0.5f && kLoneScalar.Q(0, 0) == 0.0f);

//! The index lists, one pair of braces or two: the count from the list, a single index one output.
static_assert(damp::is_same_v<decltype(design::TrackedOutputs{0, 2}), design::TrackedOutputs<2>> && damp::is_same_v<decltype(design::TrackedOutputs{{0, 2}}), design::TrackedOutputs<2>>);
constexpr design::TrackedOutputs kOne{2};
static_assert(damp::is_same_v<decltype(kOne), const design::TrackedOutputs<1>> && kOne.outputs[0] == 2);
constexpr design::TrackedOutputs kTwo{0, 2};
static_assert(kTwo.outputs[0] == 0 && kTwo.outputs[1] == 2 && damp::is_same_v<decltype(design::TrackedOutputs{kTwo}), design::TrackedOutputs<2>>); // a copy is a copy
static_assert(damp::is_same_v<decltype(design::TrackedOutputs{.outputs = {1}}), design::TrackedOutputs<1>> && damp::is_same_v<decltype(design::TrackedOutputs{}), design::TrackedOutputs<0>>);
constexpr design::InputDisturbance kHeldTwo{{0, 2}};
static_assert(damp::is_same_v<decltype(kHeldTwo), const design::InputDisturbance<2>> && kHeldTwo.outputs[1] == 2);

//! One pair of braces on a disturbance model, tested in a requirement: clang's -Wmissing-braces warns on that spelling itself.
template<size_t... I>
concept BareListDeduces = requires {
    requires damp::is_same_v<decltype(design::InputDisturbance{I...}), design::InputDisturbance<sizeof...(I)>>;
    requires damp::is_same_v<decltype(design::OutputDisturbance{I...}), design::OutputDisturbance<sizeof...(I)>>;
    requires damp::is_same_v<decltype(design::PlantDisturbance{I...}), design::PlantDisturbance<sizeof...(I)>>;
};
static_assert(BareListDeduces<1> && BareListDeduces<0, 2>);
static_assert(damp::is_same_v<decltype(design::InputDisturbance{{0, 2}}), design::InputDisturbance<2>> && damp::is_same_v<decltype(design::OutputDisturbance{{1}}), design::OutputDisturbance<1>>);

template<typename T>
constexpr bool weights_and_lists_deduce_in_a_template() {
    constexpr design::LQRCost          outside{.Q = kQ2, .R = 0.5};     // a constant declared outside the template
    constexpr design::LQRCost          literal{.Q = kQ1, .R = kR1};     // scalars declared outside
    constexpr design::LQRCost          scalars{.Q = T{1}, .R = T{0.5}}; // the template's own scalar
    constexpr design::LQRCost          matrix{.Q = diag(T{10}, T{1}), .R = T{0.5}, .N = {{T{0}}, {T{0}}}};
    constexpr design::TrackedOutputs   tracked{0, 2};
    constexpr design::TrackedOutputs   braced{{0, 2}};
    constexpr design::InputDisturbance held{{1}};
    constexpr design::LQRCost          lone{.R = kQ2}; // a lone weight sizes both
    return damp::is_same_v<decltype(outside), const design::LQRCost<2, 1>> && damp::is_same_v<decltype(literal), const design::LQRCost<1, 1>> && damp::is_same_v<decltype(scalars), const design::LQRCost<1, 1, T>> && damp::is_same_v<decltype(matrix), const design::LQRCost<2, 1, T>> && damp::is_same_v<decltype(tracked), const design::TrackedOutputs<2>> && damp::is_same_v<decltype(braced), const design::TrackedOutputs<2>> && damp::is_same_v<decltype(held), const design::InputDisturbance<1>> && damp::is_same_v<decltype(lone), const design::LQRCost<2, 2>> && tracked.outputs[1] == 2;
}
static_assert(weights_and_lists_deduce_in_a_template<float>() && weights_and_lists_deduce_in_a_template<double>());

constexpr auto kDeducesInALambda = [](auto zero) {
    using T = decltype(zero);
    constexpr design::LQRCost        outside{.Q = kQ2, .R = 0.5};
    constexpr design::LQRCost        scalars{.Q = T{1}, .R = T{0.5}};
    constexpr design::TrackedOutputs tracked{0, 2};
    return damp::is_same_v<decltype(outside), const design::LQRCost<2, 1>> && damp::is_same_v<decltype(scalars), const design::LQRCost<1, 1, T>> && damp::is_same_v<decltype(tracked), const design::TrackedOutputs<2>>;
};
static_assert(kDeducesInALambda(0.0f) && kDeducesInALambda(0.0));

//! IntegralAction's spelling for a template (#547): clang deduces nothing there from a literal `.Q`
//! (llvm/llvm-project#114870), so the option is declared outside it, `.paired_inputs` and all, and
//! passed in; a `.Q` that depends on the template deduces where it is.
constexpr design::IntegralAction kPairedOutside{.Q = 80.0, .paired_inputs = {0}};
static_assert(kPairedOutside.NI == 1 && kPairedOutside.paired == 1 && kPairedOutside.paired_inputs[0] == 0);
template<typename T>
constexpr bool paired_integral_in_a_template(T q) {
    constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {-1.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
    const auto           outside = design::state_feedback(plant, 0.01, design::LQRCost{.Q = diag(10.0, 1.0), .R = 1.0}, kPairedOutside);
    const auto           dependent = design::state_feedback(plant, 0.01, design::LQRCost{.Q = diag(10.0, 1.0), .R = 1.0}, design::IntegralAction{.Q = q, .paired_inputs = {0}});
    return outside.success && dependent.success && outside.K == dependent.K;
}
static_assert(paired_integral_in_a_template(80.0));

//! With .integral_max alone, its type is named with design::Unset for the .Q left out, in a template too,
//! where clang deduces nothing from the literal.
static_assert(damp::is_same_v<decltype(design::IntegralAction{.integral_max = 0.004}), design::IntegralAction<design::Unset, 0, double>>);
template<typename T>
constexpr bool tolerance_integral_in_a_template(T x_max) {
    constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {-1.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
    const auto           named = design::state_feedback(plant, 0.01, design::LQRCost{.Q = diag(10.0, 1.0), .R = 1.0}, design::IntegralAction<design::Unset, 0, double>{.integral_max = 0.125});
    const auto           deduced = design::state_feedback(plant, 0.01, design::LQRCost{.Q = diag(10.0, 1.0), .R = 1.0}, design::IntegralAction{.integral_max = x_max});
    return named.success && deduced.success && named.K == deduced.K;
}
static_assert(tolerance_integral_in_a_template(0.125));
} // namespace

TEST_CASE("LQRCost, ActuatorLimits, StateLimits, TrackedOutputs, the disturbance models and IntegralAction take their sizes from the fields they set") {
    using design::IntegralAction;
    using design::LQRCost;
    //! The sizes from Q and R; one input's R a scalar, or braced.
    constexpr LQRCost lq{.Q = diag(1.0, 0.1), .R = {0.5}};
    static_assert(damp::is_same_v<decltype(lq), const LQRCost<2, 1>>);
    constexpr LQRCost lq_mimo{.Q = diag(1.0, 0.1, 2.0), .R = diag(0.5, 0.5)};
    static_assert(damp::is_same_v<decltype(lq_mimo), const LQRCost<3, 2>>);
    constexpr LQRCost lq_float{.Q = diag(1.0f, 0.1f), .R = {0.5f}};
    static_assert(damp::is_same_v<decltype(lq_float), const LQRCost<2, 1, float>>);

    //! The limits: the braces give an ActuatorLimits its inputs, and a StateLimits and TrackedOutputs their lengths, from their lists.
    constexpr design::ActuatorLimits clamped{.lower = {-12.0}, .upper = {12.0}};
    static_assert(damp::is_same_v<decltype(clamped), const design::ActuatorLimits<1>>);
    constexpr design::ActuatorLimits two{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}};
    static_assert(damp::is_same_v<decltype(two), const design::ActuatorLimits<2>>);
    constexpr design::StateLimits limited{.states = {1}, .outer = {0, 2}, .lower = -0.2, .upper = 0.2};
    static_assert(damp::is_same_v<decltype(limited), const design::StateLimits<1, double, 2>> && limited.states[0] == 1 && limited.outer[1] == 2);
    static_assert(damp::is_same_v<decltype(design::TrackedOutputs{{0, 2}}), design::TrackedOutputs<2>> && damp::is_same_v<decltype(design::TrackedOutputs{}), design::TrackedOutputs<0>>);
    static_assert(damp::is_same_v<decltype(design::InputDisturbance{{0, 2}}), design::InputDisturbance<2>> && damp::is_same_v<decltype(design::OutputDisturbance{}), design::OutputDisturbance<0>>);
    static_assert(damp::is_same_v<decltype(design::PlantDisturbance{{1}}), design::PlantDisturbance<1>>);
    constexpr design::CustomDisturbance load{.Bd = Matrix{{0.0}, {1.0}}, .Cd = Matrix{{0.0}}, .outputs = {0}};
    static_assert(damp::is_same_v<decltype(load), const design::CustomDisturbance<2, 1, 1, 1>> && load.outputs[0] == 0);
    static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = Matrix{{0.0}, {1.0}}, .Cd = Matrix{{0.0}}}), design::CustomDisturbance<2, 1, 1>>);
    static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = Matrix{{0.0}, {1.0}}, .outputs = {0}}), design::CustomDisturbance<2, 0, 1, 1>>); // C_d left out
    constexpr LQRCost positional{diag(1.0, 0.1), Matrix<1, 1>{0.5}};
    static_assert(damp::is_same_v<decltype(positional), const LQRCost<2, 1>>);

    //! The integrators are Q's: one for a scalar, NI for an NI × NI Matrix; the fields it sizes are braced.
    constexpr LQRCost        lqi{.Q = diag(10.0, 1.0), .R = {1.0}};
    constexpr IntegralAction ia{.Q = 80.0};
    static_assert(damp::is_same_v<decltype(ia), const IntegralAction<double>> && ia.NI == 1 && ia.Q == 80.0);
    static_assert(ia.listed == 0); // no list: every output
    constexpr IntegralAction picked{.Q = 80.0, .outputs = {1}};
    static_assert(damp::is_same_v<decltype(picked), const IntegralAction<double, 1>> && picked.outputs[0] == 1); // the list's length from its braces
    constexpr LQRCost        lqi_two{.Q = diag(10.0, 1.0), .R = diag(1.0, 1.0)};
    constexpr IntegralAction ia_two{.Q = diag(80.0, 80.0)};
    static_assert(damp::is_same_v<decltype(lqi_two), const LQRCost<2, 2>> && damp::is_same_v<decltype(ia_two), const IntegralAction<Matrix<2, 2>>> && ia_two.NI == 2);

    //! The deduced config and action design as the spelled ones.
    constexpr StateSpace plant{.A = {{0.0, 1.0}, {-1.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
    constexpr auto       by_deduced = design::state_feedback(plant, 0.01, lqi, ia, design::AntiWindup{.tracking_time = 0.5});
    constexpr auto       by_spelled = design::state_feedback(plant, 0.01, LQRCost<2, 1>{.Q = diag(10.0, 1.0), .R = 1.0}, IntegralAction<double>{.Q = 80.0}, design::AntiWindup{.tracking_time = 0.5});
    static_assert(by_deduced.success && by_deduced.K == by_spelled.K);

    //! The tick forms' argument types by name (#547): x_ref a State, the plant's; m a Measurement,
    //! the state on a measured state and the readings through a filter; u a Command.
    using Measured = decltype(StateFeedback{by_deduced});
    using Filtered = decltype(StateFeedback{design::state_feedback(plant, 0.01, lqi, design::ObserverPoles{0.5, 0.55}, ia)});
    static_assert(damp::is_same_v<Measured::State, ColVec<2>> && damp::is_same_v<Measured::Measurement, ColVec<2>> && damp::is_same_v<Measured::Command, double>);
    static_assert(damp::is_same_v<Filtered::State, ColVec<2>> && damp::is_same_v<Filtered::Measurement, ColVec<1>> && damp::is_same_v<Filtered::Command, double>);

    //! Named with a scalar R, the cost designs as the same cost inline (#258).
    constexpr auto named_scalar = design::state_feedback(plant, 0.01, kScalarR);
    constexpr auto inline_scalar = design::state_feedback(plant, 0.01, design::LQRCost{.Q = kQ2, .R = 0.5});
    static_assert(named_scalar.success && named_scalar.K == inline_scalar.K);
}

TEST_CASE("a lone R sizes Q too: the cost of a plant with as many states as inputs, Q zero") {
    //! Nothing weighs the states of a stable plant, so the gain is zero: the cheapest input is none.
    const StateSpace plant{.A = Matrix{{0.8, 0.0}, {0.0, 0.5}}, .B = Matrix<2, 2>::identity(), .C = Matrix{{1.0, 1.0}}, .Ts = 0.1};
    const auto       lone = design::state_feedback(plant, design::LQRCost{.R = diag(1.0, 2.0)});
    const auto       spelled = design::state_feedback(plant, design::LQRCost<2, 2>{.R = diag(1.0, 2.0)});
    static_assert(std::is_same_v<decltype(lone), decltype(spelled)>);
    REQUIRE(lone.success);
    CHECK(lone.K.norm() <= 1e-12);
    CHECK(spelled.K.norm() <= 1e-12);
    //! Q alone leaves R zero: cheap control on a discrete plant, here deadbeat with B = I, K = A (#485),
    //! and refused on a continuous plant's gain, which divides by R.
    const auto cheap = design::state_feedback(plant, design::LQRCost{.Q = Matrix<2, 2>::identity()});
    REQUIRE(cheap.success);
    CHECK((cheap.K - plant.A).norm() <= 1e-12);
    const StateSpace continuous{.A = Matrix{{-0.8, 0.0}, {0.0, -0.5}}, .B = Matrix<2, 2>::identity(), .C = Matrix{{1.0, 1.0}}};
    CHECK(design::state_feedback(continuous, design::LQRCost{.Q = Matrix<2, 2>::identity()}).status == design::DesignStatus::bad_weights);
}

// The reference's feedforward beside the integrators (#391): SetpointWeights::b.
namespace {

/** @brief The motor's speed (a pole at 1 rad/s) and its angle: two outputs, one input, the angle tracked. */
constexpr StateSpace kServo{.A = Matrix{{-1.0, 0.0}, {1.0, 0.0}}, .B = ColVec{1.0, 0.0}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr double     kTsServo = 0.02;
constexpr auto       kServoCost = design::LQRCost{.Q = Matrix{{1.0, 0.0}, {0.0, 20.0}}, .R = 1.0};

consteval auto servo(double weight) {
    return design::state_feedback(kServo, kTsServo, kServoCost, design::IntegralAction{.Q = 10.0, .outputs = {1}}, design::SetpointWeights{.b = weight});
}

/** @brief The angle after @p n ticks of @p law at r = 1 with a load @p d on the input. */
template<typename T, typename Law>
double settle(Law& law, int n, double d) {
    const auto plant = discretize(kServo, kTsServo).sys;
    ColVec<2>  x{};
    for (int k = 0; k < n; ++k) {
        const T u = law.step(ColVec<1, T>{T{1}}, ColVec<2, T>(x.as<T>()));
        x = plant.A * x + plant.B * ColVec<1>{static_cast<double>(u) + d};
    }
    return x(1);
}

} // namespace

TEST_SUITE("LQI reference feedforward") {
    TEST_CASE_TEMPLATE("the first command is the weight's share of the feedforward, and any weight is offset-free", T, double, float) {
        const T tol = T{16} * eps<T>();
        for (const double w : {0.0, 0.4, 1.0}) {
            CAPTURE(w);
            const auto res = design::state_feedback(kServo, kTsServo, kServoCost, design::IntegralAction<double, 1>{.Q = 10.0, .outputs = {1}}, design::SetpointWeights{.b = w}).as<T>();
            REQUIRE(res.success);
            LQI        law{res};
            const T    full = res.K(0, 1); // the plant integrates: x_t = [0; r], u_t = 0, so N = K_theta
            const auto u = law.step(ColVec<1, T>{T{1}}, ColVec<2, T>{});
            CHECK(damp::abs(u - static_cast<T>(w) * full) <= tol * full);
            LQI run{res};
            CHECK(settle<T>(run, 2000, 0.5) == doctest::Approx(1.0).epsilon(1e-3)); // the load is the integrators'
        }
    }

    TEST_CASE("without a load the default reaches y_ref with nothing left in the integrators but the transient") {
        const auto   res = servo(1.0);
        const auto   lqi = servo(0.0);
        LQI          law{res};
        LQI          alone{lqi};
        const double y = settle<double>(law, 60, 0.0); // 1.2 s
        const double y0 = settle<double>(alone, 60, 0.0);
        CHECK(damp::abs(1.0 - y) < 0.5 * damp::abs(1.0 - y0));
        CHECK(res.K(0, 1) == lqi.K(0, 1)); // the loop is the same
        CHECK(settle<double>(law, 2000, 0.0) == doctest::Approx(1.0).epsilon(1e-9));
    }

    TEST_CASE_TEMPLATE("weight 0 is u = -K [x; xi], MATLAB's lqi, tick for tick", T, double, float) {
        const auto   res = servo(0.0).as<T>();
        LQI          law{res};
        const auto   plant = damp::as<T>(discretize(kServo, kTsServo).sys);
        ColVec<2, T> x{};
        T            xi{0};
        for (int k = 0; k < 200; ++k) {
            const auto u = law.step(ColVec<1, T>{T{1}}, x);
            const T    by_hand = -((res.K(0, 0) * x(0)) + (res.K(0, 1) * x(1)) + (res.K(0, 2) * xi));
            REQUIRE(damp::abs(u - by_hand) <= T{32} * eps<T>() * (damp::abs(res.K(0, 0) * x(0)) + damp::abs(res.K(0, 1) * x(1)) + damp::abs(res.K(0, 2) * xi) + T{1}));
            xi += static_cast<T>(kTsServo) * (T{1} - x(1));
            x = plant.A * x + plant.B * ColVec<1, T>{u};
        }
    }

    TEST_CASE("the tracked outputs are listed in a TrackedOutputs or in the IntegralAction, the same law") {
        constexpr auto a = servo(1.0);
        constexpr auto b = design::state_feedback(kServo, kTsServo, kServoCost, design::TrackedOutputs{{1}}, design::IntegralAction{.Q = 10.0});
        static_assert(b.success);
        CHECK(a.K == b.K);
        CHECK(a.target.target_y_ref == b.target.target_y_ref);
        CHECK(a.integral.Ci == b.integral.Ci);
    }

    TEST_CASE("to_state_space steps the command by the feedforward") {
        for (const double w : {0.0, 0.4, 1.0}) {
            const auto res = design::state_feedback(kServo, kTsServo, kServoCost, design::IntegralAction{.Q = 10.0, .outputs = {1}}, design::SetpointWeights{.b = w});
            const auto ss = res.to_state_space();
            LQI        law{res};
            const auto plant = discretize(kServo, kTsServo).sys;
            ColVec<2>  x{0.1, -0.2};
            ColVec<1>  xc{};
            for (int k = 0; k < 50; ++k) {
                const ColVec<3> in{1.0, x(0), x(1)};
                const double    u = law.step(ColVec{1.0}, x);
                REQUIRE(damp::abs(u - (ss.C * xc + ss.D * in)(0)) <= 1e-12);
                xc = ss.A * xc + ss.B * in;
                x = plant.A * x + plant.B * ColVec{u};
            }
        }
    }

    TEST_CASE_TEMPLATE("about a far operating point the law is the hand-offset one", T, double, float) {
        constexpr double kFarX = 4096.0;
        constexpr auto   op = design::OperatingPoint{.x = {0.0, kFarX}, .u = {0.0}, .y = {0.0, kFarX}};
        for (const double w : {0.4, 1.0}) {
            const auto    about = damp::as<T>(design::state_feedback(kServo, kTsServo, kServoCost, design::IntegralAction<double, 1>{.Q = 10.0, .outputs = {1}}, design::SetpointWeights{.b = w}, op));
            const auto    hand = damp::as<T>(design::state_feedback(kServo, kTsServo, kServoCost, design::IntegralAction<double, 1>{.Q = 10.0, .outputs = {1}}, design::SetpointWeights{.b = w}));
            const auto    filtered = damp::as<T>(design::state_feedback(kServo, kTsServo, kServoCost, design::ObserverPoles{0.5, 0.55}, design::IntegralAction<double, 1>{.Q = 10.0, .outputs = {1}}, design::SetpointWeights{.b = w}, op));
            const auto    filtered_hand = damp::as<T>(design::state_feedback(kServo, kTsServo, kServoCost, design::ObserverPoles{0.5, 0.55}, design::IntegralAction<double, 1>{.Q = 10.0, .outputs = {1}}, design::SetpointWeights{.b = w}));
            StateFeedback law{about};
            StateFeedback dev{hand};
            StateFeedback flaw{filtered};
            StateFeedback fdev{filtered_hand};
            for (int k = 0; k < 100; ++k) {
                volatile T         y = static_cast<T>(kFarX) + static_cast<T>(k) / T{128}; // exact in float, as a sensor hands it over
                volatile T         r = static_cast<T>(kFarX) + T{1};
                const T            dy = static_cast<T>(k) / T{128};
                const auto         tol = T{64} * eps<T>() * T{100};
                const ColVec<2, T> m{T{0.25}, y};
                const ColVec<2, T> dm{T{0.25}, dy};
                REQUIRE(damp::abs(law.step(ColVec<1, T>{r}, m) - dev.step(ColVec<1, T>{T{1}}, dm)) <= tol);
                REQUIRE(damp::abs(flaw.step(ColVec<1, T>{r}, m) - fdev.step(ColVec<1, T>{T{1}}, dm)) <= tol);
            }
            // the point moves with set_operating_point: the same commands about the new one
            StateFeedback moved{about};
            StateFeedback still{hand};
            REQUIRE(moved.set_operating_point(design::OperatingPoint{.x = {0.0, 512.0}, .u = {0.0}, .y = {0.0, 512.0}}));
            CHECK(damp::abs(moved.step(ColVec<1, T>{T{513}}, ColVec<2, T>{T{0}, T{512}}) - still.step(ColVec<1, T>{T{1}}, ColVec<2, T>{})) <= T{64} * eps<T>() * T{100});
        }
    }

    TEST_CASE_TEMPLATE("on a plant that is an integrator the weight is a PID's b, at 0, 1, and between (#701)", T, double, float) {
        //! u* is 0 there, so the law is K_x·(b·r − y) beside the integral. The PID's integral takes this
        //! tick's error, h·K_i·e of it in the command at once, which its K_p and b leave out by hand.
        constexpr StateSpace drive{.A = Matrix{{0.0}}, .B = Matrix{{2.0}}, .C = Matrix{{1.0}}};
        for (const double b : {0.0, 0.4, 1.0}) {
            CAPTURE(b);
            const auto res = design::state_feedback(drive, kTsServo, design::LQRCost{.Q = 1.0, .R = 0.1}, kFedIntegral, design::SetpointWeights{.b = b});
            REQUIRE(res.success);
            const double Ki = -res.K(0, 1);
            const double Kp = res.K(0, 0) - (Ki * kTsServo);
            const auto   pi = design::pid(design::Parallel{.Kp = Kp, .Ki = Ki}, kTsServo, design::SetpointWeights{.b = ((b * res.K(0, 0)) - (Ki * kTsServo)) / Kp});
            REQUIRE(pi.success);
            LQI          lqi{damp::as<T>(res)};
            PIController pid{damp::as<T>(pi)};
            T            y{0};
            for (int k = 0; k < 500; ++k) {
                const T r = (k < 250) ? T{1} : T{-0.5};
                const T u = lqi.step(r, y);
                CHECK(within_ulps(u, pid.step(r, y), T{256}, T{4}));
                y = y + (static_cast<T>(2.0 * kTsServo) * u);
            }
            CHECK(damp::abs(y + T{0.5}) < static_cast<T>(0.05));
        }
    }

    TEST_CASE("a weight the design fixes costs a Law no RAM, and 0 none on its Tunable either") {
        static constexpr auto one = servo(1.0);
        static constexpr auto zero = servo(0.0);
        static constexpr auto half = servo(0.5);
        static_assert(sizeof(Law<one, float>) == sizeof(Law<zero, float>));
        static_assert(sizeof(Law<half, float>) == sizeof(Law<zero, float>));
        static_assert(sizeof(Law<zero, float>::Tunable) < sizeof(Law<one, float>::Tunable));
        Law<half, float>          law{};
        LQI                       dense{half.as<float>()};
        Law<zero, float>::Tunable tunable{};
        CHECK(law.step(ColVec{1.0F}, ColVec{0.0F, 0.0F}) == doctest::Approx(dense.step(ColVec{1.0F}, ColVec{0.0F, 0.0F})));
        CHECK_FALSE(tunable.set_gains(one)); // the Law holds no feedforward to take it into
        CHECK(tunable.set_gains(zero));
    }

    TEST_CASE("a weight that is not finite is refused") {
        for (const double bad : {damp::test::runtime_inf(), damp::test::runtime_nan()}) {
            const auto res = design::state_feedback(kServo, kTsServo, kServoCost, design::IntegralAction{.Q = 10.0, .outputs = {1}}, design::SetpointWeights{.b = bad});
            CHECK(res.status == design::DesignStatus::invalid_parameter);
        }
    }

    TEST_CASE_TEMPLATE("an InputDisturbance follows a TrackedOutputs on a tall plant, and reaches y_ref under a load", T, double, float) {
        const auto res = damp::as<T>(design::state_feedback(
            kServo, kTsServo, kServoCost, design::KalmanNoise{.Q = Matrix{{1e-2, 0.0}, {0.0, 1e-4}}, .R = Matrix{{1e-4, 0.0}, {0.0, 1e-4}}}, design::TrackedOutputs{{1}},
            design::InputDisturbance{.walk = Matrix{{1e-1}}}
        ));
        REQUIRE(res.success);
        StateFeedback law{res};
        CHECK(settle<T>(law, 2000, 0.5) == doctest::Approx(1.0).epsilon(1e-3));
    }
}

// Integrators on some of the tracked outputs, alone and beside a disturbance model on others (#391)

namespace {

constexpr double kTsPair = 0.05;

/** @brief Two coupled lags, each input on both, output 0 with a feedthrough. */
constexpr StateSpace kPair{
    .A = Matrix{{-1.0, 0.2}, {0.1, -0.5}},
    .B = Matrix{{1.0, 0.3}, {0.2, 0.8}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
    .D = Matrix{{0.05, 0.0}, {0.0, 0.0}},
};
constexpr design::LQRCost          kPairCost{.Q = Matrix{{4.0, 0.0}, {0.0, 4.0}}, .R = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr design::KalmanNoise      kPairNoise{.Q = Matrix{{1e-2, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-3, 0.0}, {0.0, 1e-3}}};
constexpr design::InputDisturbance kPairLoad{.outputs = {1}, .walk = Matrix{{0.1, 0.0}, {0.0, 0.1}}};

constexpr auto paired(const auto&... opts) {
    return design::state_feedback(kPair, kTsPair, kPairCost, opts...);
}

/** @brief The outputs @p law settles at for @p r with @p load on the inputs; it reads y through a filter, else x. */
template<typename T, typename L>
ColVec<2, T> settled(L& law, const ColVec<2, T>& r, const ColVec<2, T>& load, int ticks = 1500) {
    const auto   plant = damp::as<T>(discretize(kPair, kTsPair).sys);
    ColVec<2, T> x{};
    ColVec<2, T> u{};
    for (int k = 0; k < ticks; ++k) {
        const ColVec<2, T> y = plant.C * x + plant.D * (u + load);
        if constexpr (requires { law.state_estimate(); }) {
            u = law.step(r, y);
        } else {
            u = law.step(r, x);
        }
        x = plant.A * x + plant.B * (u + load);
    }
    return ColVec<2, T>(plant.C * x + plant.D * (u + load));
}

constexpr auto kFirstIntegrated = paired(design::TrackedOutputs{{0, 1}}, design::IntegralAction<double, 1>{.Q = 5.0, .outputs = {0}});
constexpr auto kFirstIntegratedFiltered = paired(kPairNoise, design::TrackedOutputs{{0, 1}}, design::IntegralAction<double, 1>{.Q = 5.0, .outputs = {0}});
constexpr auto kShared = paired(kPairNoise, design::TrackedOutputs{{0, 1}}, design::IntegralAction<double, 1>{.Q = 5.0, .outputs = {0}}, kPairLoad);
static_assert(kFirstIntegrated.success && kFirstIntegratedFiltered.success && kShared.success);

/** @brief The fixed, tunable and dense laws of @p kRes run one tick, its to_state_space()'s. */
template<const auto& kRes, typename T>
void runs_one_law() {
    Law<kRes, T>                   fixed{};
    typename Law<kRes, T>::Tunable tunable{};
    typename Law<kRes, T>::Dense   dense{kRes};
    StateFeedback                  wide{kRes};
    const auto                     ss = kRes.to_state_space();
    auto                           xc = ColVec<decltype(ss.A)::rows()>{};
    for (int k = 0; k < 60; ++k) {
        const ColVec<2, T> r{T{1}, (k < 30) ? T{0.5} : T{-0.5}};
        const ColVec<2, T> m{static_cast<T>(k) / T{128}, T{0.25}};
        const auto         u = fixed.step(r, m);
        const auto         v = wide.step(damp::as<double>(r), damp::as<double>(m));
        const ColVec<4>    in{double(r(0)), double(r(1)), double(m(0)), double(m(1))};
        const ColVec<2>    w = ss.C * xc + ss.D * in;
        xc = ss.A * xc + ss.B * in;
        REQUIRE((u - tunable.step(r, m)).norm() <= T{512} * eps<T>());
        REQUIRE((u - dense.step(r, m)).norm() <= T{512} * eps<T>());
        REQUIRE((v - w).norm() <= 1e-11);
    }
}

} // namespace

TEST_SUITE("Integrators on a share of the tracked outputs") {
    TEST_CASE_TEMPLATE("the integrated output loses its offset under a load, the one in feedforward alone keeps it", T, double, float) {
        const T            tol = damp::is_same_v<T, float> ? static_cast<T>(2e-5) : static_cast<T>(1e-9);
        const ColVec<2, T> r{T{1}, T{-0.5}};
        const ColVec<2, T> load{T{0}, T{0.5}};
        const auto         check = [&](const auto& res) {
            StateFeedback free{damp::as<T>(res)};
            const auto    y0 = settled<T>(free, r, {});
            CHECK(damp::abs(y0(0) - r(0)) <= tol);
            CHECK(damp::abs(y0(1) - r(1)) <= tol);
            StateFeedback loaded{damp::as<T>(res)};
            const auto    y = settled<T>(loaded, r, load);
            CHECK(damp::abs(y(0) - r(0)) <= tol);
            CHECK(damp::abs(y(1) - r(1)) > T{0.0625});
        };
        check(kFirstIntegrated);
        check(kFirstIntegratedFiltered);
    }

    TEST_CASE_TEMPLATE("beside a disturbance model on the other output, neither keeps an offset", T, double, float) {
        const T            tol = damp::is_same_v<T, float> ? static_cast<T>(2e-5) : static_cast<T>(1e-9);
        const ColVec<2, T> r{T{1}, T{-0.5}};
        Law<kShared, T>    law{};
        for (const auto& load : {ColVec<2, T>{T{0}, T{0.5}}, ColVec<2, T>{T{-0.75}, T{0.5}}}) {
            const auto y = settled<T>(law, r, load);
            CHECK(damp::abs(y(0) - r(0)) <= tol);
            CHECK(damp::abs(y(1) - r(1)) <= tol);
            CHECK(damp::abs(law.disturbance_estimate()(0) - load(0)) <= T{10} * tol); // d̂ takes the load, the integrators nothing
            law = Law<kShared, T>{};
        }
        // the loop closes, its poles inside the unit circle (a reading with D = 0: close_loop takes no feedthrough)
        StateSpace strict = kPair;
        strict.D = {};
        CHECK(design::close_loop(strict, design::state_feedback(strict, kTsPair, kPairCost, kPairNoise, design::TrackedOutputs{{0, 1}}, design::IntegralAction<double, 1>{.Q = 5.0, .outputs = {0}}, kPairLoad)).success);
        // a plant that is not the model: the integrators take what the model misses on theirs
        const auto   wrong = damp::as<T>(discretize(kPair, kTsPair).sys);
        ColVec<2, T> x{};
        ColVec<2, T> u{};
        for (int k = 0; k < 3000; ++k) {
            u = law.step(r, ColVec<2, T>(wrong.C * x + wrong.D * u));
            x = wrong.A * x + wrong.B * ColVec<2, T>{u(0) * T{0.75}, u(1) * T{1.25}};
        }
        CHECK(damp::abs((wrong.C * x + wrong.D * u)(0) - r(0)) <= T{10} * tol);
    }

    TEST_CASE_TEMPLATE("every tracked output settles at y_ref at any weight, the ones not integrated too", T, double, float) {
        //! One integrator supplies the withheld feedforward along its own gain only: taken off in another
        //! direction, it moved the output tracked in feedforward alone (1.71 for y_ref = 1 at weight 0).
        const T            tol = damp::is_same_v<T, float> ? static_cast<T>(2e-5) : static_cast<T>(1e-9);
        const ColVec<2, T> r{T{1}, T{-0.5}};
        const auto         check = [&](const auto& res, const ColVec<2, T>& load) {
            REQUIRE(res.success);
            StateFeedback law{damp::as<T>(res)};
            const auto    y = settled<T>(law, r, load);
            CHECK(damp::abs(y(0) - r(0)) <= tol);
            CHECK(damp::abs(y(1) - r(1)) <= tol);
        };
        const design::TrackedOutputs both{{0, 1}};
        for (const double w : {0.0, 0.5, 1.0}) {
            CAPTURE(w);
            const design::SetpointWeights share{.b = w};
            for (const size_t i : {size_t{0}, size_t{1}}) {
                CAPTURE(i);
                const design::IntegralAction<double, 1> one{.Q = 5.0, .outputs = {i}};
                check(paired(both, one, share), {});
                check(paired(kPairNoise, both, one, share), {});
                check(paired(kPairNoise, design::InputDelay<1>{0.03}, both, one, share), {});
                check(paired(kPairNoise, design::OutputDelay<1>{0.02}, both, one, share), {});
            }
            const design::IntegralAction<double, 1> first{.Q = 5.0, .outputs = {0}};
            check(paired(kPairNoise, both, first, share, kPairLoad), {T{0.25}, T{0.5}});
            const design::IntegralAction every{.Q = Matrix{{5.0, 0.0}, {0.0, 5.0}}};
            check(paired(every, share), {T{0}, T{0.5}}); // no load through D, which a measured state does not show
        }
    }

    TEST_CASE("the weight is the share of the feedforward the integrators do not supply") {
        constexpr auto at = [](double w) {
            return paired(design::TrackedOutputs{{1, 0}}, design::IntegralAction{.Q = 5.0, .outputs = {0}}, design::SetpointWeights{.b = w});
        };
        constexpr auto none = at(0.0);
        constexpr auto half = at(0.5);
        constexpr auto whole = at(1.0);
        static_assert(none.success && half.success && whole.success);
        const ColVec Ki{whole.K(0, 2), whole.K(1, 2)};
        const auto   N0 = none.reference_gain();
        const auto   N = whole.reference_gain();
        for (size_t i = 0; i < 4; ++i) {
            CHECK(none.target.target_y_ref(i, 0) == whole.target.target_y_ref(i, 0)); // output 1, first in y_ref: whole
            CHECK(half.target.target_y_ref(i, 0) == whole.target.target_y_ref(i, 0));
            CHECK(half.target.target_y_ref(i, 1) == doctest::Approx(0.5 * (none.target.target_y_ref(i, 1) + whole.target.target_y_ref(i, 1))));
        }
        CHECK(damp::abs(((N(0, 1) - N0(0, 1)) * Ki(1)) - ((N(1, 1) - N0(1, 1)) * Ki(0))) <= 1e-12);                   // what is taken off is along K_i
        CHECK(damp::abs(none.target.target_y_ref(0, 1) + (kPair.D(0, 0) * none.target.target_y_ref(2, 1))) <= 1e-12); // at 0 the target leaves output 0 to the integrators

        // every tracked output integrated: the weight scales the whole map
        const design::IntegralAction full{.Q = Matrix{{5.0, 0.0}, {0.0, 5.0}}};
        CHECK(paired(full, design::SetpointWeights{.b = 0.25}).target.target_y_ref == paired(full).target.target_y_ref * 0.25);
    }

    TEST_CASE("a disturbance model on one tracked output of two leaves the other in feedforward alone, on an LQG and an MPC") {
        const auto   lqg = paired(kPairNoise, design::TrackedOutputs{{0, 1}}, kPairLoad);
        LQG          law{lqg};
        const ColVec r{1.0, -0.5};
        const ColVec load{0.6, 0.5};
        const auto   y = settled<double>(law, r, load);
        CHECK(damp::abs(y(1) - r(1)) <= 1e-9);
        CHECK(damp::abs(y(0) - r(0)) > 0.02);
        const auto target = design::detail::steady_state_target(kPair, kTsPair, design::TrackedOutputs{{0, 1}}, kPairLoad);
        CHECK(within_ulps(target.target_d, lqg.target.target_d, 64.0)); // two inlined copies of one solve: to rounding
        CHECK(within_ulps(target.target_y_ref, lqg.target.target_y_ref, 64.0));
        StateSpace strict = kPair;
        strict.D = {};
        const auto mpc = design::mpc<10, 3>(strict, kTsPair, design::MPCCost{.Qy = {}, .Rdu = Matrix{{0.1, 0.0}, {0.0, 0.1}}}, kPairNoise, design::TrackedOutputs{{0, 1}}, kPairLoad);
        const auto alone = design::detail::steady_state_target(strict, kTsPair, design::TrackedOutputs{{0, 1}}, kPairLoad);
        REQUIRE(mpc.success);
        CHECK((mpc.target.target_d - alone.target_d).norm() <= 1e-12);
    }

    TEST_CASE_TEMPLATE("the three stores run one law, and to_state_space is its tick", T, double, float) {
        static constexpr auto a = kFirstIntegrated;
        static constexpr auto b = kFirstIntegratedFiltered;
        static constexpr auto c = kShared;
        runs_one_law<a, T>();
        runs_one_law<b, T>();
        runs_one_law<c, T>();
        static constexpr auto late = paired(kPairNoise, design::InputDelay<1>{0.03}, design::OutputDelay<1>{0.02}, design::TrackedOutputs{{1, 0}}, design::IntegralAction<double, 1>{.Q = 5.0, .outputs = {0}}, kPairLoad);
        static_assert(late.success);
        runs_one_law<late, T>(); // ξ after the input's delay states in K, d̂ after the readings' in the filter
        static constexpr auto one = paired(design::IntegralAction<double, 1>{.Q = 5.0, .outputs = {0}});
        static_assert(sizeof(Law<a, float>) == sizeof(Law<one, float>)); // a reference in feedforward alone holds nothing
    }

    TEST_CASE("under a measured disturbance every tracked output holds r, and the estimate and the integrators take the rest") {
        constexpr Matrix Bd{{0.5}, {1.0}};
        const ColVec     r{1.0, -0.5};
        const ColVec     load{0.2, 0.3};
        const ColVec     d{0.8};
        const auto       run = [&](const auto& res, const ColVec<2>& u_load) {
            REQUIRE(res.success);
            StateFeedback law{res};
            const auto    plant = discretize(kPair, kTsPair).sys;
            const auto    channel = discretize(StateSpace{.A = kPair.A, .B = Bd, .C = kPair.C, .D = Matrix<2, 1>{}}, kTsPair).sys;
            ColVec<2>     x{};
            ColVec<2>     u{};
            for (int k = 0; k < 2000; ++k) {
                u = law.step(r, d, ColVec<2>(plant.C * x + plant.D * (u + u_load)));
                x = plant.A * x + plant.B * (u + u_load) + channel.B * d;
            }
            return ColVec<2>(ColVec<2>(plant.C * x + plant.D * (u + u_load)) - r);
        };
        const design::MeasuredDisturbance known{.Bd = Bd};
        const design::IntegralAction      first{.Q = 5.0, .outputs = {0}};
        CHECK(run(paired(kPairNoise, known, design::TrackedOutputs{{0, 1}}, first), {}).norm() <= 1e-9);
        CHECK(run(paired(kPairNoise, known, design::TrackedOutputs{{0, 1}}, first, kPairLoad), load).norm() <= 1e-9);
    }

    TEST_CASE("against a clamp the integrators hold, recover and hand over") {
        const design::ActuatorLimits box{.lower = {-1.5, -1.5}, .upper = {1.5, 1.5}};
        const auto                   run = [&](const auto& res) {
            StateFeedback law{res};
            static_cast<void>(settled<double>(law, ColVec{5.0, 0.5}, {}, 800)); // out of reach
            CHECK(damp::abs(law.integral.xi(0)) < 5.0);
            const auto y = settled<double>(law, ColVec{0.8, 0.2}, {}, 1500);
            CHECK(y(0) == doctest::Approx(0.8).epsilon(1e-6));
            for (int k = 0; k < 20; ++k) {
                law.track(ColVec{0.5, 0.1}, ColVec{0.8, 0.2}, ColVec{0.7, 0.2});
            }
            static_cast<void>(law.step(ColVec{0.8, 0.2}, ColVec{0.7, 0.2}));
            law.back_calculate(ColVec{0.2, 0.1});
            law.predict();
            CHECK(law.last_command()(0) == 0.2);
        };
        run(paired(box, design::TrackedOutputs{{0, 1}}, design::IntegralAction{.Q = 5.0, .outputs = {0}}));
        run(paired(box, design::TrackedOutputs{{0, 1}}, design::IntegralAction{.Q = 5.0, .outputs = {0}}, design::AntiWindup{.tracking_time = 0.1}));
        run(paired(box, kPairNoise, design::TrackedOutputs{{0, 1}}, design::IntegralAction{.Q = 5.0, .outputs = {0}}, kPairLoad));
    }

    TEST_CASE("set_gains(res) installs a redesign on the other output") {
        LQI        law{kFirstIntegrated};
        const auto other = paired(design::TrackedOutputs{{0, 1}}, design::IntegralAction{.Q = 5.0, .outputs = {1}});
        REQUIRE(law.set_gains(other));
        const auto y = settled<double>(law, ColVec{1.0, -0.5}, ColVec{0.5, 0.5});
        CHECK(y(1) == doctest::Approx(-0.5));
        CHECK(damp::abs(y(0) - 1.0) > 0.05);
        auto past = other; // an entry past y_ref, edited by hand: refused, nothing read past it
        past.integrated_entries[0] = 2;
        CHECK_FALSE(law.set_gains(past));
    }

    TEST_CASE_TEMPLATE("about a far operating point the law is the hand-offset one", T, double, float) {
        constexpr double kFarX = 4096.0;
        constexpr auto   op = design::OperatingPoint{.x = {kFarX, -kFarX}, .u = {2.0, 1.0}, .y = {kFarX, -kFarX}};
        constexpr auto   moved_op = design::OperatingPoint{.x = {512.0, 256.0}, .u = {1.0, 0.5}, .y = {512.0, 256.0}};
        StateSpace       strict = kPair;
        strict.D = {}; // y_op = x_op
        const auto design = [&](const auto&... opts) {
            return damp::as<T>(design::state_feedback(strict, kTsPair, kPairCost, design::TrackedOutputs{{1, 0}}, design::IntegralAction<double, 1>{.Q = 5.0, .outputs = {0}}, design::SetpointWeights{.b = 0.5}, opts...));
        };
        const auto compare = [&](auto law, auto hand, const auto& p) {
            const T tol = T{64} * eps<T>() * T{16};
            for (int k = 0; k < 100; ++k) {
                volatile T         m0 = static_cast<T>(p.x(0)) + static_cast<T>(k) / T{128}; // exact in float, as a sensor hands it over
                volatile T         m1 = static_cast<T>(p.x(1)) + T{0.25};
                volatile T         r0 = static_cast<T>(p.y(1)) + T{0.5};
                volatile T         r1 = static_cast<T>(p.y(0)) + T{1};
                const ColVec<2, T> u = law.step(ColVec<2, T>{r0, r1}, ColVec<2, T>{m0, m1});
                const ColVec<2, T> du = hand.step(ColVec<2, T>{T{0.5}, T{1}}, ColVec<2, T>{static_cast<T>(k) / T{128}, T{0.25}});
                REQUIRE(damp::abs((u(0) - static_cast<T>(p.u(0))) - du(0)) <= tol);
                REQUIRE(damp::abs((u(1) - static_cast<T>(p.u(1))) - du(1)) <= tol);
            }
        };
        const auto both = [&](const auto&... opts) {
            StateFeedback law{design(op, opts...)};
            StateFeedback hand{design(opts...)};
            REQUIRE((law.valid() && hand.valid()));
            compare(law, hand, op);
            REQUIRE(law.set_operating_point(moved_op));
            law.reset();
            if constexpr (requires { law.estimator.reset(ColVec<2, T>{}); }) {
                CHECK(law.estimator.reset(damp::as<T>(moved_op.x)));
            }
            compare(law, hand, moved_op);
        };
        both();
        both(design::ObserverPoles{0.5, 0.55});
        both(kPairNoise, kPairLoad);
    }

    TEST_CASE("the shares of the tracked outputs are checked") {
        using enum design::DesignStatus;
        constexpr auto status = [](size_t integrated, size_t modelled) {
            return paired(kPairNoise, design::TrackedOutputs{{0, 1}}, design::IntegralAction{.Q = 5.0, .outputs = {integrated}}, design::InputDisturbance{.outputs = {modelled}, .walk = kPairLoad.walk}).status;
        };
        static_assert(status(0, 1) == ok && status(1, 0) == ok);
        static_assert(status(0, 0) == bad_index_lists); // both
        CHECK(status(1, 1) == bad_index_lists);
        CHECK(status(2, 1) == bad_index_lists); // out of range, as on any list
        CHECK(status(0, 5) == bad_index_lists);
        static_assert(paired(design::TrackedOutputs{{1}}, design::IntegralAction{.Q = 5.0, .outputs = {0}}).status == bad_index_lists); // not tracked
        CHECK(paired(kPairNoise, design::TrackedOutputs{{0}}, design::InputDisturbance{.outputs = {1}, .walk = kPairLoad.walk}).status == bad_index_lists);
        constexpr design::IntegralAction swapped{.Q = Matrix{{5.0, 0.0}, {0.0, 5.0}}, .outputs = {1, 0}};
        CHECK(paired(design::TrackedOutputs{{0, 1}}, swapped).status == bad_index_lists); // every one, in another order than r's
        CHECK(paired(design::TrackedOutputs{{1, 0}}, swapped).success);
        CHECK(paired(swapped).success); // alone, its list is r's order
        // without a TrackedOutputs the two share every output, r in y's order
        constexpr auto every = paired(kPairNoise, design::IntegralAction{.Q = 5.0, .outputs = {0}}, kPairLoad);
        CHECK(every.K == kShared.K);
        CHECK(every.target.target_y_ref == kShared.target.target_y_ref);
        CHECK(every.integrated_entries[0] == kShared.integrated_entries[0]);
    }
}
