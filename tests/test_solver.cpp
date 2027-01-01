// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <sstream>
#include <string>
#include <vector>

#include "damp/analysis/analysis.hpp"
#include "damp/analysis/linspace.hpp"
#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/simulation/integrator.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/simulation/solver.hpp"
#include "damp/systems/transfer_function.hpp"
#include "plotlypp/figure.hpp"
#include "plotlypp/layout/layout.hpp"
#include "plotlypp/traces/scatter.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using namespace damp::sim;

namespace {
const auto decay = [](double, const ColVec<1>& x) { return ColVec<1>{-x(0)}; };

} // namespace

// Simple exponential decay: dx/dt = -x, x(0) = 1 => x(t) = exp(-t)
static auto exp_decay = [](double /*t*/, const ColVec<1>& x) -> ColVec<1> {
    return ColVec<1>{-x(0, 0)};
};

TEST_CASE("SolveResult iterator") {
    SolveResult<1> result;
    result.t = {0.0, 0.5, 1.0};
    result.x = {ColVec{1.0}, ColVec{0.6}, ColVec{0.3}};

    size_t count = 0;
    for (const auto& [t, x] : result) {
        CHECK(t == result.t[count]);
        CHECK(x(0, 0) == result.x[count](0, 0));
        ++count;
    }
    CHECK(count == 3);
    CHECK(result.size() == 3);
}

TEST_CASE("FixedStepSolver - RK4 exponential decay") {
    RK4<1>          rk4;
    FixedStepSolver solver(rk4, 0.01);

    ColVec x0{1.0};
    auto   result = solver.solve(exp_decay, x0, {0.0, 1.0});

    CHECK(result.success);
    CHECK(result.t.size() > 1);

    // x(1) = exp(-1) ≈ 0.3678794
    double x_final = result.x.back()(0, 0);
    CHECK(x_final == doctest::Approx(0.36787944117).epsilon(1e-8));
}

TEST_CASE("FixedStepSolver - matches manual RK4 loop") {
    // Manually integrate with RK4 and compare
    RK4<1> rk4;
    double h = 0.1;
    double t = 0.0;
    ColVec x{1.0};

    for (int i = 0; i < 10; ++i) {
        auto r = rk4.evolve(exp_decay, x, t, h);
        x = r.x;
        t += h;
    }
    double manual_result = x(0, 0);

    FixedStepSolver solver(rk4, 0.1);
    auto            result = solver.solve(exp_decay, ColVec{1.0}, {0.0, 1.0});

    CHECK(result.x.back()(0, 0) == doctest::Approx(manual_result).epsilon(1e-14));
}

TEST_CASE("FixedStepSolver - stop condition") {
    RK4<1>          rk4;
    FixedStepSolver solver(rk4, 0.01);

    // Stop when x < 0.5
    solver.set_stop_condition([](double /*t*/, const ColVec<1>& x) {
        return x(0, 0) < 0.5;
    });

    ColVec x0{1.0};
    auto   result = solver.solve(exp_decay, x0, {0.0, 5.0});

    // Should have stopped well before t=5
    CHECK(result.t.back() < 1.0);
    CHECK(result.x.back()(0, 0) < 0.5);
}

TEST_CASE("FixedStepSolver - 2D harmonic oscillator") {
    // dx/dt = [x1, -x0]  ==> x0(t)=cos(t), x1(t)=-sin(t)
    auto harmonic = [](double /*t*/, const ColVec<2>& x) -> ColVec<2> {
        return ColVec<2>{x(1, 0), -x(0, 0)};
    };

    RK4<2>          rk4;
    FixedStepSolver solver(rk4, 0.001);

    ColVec x0{1.0, 0.0};
    auto   result = solver.solve(harmonic, x0, {0.0, 6.283185307});

    // After one full period, should return near initial condition
    CHECK(result.x.back()(0, 0) == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(result.x.back()(1, 0) == doctest::Approx(0.0).epsilon(1e-6));

    // Plot x0=cos(t) and x1=-sin(t)
    auto t = plot::to_double_vector(result.t);
    auto x0_hist = plot::extract_channel(result.x, 0);
    auto x1_hist = plot::extract_channel(result.x, 1);

    using namespace plotlypp;
    auto fig = Figure()
                   .addTrace(Scatter().x(t).y(x0_hist).mode({Scatter::Mode::Lines}).name("x0 = cos(t)"))
                   .addTrace(Scatter().x(t).y(x1_hist).mode({Scatter::Mode::Lines}).name("x1 = -sin(t)"))
                   .setLayout(Layout().title([](auto& title) { title.text("Harmonic Oscillator"); }).xaxis(Layout::Xaxis().title([](auto& title) { title.text("Time (s)"); })).yaxis(Layout::Yaxis().title([](auto& title) { title.text("State"); })));
    plot::write_html(fig, "tests/build/harmonic_oscillator.html");
}

TEST_CASE("AdaptiveStepSolver - DP45 exponential decay") {
    DP45<1>            dp45;
    AdaptiveStepSolver solver(dp45, {.atol = 1e-8, .rtol = 1e-8, .first_step = 0.1});

    ColVec x0{1.0};
    auto   result = solver.solve(exp_decay, x0, {0.0, 1.0});

    CHECK(result.success);
    CHECK(result.n_accepted > 0);
    CHECK(result.x.back()(0, 0) == doctest::Approx(0.36787944117).epsilon(1e-6));
}

TEST_CASE("adaptive_solve<DP45> one-liner matches AdaptiveStepSolver") {
    ColVec x0{1.0};
    auto   one = adaptive_solve<DP45>(exp_decay, x0, {0.0, 1.0}, {.atol = 1e-8, .rtol = 1e-8, .first_step = 0.1});
    CHECK(one.success);
    CHECK(one.x.back()(0, 0) == doctest::Approx(0.36787944117).epsilon(1e-6));
}

TEST_CASE("adaptive_solve defaults match SciPy atol/rtol") {
    ColVec x0{1.0};
    auto   result = adaptive_solve<DP45>(exp_decay, x0, {0.0, 1.0});
    CHECK(result.success);
    // SciPy defaults (rtol=1e-3, atol=1e-6) are looser than 1e-8 absolute.
    CHECK(result.x.back()(0, 0) == doctest::Approx(0.36787944117).epsilon(1e-3));
}

TEST_CASE("adaptive_solve multi-scale states use weighted error") {
    // x0 = [1e-6, 1e3]: pure absolute L2 control would be dominated by the large
    // component; weighted atol/rtol should still integrate both channels.
    auto multi = [](double /*t*/, const ColVec<2>& x) -> ColVec<2> {
        return ColVec<2>{-x(0, 0), -x(1, 0)};
    };
    ColVec x0{1e-6, 1e3};
    auto   result = adaptive_solve<DP45>(multi, x0, {0.0, 1.0}, {.atol = 1e-9, .rtol = 1e-6, .first_step = 0.01});
    CHECK(result.success);
    CHECK(result.x.back()(0, 0) == doctest::Approx(1e-6 * std::exp(-1.0)).epsilon(1e-3));
    CHECK(result.x.back()(1, 0) == doctest::Approx(1e3 * std::exp(-1.0)).epsilon(1e-3));
}

TEST_CASE("adaptive_solve Hairer first_step when first_step is zero") {
    // No explicit first_step → select_initial_step from f(t0, x0).
    ColVec x0{1.0};
    auto   result = adaptive_solve<DP45>(exp_decay, x0, {0.0, 1.0}, {.atol = 1e-8, .rtol = 1e-8});
    CHECK(result.success);
    CHECK(result.n_accepted > 0);
    CHECK(result.x.back()(0, 0) == doctest::Approx(0.36787944117).epsilon(1e-6));
}

TEST_CASE("adaptive_solve per-component atol/rtol") {
    // Tight abs tol on the small channel only; large channel uses loose abs + moderate rel.
    auto multi = [](double /*t*/, const ColVec<2>& x) -> ColVec<2> {
        return ColVec<2>{-x(0, 0), -x(1, 0)};
    };
    ColVec             x0{1e-6, 1e3};
    AdaptiveOptions<2> opts{
        .atol = ColVec{1e-12, 1e0},
        .rtol = ColVec{1e-6, 1e-3},
        .first_step = 0.01,
    };
    auto result = adaptive_solve<DP45>(multi, x0, {0.0, 1.0}, opts);
    CHECK(result.success);
    CHECK(result.x.back()(0, 0) == doctest::Approx(1e-6 * std::exp(-1.0)).epsilon(1e-3));
    CHECK(result.x.back()(1, 0) == doctest::Approx(1e3 * std::exp(-1.0)).epsilon(1e-3));
}

TEST_CASE("adaptive_solve Gustafsson PI stays accurate on smooth problem") {
    // PI controller is the default after the first accept; check accuracy + efficiency.
    ColVec x0{1.0};
    auto   result = adaptive_solve<DP45>(exp_decay, x0, {0.0, 2.0}, {.atol = 1e-8, .rtol = 1e-8});
    CHECK(result.success);
    CHECK(result.x.back()(0, 0) == doctest::Approx(std::exp(-2.0)).epsilon(1e-6));
    // Should not thrash: rejections << accepts on a smooth linear problem.
    CHECK(result.n_accepted > result.n_rejected);
}

TEST_CASE("AdaptiveStepSolver fails at min_step when error stays large") {
    // Stiff for explicit DP45: with a large min_step the local error cannot meet tol.
    auto stiff = [](double /*t*/, const ColVec<1>& x) -> ColVec<1> {
        return ColVec<1>{-1000.0 * x(0, 0)};
    };
    DP45<1>            dp45;
    AdaptiveStepSolver solver(dp45, AdaptiveOptions<1>{
                                        .atol = 1e-12,
                                        .rtol = 1e-12,
                                        .first_step = 0.1,
                                        .min_step = 0.05,
                                        .max_step = 0.1,
                                        .fail_on_min_step = true,
                                    });
    auto               result = solver.solve(stiff, ColVec{1.0}, {0.0, 1.0});
    CHECK_FALSE(result.success);
}

TEST_CASE("adaptive_solve<TRBDF2> handles stiff decay") {
    // dx/dt = -1000 x: explicit fixed-step needs h ≪ 0.001; adaptive TR-BDF2
    // should take large stable steps and land near e^{-10} at t = 0.01.
    auto stiff = [](double /*t*/, const ColVec<1>& x) -> ColVec<1> {
        return ColVec<1>{-1000.0 * x(0, 0)};
    };
    ColVec x0{1.0};
    auto   result = adaptive_solve<TRBDF2>(stiff, x0, {0.0, 0.01}, {.atol = 1e-6, .rtol = 1e-6, .first_step = 1e-4});
    CHECK(result.success);
    CHECK(result.x.back()(0, 0) == doctest::Approx(std::exp(-10.0)).epsilon(1e-3));
}

TEST_CASE("fixed_solve<RK4> one-liner matches FixedStepSolver") {
    ColVec x0{1.0};
    auto   one = fixed_solve<RK4>(exp_decay, x0, {0.0, 1.0}, 0.01);
    CHECK(one.success);
    CHECK(one.x.back()(0, 0) == doctest::Approx(0.36787944117).epsilon(1e-8));
}

TEST_CASE("AdaptiveStepSolver - fewer steps than fixed for smooth problem") {
    DP45<1>            dp45;
    AdaptiveStepSolver adaptive(dp45, {.atol = 1e-6, .rtol = 1e-6, .first_step = 0.1});

    RK4<1>          rk4;
    FixedStepSolver fixed_solver(rk4, 0.001);

    ColVec x0{1.0};
    auto   result_adaptive = adaptive.solve(exp_decay, x0, {0.0, 2.0});
    auto   result_fixed = fixed_solver.solve(exp_decay, x0, {0.0, 2.0});

    // Adaptive should use fewer evolve calls for same accuracy
    CHECK(result_adaptive.nfev < result_fixed.nfev);
    CHECK(result_adaptive.n_accepted > 0);

    // Both should converge to the same answer
    CHECK(result_adaptive.x.back()(0, 0) == doctest::Approx(result_fixed.x.back()(0, 0)).epsilon(1e-5));
}

TEST_CASE("AdaptiveStepSolver - zero-crossing detection") {
    // dx/dt = 1 (linear ramp: x(t) = t - 0.5, crosses zero at t=0.5)
    auto ramp = [](double /*t*/, const ColVec<1>& /*x*/) -> ColVec<1> {
        return ColVec{1.0};
    };

    DP45<1>            dp45;
    AdaptiveStepSolver solver(dp45, {.atol = 1e-8, .rtol = 1e-8, .first_step = 0.1});

    // Detect when x crosses zero
    solver.add_zero_crossing([](double /*t*/, const ColVec<1>& x) -> double {
        return x(0, 0);
    });

    ColVec x0{-0.5};
    auto   result = solver.solve(ramp, x0, {0.0, 1.0});

    // Should have a point very close to t=0.5, x=0
    bool found_crossing = false;
    for (const auto& [t, x] : result) {
        if (std::abs(x(0, 0)) < 1e-6 && std::abs(t - 0.5) < 0.01) {
            found_crossing = true;
            break;
        }
    }
    CHECK(found_crossing);
}

TEST_CASE("FixedStepSolver - Van der Pol oscillator") {
    // Van der Pol oscillator: x'' - mu*(1-x^2)*x' + x = 0
    // State form: x0' = x1, x1' = mu*(1 - x0^2)*x1 - x0
    constexpr double mu = 1.0;
    auto             vdp = [](double /*t*/, const ColVec<2>& x) -> ColVec<2> {
        return ColVec<2>{x(1, 0), (mu * (1.0 - (x(0, 0) * x(0, 0))) * x(1, 0)) - x(0, 0)};
    };

    RK4<2>          rk4;
    FixedStepSolver solver(rk4, 0.001);

    ColVec x0{2.0, 0.0};
    auto   result = solver.solve(vdp, x0, {0.0, 30.0});

    CHECK(result.success);

    // The Van der Pol oscillator converges to a limit cycle with amplitude ~2
    // After 30s the trajectory should be on the limit cycle
    double x_max = 0.0;
    // Check last ~10 seconds worth of data for peak amplitude
    size_t start_idx = result.t.size() * 2 / 3;
    for (size_t i = start_idx; i < result.t.size(); ++i) {
        double val = std::abs(result.x[i](0, 0));
        x_max = damp::max(val, x_max);
    }
    // Limit cycle peak amplitude is slightly above 2 for mu=1
    CHECK(x_max == doctest::Approx(2.009).epsilon(0.01));

    // Plot time history and phase portrait as stacked subplots
    auto t = plot::to_double_vector(result.t);
    auto x0_hist = plot::extract_channel(result.x, 0);
    auto x1_hist = plot::extract_channel(result.x, 1);

    using namespace plotlypp;

    auto fig = Figure()
                   // Time history (top)
                   .addTrace(Scatter().x(t).y(x0_hist).mode({Scatter::Mode::Lines}).name("x (position)"))
                   .addTrace(Scatter().x(t).y(x1_hist).mode({Scatter::Mode::Lines}).name("x' (velocity)"))
                   // Phase portrait (bottom)
                   .addTrace(Scatter().x(x0_hist).y(x1_hist).mode({Scatter::Mode::Lines}).name("Trajectory").xaxis("x2").yaxis("y2"))
                   .setLayout(Layout().title([](auto& title) { title.text("Van der Pol Oscillator (mu=1)"); }).grid(Layout::Grid().rows(2).columns(1).pattern(Layout::Grid::Pattern::Independent).roworder(Layout::Grid::Roworder::TopToBottom)).xaxis(Layout::Xaxis().title([](auto& title) { title.text("Time (s)"); })).yaxis(Layout::Yaxis().title([](auto& title) { title.text("State"); })).xaxis(2, Layout::Xaxis().title([](auto& title) { title.text("x"); })).yaxis(2, Layout::Yaxis().title([](auto& title) { title.text("x'"); })));
    plot::write_html(fig, "tests/build/vanderpol.html");
}

TEST_CASE("MATLAB®-style plot wrappers instantiate and render") {
    // Smoke test: each wrapper must compile against the analysis result types
    // and emit HTML carrying its title. 1/(s^2+s+1) exercises poles + a Bode/Nyquist sweep.
    TransferFunction<1, 3, double> tf{{1.0}, {1.0, 1.0, 1.0}};
    const auto                     ss = tf.to_state_space().value();
    const auto                     t = analysis::linspace(0.0, 5.0, 51);
    const std::vector<double>      u(t.size(), 1.0);
    const auto                     omega = analysis::geomspace(0.1, 100.0, 50);

    const auto s = analysis::step(ss, t);
    const auto im = analysis::impulse(ss, t);
    const auto ls = analysis::lsim(ss, u, t);
    const auto bd = analysis::bode(ss, omega);
    const auto nq = analysis::nyquist(ss, omega);
    const auto pz = analysis::pzmap(tf);
    const auto nc = analysis::nichols(ss, omega);
    const auto sg = analysis::sigma(ss, omega);
    const auto rl = analysis::rlocus(tf, analysis::linspace(0.0, 10.0, 21));

    auto carries = [](const plotlypp::Figure& f, const std::string& needle) {
        std::ostringstream os;
        f.toHtml(os);
        return os.str().find(needle) != std::string::npos;
    };

    CHECK(carries(plot::stepplot(s), "Step Response"));
    CHECK(carries(plot::impulseplot(im), "Impulse Response"));
    CHECK(carries(plot::lsimplot(ls), "Linear Simulation"));
    CHECK(carries(plot::bodeplot(bd), "Bode Plot"));
    CHECK(carries(plot::bodemag(bd), "Bode Magnitude"));
    CHECK(carries(plot::nyquistplot(nq), "Nyquist Plot"));
    CHECK(carries(plot::pzplot(pz), "Pole-Zero Map"));
    CHECK(carries(plot::nicholsplot(nc), "Nichols Chart"));
    CHECK(carries(plot::sigmaplot(sg), "Singular Values"));
    CHECK(carries(plot::rlocusplot(rl), "Root Locus"));
}

TEST_CASE("FixedStepSolver reaches tf on a femtosecond time scale") {
    const auto r = fixed_solve<RK4>(decay, ColVec{1.0}, {0.0, 1e-14}, 1e-15);
    CHECK(r.size() == 11);
    CHECK(r.t.back() == 1e-14);
}

TEST_CASE("FixedStepSolver takes no sliver step from accumulated time drift") {
    const auto r = fixed_solve<RK4>(decay, ColVec{1.0}, {0.0, 100.0}, 0.1);
    CHECK(r.size() == 1001);
    CHECK(r.t.back() == 100.0);
    CHECK(r.t[3] == 0.1 * 3);
}

TEST_CASE("FixedStepSolver rejects a non-positive step instead of hanging") {
    const auto r = fixed_solve<RK4>(decay, ColVec{1.0}, {0.0, 1.0}, 0.0);
    CHECK_FALSE(r.success);
}

TEST_CASE("Adaptive initial step uses Hairer/SciPy exponent 1/error_order") {
    const auto r = adaptive_solve<DP45>(decay, ColVec{1.0}, {0.0, 1.0});
    // SciPy select_initial_step for y' = −y, y0 = 1, atol = 1e-6, rtol = 1e-3, order 4.
    const double scale = 1e-6 + 1e-3;
    const double d1 = 1.0 / scale;
    const double h0 = 0.01;
    const double d2 = std::abs(-0.99 + 1.0) / scale / h0;
    const double h1 = std::pow(0.01 / std::max(d1, d2), 1.0 / 5.0);
    REQUIRE(r.size() > 1);
    CHECK(r.t[1] == doctest::Approx(std::min(100 * h0, h1)).epsilon(1e-9));
}

TEST_CASE("Adaptive solver shrinks h after a non-finite error estimate") {
    // f is undefined (NaN) beyond x = 3: a too-large trial step must shrink, not grow.
    const auto f = [](double, const ColVec<1>& x) {
        return ColVec<1>{x(0) >= 3.0 ? runtime_nan() : x(0) * x(0)};
    };
    const auto r = adaptive_solve<DP45>(f, ColVec{1.0}, {0.0, 0.6}, {.first_step = 0.6});
    CHECK(r.success);
    CHECK(r.x.back()(0) == doctest::Approx(1.0 / (1.0 - 0.6)).epsilon(1e-3));
}

TEST_CASE("Zero crossing is located on the integrated trajectory, not a chord") {
    // Free fall from 1 m: impact at sqrt(2/g). DP45 is exact on the quadratic, so h grows large.
    const auto         fall = [](double, const ColVec<2>& x) { return ColVec<2>{x(1), -9.81}; };
    DP45<2>            dp;
    AdaptiveStepSolver solver(dp, AdaptiveOptions<2>{.first_step = 0.6});
    solver.add_zero_crossing([](double, const ColVec<2>& x) { return x(0); });
    solver.set_stop_condition([](double, const ColVec<2>& x) { return x(0) <= 0.0; });
    const auto r = solver.solve(fall, ColVec{1.0, 0.0}, {0.0, 2.0});
    CHECK(r.t.back() == doctest::Approx(std::sqrt(2.0 / 9.81)).epsilon(1e-9));
    CHECK(std::abs(r.x.back()(0)) < 1e-9);
}

TEST_CASE("Earliest of several zero crossings in one step is the one recorded") {
    const auto         ramp = [](double, const ColVec<1>&) { return ColVec{1.0}; };
    DP45<1>            dp;
    AdaptiveStepSolver solver(dp, AdaptiveOptions<1>{.first_step = 1.0});
    solver.add_zero_crossing([](double, const ColVec<1>& x) { return x(0) - 0.8; });
    solver.add_zero_crossing([](double, const ColVec<1>& x) { return x(0) - 0.3; });
    const auto r = solver.solve(ramp, ColVec{0.0}, {0.0, 1.0});
    bool       hit = false;
    for (double t : r.t) {
        hit = hit || std::abs(t - 0.3) < 1e-9;
    }
    CHECK(hit);
}

TEST_CASE("Zero-crossing location is scale-invariant in z") {
    // z in tiny units (1e-15): the old absolute |z| < 1e-12 stop quit after one bisection.
    const auto         ramp = [](double, const ColVec<1>&) { return ColVec{1.0}; };
    DP45<1>            dp;
    AdaptiveStepSolver solver(dp, AdaptiveOptions<1>{.first_step = 1.0});
    solver.add_zero_crossing([](double, const ColVec<1>& x) { return 1e-15 * (x(0) - 0.3); });
    const auto r = solver.solve(ramp, ColVec{0.0}, {0.0, 1.0});
    bool       hit = false;
    for (double t : r.t) {
        hit = hit || std::abs(t - 0.3) < 1e-9;
    }
    CHECK(hit);
}

TEST_CASE("FixedStepSolver reports an implicit step that does not converge") {
    // f = −1000x at h = 0.01: Backward Euler's fixed-point stage diverges; the solve once
    // reported success with x = NaN.
    const auto stiff = [](double, const ColVec<1>& x) { return ColVec<1>{-1000.0 * x(0)}; };
    const auto run = fixed_solve<BackwardEuler>(stiff, ColVec{1.0}, {0.0, 0.1}, 0.01);
    CHECK_FALSE(run.success);
    CHECK(run.x.size() == 1); // stopped at the last good state
}

TEST_CASE("FixedStepSolver restarts BDF2 after an event and before a shorter final step") {
    // Event: x(0.5) is reset to 1. BDF2 once mixed the pre-event x into x(0.6) and grew to 1.039.
    FixedStepSolver solver(BDF2<1>{}, 0.1);
    solver.set_event_detector([](double t, const ColVec<1>& x) {
        const bool at_reset = damp::abs(t - 0.5) < 1e-9;
        return damp::tuple<bool, ColVec<1>, bool>{at_reset, at_reset ? ColVec{1.0} : x, false};
    });
    const auto run = solver.solve(decay, ColVec{1.0}, {0.0, 0.6});
    REQUIRE(run.success);
    CHECK(run.x.back()(0) == doctest::Approx(1.0 / 1.1).epsilon(1e-9)); // Backward Euler restart
    // tf = 1.05: the last step is 0.05, where the constant-step coefficients added an O(h) error.
    FixedStepSolver plain(BDF2<1>{}, 0.1);
    const auto      grid = plain.solve(decay, ColVec{1.0}, {0.0, 1.0});
    const auto      partial = plain.solve(decay, ColVec{1.0}, {0.0, 1.05});
    const double    err_grid = damp::abs(grid.x.back()(0) - damp::exp(-1.0));
    const double    err_partial = damp::abs(partial.x.back()(0) - damp::exp(-1.05));
    CHECK(err_partial < 1.5 * err_grid);
}

TEST_CASE("nicholsplot keeps the locus and the M-contours continuous through −180°") {
    // L = 2/(s(s+1)(s+2)) crosses −180° near crossover; the principal-value phase jumped from −179°
    // to +176° there, and every M-contour was drawn as two halves at ±180°.
    const TransferFunction<1, 4, double> L{{2.0}, {1.0, 3.0, 2.0, 0.0}};
    const auto                           fig = plot::nicholsplot(analysis::nichols(L.to_state_space().value(), analysis::geomspace(0.1, 10.0, 400)));
    bool                                 found_locus = false;
    for (const auto& trace : fig.json()["data"]) {
        const auto& x = trace["x"];
        if (trace.value("name", std::string{}) == "L(jw)") {
            found_locus = true;
            for (size_t i = 1; i < x.size(); ++i) {
                CHECK(damp::abs(x[i].get<double>() - x[i - 1].get<double>()) < 30.0);
            }
        } else if (trace.value("name", std::string{}).rfind("M = ", 0) == 0) {
            for (const auto& v : x) {
                CHECK(v.get<double>() <= 0.0);
            }
        }
    }
    CHECK(found_locus);
}

namespace {

// Van der Pol at μ = 2: stiff enough that a long first step is rejected.
template<typename T>
ColVec<2, T> van_der_pol(T, const ColVec<2, T>& x) {
    return ColVec<2, T>{x(1), T{2} * (T{1} - x(0) * x(0)) * x(1) - x(0)};
}

template<typename T>
ColVec<2, T> oscillator(T, const ColVec<2, T>& x) {
    return ColVec<2, T>{x(1), -x(0)};
}

template<typename T>
AdaptiveOptions<2, T> tight_options(T first_step) {
    const T tol = damp::is_same_v<T, float> ? static_cast<T>(1e-5) : static_cast<T>(1e-9);
    return AdaptiveOptions<2, T>{.atol = tol, .rtol = tol, .first_step = first_step};
}

// Stages per step after the first: the last stage of one step is the first of the next.
template<template<size_t, typename> class Method>
constexpr size_t kStagesPerStep = 0;
template<>
constexpr size_t kStagesPerStep<RK23> = 3;
template<>
constexpr size_t kStagesPerStep<DP45> = 6;

template<template<size_t, typename> class Method, typename T>
void check_fsal_counts() {
    AdaptiveStepSolver solver(Method<2, T>{}, tight_options(T{1}));
    const auto         run = solver.solve(van_der_pol<T>, ColVec<2, T>{T{2}, T{0}}, {T{0}, T{4}});
    REQUIRE(run.success);
    REQUIRE(run.n_rejected > 0);
    const size_t s = kStagesPerStep<Method>;
    // One f for the first step's first stage, then s per attempt, accepted or rejected.
    CHECK(run.nfev == 1 + s * (run.n_accepted + run.n_rejected));

    // The first step chosen from f(t0, x0) and one trial evaluation: f(t0, x0) is the first stage too.
    const auto chosen = adaptive_solve<Method>(van_der_pol<T>, ColVec<2, T>{T{2}, T{0}}, {T{0}, T{4}}, tight_options(T{0}));
    REQUIRE(chosen.success);
    CHECK(chosen.nfev == 2 + s * (chosen.n_accepted + chosen.n_rejected));

    // A step callback may change f, so each step starts afresh: the same points, one f more per step.
    AdaptiveStepSolver logged(Method<2, T>{}, tight_options(T{1}));
    size_t             calls = 0;
    logged.set_on_step([&](T, const ColVec<2, T>&) { ++calls; });
    const auto again = logged.solve(van_der_pol<T>, ColVec<2, T>{T{2}, T{0}}, {T{0}, T{4}});
    REQUIRE(again.size() == run.size());
    CHECK(calls == run.n_accepted);
    CHECK(again.nfev == run.nfev + run.n_accepted - 1);
    for (size_t i = 0; i < run.size(); ++i) {
        CHECK(again.t[i] == run.t[i]);
        CHECK(again.x[i](0) == run.x[i](0));
        CHECK(again.x[i](1) == run.x[i](1));
    }
}

// x = cos t crosses 0 at π/2. The crossing is located on the dense output, at no evaluation of f.
template<template<size_t, typename> class Method, typename T>
T located_crossing_error() {
    AdaptiveStepSolver solver(Method<2, T>{}, tight_options(T{1}));
    solver.add_zero_crossing([](T, const ColVec<2, T>& x) { return x(0); });
    solver.set_stop_condition([](T, const ColVec<2, T>& x) { return x(0) <= T{0}; });
    const auto run = solver.solve(oscillator<T>, ColVec<2, T>{T{1}, T{0}}, {T{0}, T{3}});
    REQUIRE(run.success);
    CHECK(run.x.back()(0) <= T{0});
    CHECK(run.nfev == 1 + kStagesPerStep<Method> * (run.n_accepted + run.n_rejected));
    return damp::abs(run.t.back() - static_cast<T>(1.5707963267948966));
}

} // namespace

TEST_CASE_TEMPLATE("RK23 and DP45 reuse the last stage: 3 and 6 evaluations of f per step", T, float, double) {
    check_fsal_counts<RK23, T>();
    check_fsal_counts<DP45, T>();
}

TEST_CASE_TEMPLATE("Zero crossings are located on the dense output to its accuracy", T, float, double) {
    // The tolerance is 1e-9 in double and 1e-5 in float, on a state of size 1.
    const T tol = damp::is_same_v<T, float> ? static_cast<T>(1e-5) : static_cast<T>(1e-9);
    const T rk23 = located_crossing_error<RK23, T>();
    const T dp45 = located_crossing_error<DP45, T>();
    CHECK(rk23 < T{2} * tol);
    CHECK(dp45 < T{2} * tol);
}

TEST_CASE_TEMPLATE("Dense output of DP45 and RK23 meets the step's ends and the solution inside it", T, float, double) {
    // x' = −x over one step of h = 0.1: x(θh) = exp(−θh).
    const auto         f = [](T, const ColVec<1, T>& x) { return ColVec<1, T>{-x(0)}; };
    const ColVec<1, T> x0{T{1}};
    const T            h = static_cast<T>(0.1);
    const auto         dp = DP45<1, T>{}.evolve(f, x0, T{0}, h, f(T{0}, x0));
    const auto         bs = RK23<1, T>{}.evolve(f, x0, T{0}, h, f(T{0}, x0));
    CHECK(DP45<1, T>::dense_output(x0, h, dp, T{0})(0) == x0(0));
    CHECK(RK23<1, T>::dense_output(x0, h, bs, T{0})(0) == x0(0));
    CHECK(damp::test::within_ulps(DP45<1, T>::dense_output(x0, h, dp, T{1})(0), dp.result.x(0)));
    CHECK(damp::test::within_ulps(RK23<1, T>::dense_output(x0, h, bs, T{1})(0), bs.result.x(0)));
    for (const T theta : {static_cast<T>(0.25), static_cast<T>(0.5), static_cast<T>(0.75)}) {
        const T exact = damp::exp(-theta * h);
        // Local errors of order h⁵ (DP45's extension) and h⁴ (the cubic Hermite interpolant), and float's rounding.
        const T floor = T{8} * eps<T>();
        CHECK(damp::abs(DP45<1, T>::dense_output(x0, h, dp, theta)(0) - exact) < static_cast<T>(1e-8) + floor);
        CHECK(damp::abs(RK23<1, T>::dense_output(x0, h, bs, theta)(0) - exact) < static_cast<T>(1e-5) + floor);
    }
    // The single-step form costs one evaluation more: f at the start.
    size_t     n = 0;
    const auto counted = [&](T t, const ColVec<1, T>& x) {
        ++n;
        return f(t, x);
    };
    (void)DP45<1, T>{}.evolve(counted, x0, T{0}, h);
    CHECK(n == 7);
    n = 0;
    (void)RK23<1, T>{}.evolve(counted, x0, T{0}, h);
    CHECK(n == 4);
}

namespace {

template<typename T>
T handed_over(double v) {
    const volatile T x = static_cast<T>(v);
    return x;
}

// A command some code outside f sets between steps: x' = u − x, u thrown over at x = ±0.5.
template<typename T>
struct Relay {
    T    u{1};
    void look(const ColVec<1, T>& x) { u = x(0) >= static_cast<T>(0.5) ? T{-1} : (x(0) <= static_cast<T>(-0.5) ? T{1} : u); }
};

// The relay thrown by a step callback and by an event detector that leaves the state alone: one trajectory.
template<typename T, typename Solver>
void check_relay(const Solver& plain, bool exact_steps) {
    const ColVec<1, T> x0{T{0}};
    Relay<T>           relay;
    const auto         f = [&relay](T, const ColVec<1, T>& x) { return ColVec<1, T>{relay.u - x(0)}; };

    Solver by_callback = plain;
    by_callback.set_on_step([&](T, const ColVec<1, T>& x) { relay.look(x); });
    const auto called = by_callback.solve(f, x0, {T{0}, T{6}});

    relay = {};
    Solver by_event = plain;
    by_event.set_event_detector([&](T, const ColVec<1, T>& x) {
        relay.look(x);
        return damp::tuple<bool, ColVec<1, T>, bool>{false, x, false};
    });
    const auto detected = by_event.solve(f, x0, {T{0}, T{6}});

    REQUIRE(called.success);
    REQUIRE(detected.success);
    REQUIRE(detected.size() == called.size());
    CHECK(detected.nfev == called.nfev);
    T u{1};
    for (size_t i = 0; i < called.size(); ++i) {
        CHECK(detected.t[i] == called.t[i]);
        CHECK(detected.x[i](0) == called.x[i](0));
        if (exact_steps && i > 0) { // each step is the exact response to the command thrown before it
            const T h = called.t[i] - called.t[i - 1];
            const T exact = u + ((called.x[i - 1](0) - u) * damp::exp(-h));
            CHECK(damp::abs(called.x[i](0) - exact) < static_cast<T>(1e-5));
        }
        Relay<T> next{u};
        next.look(called.x[i]);
        u = next.u;
    }
}

template<template<size_t, typename> class Method, typename T>
void check_fixed_fsal() {
    const size_t       s = kStagesPerStep<Method>;
    const ColVec<2, T> x0{T{2}, T{0}};
    const T            h = handed_over<T>(0.05);
    const auto         run = fixed_solve<Method>(van_der_pol<T>, x0, {T{0}, T{4}}, h);
    REQUIRE(run.success);
    REQUIRE(run.size() == 81);
    CHECK(run.nfev == 1 + (s * 80)); // f(t0, x0), then s a step

    // The same states as the steps on their own, each with its first stage evaluated.
    for (size_t i = 1; i < run.size(); ++i) {
        const auto step = Method<2, T>{}.evolve(van_der_pol<T>, run.x[i - 1], run.t[i - 1], run.t[i] - run.t[i - 1]);
        CHECK(damp::test::within_ulps(run.x[i], step.x));
    }

    // An event that replaces the state: the next step starts from f at the new one.
    FixedStepSolver jumping(Method<2, T>{}, h);
    size_t          n = 0;
    jumping.set_event_detector([&](T, const ColVec<2, T>& x) {
        const bool hit = ++n == 10;
        return damp::tuple<bool, ColVec<2, T>, bool>{hit, hit ? x0 : x, false};
    });
    const auto jumped = jumping.solve(van_der_pol<T>, x0, {T{0}, T{4}});
    REQUIRE(jumped.size() == run.size());
    CHECK(jumped.nfev == (s + 1) * 80);
    CHECK(damp::test::within_ulps(jumped.x[11], run.x[1], T{8}, T{2}));

    check_relay<T>(FixedStepSolver(Method<1, T>{}, h), true);
}

// Every step starts from f at its own time. On these grids t + (t_next − t) rounds below t_next, so the last
// stage of the step before is f an ulp early: across a jump of f at t_next, f before the jump.
template<template<size_t, typename> class Method, typename T>
void check_steps_start_on_their_time(T t0, T h) {
    std::vector<T> seen;
    const auto     f = [&seen](T t, const ColVec<1, T>& x) {
        seen.push_back(t);
        return ColVec<1, T>{-x(0)};
    };
    const auto run = fixed_solve<Method>(f, ColVec<1, T>{T{1}}, {t0, t0 + (T{4} * h)}, h);
    REQUIRE(run.success);
    for (size_t i = 0; i + 1 < run.size(); ++i) {
        CHECK(std::find(seen.begin(), seen.end(), run.t[i]) != seen.end());
    }
}

} // namespace

TEST_CASE_TEMPLATE("FixedStepSolver reuses the last stage of RK23 and DP45: 3 and 6 evaluations of f per step", T, float, double) {
    check_fixed_fsal<RK23, T>();
    check_fixed_fsal<DP45, T>();
}

TEST_CASE("FixedStepSolver starts each step from f at that step's time") {
    check_steps_start_on_their_time<DP45, double>(handed_over<double>(-0.08), handed_over<double>(0.5));
    check_steps_start_on_their_time<RK23, double>(handed_over<double>(-0.04), handed_over<double>(0.25));
    check_steps_start_on_their_time<DP45, float>(handed_over<float>(-0.41), handed_over<float>(0.91));
    check_steps_start_on_their_time<RK23, float>(handed_over<float>(-0.08), handed_over<float>(0.33));
}

TEST_CASE_TEMPLATE("AdaptiveStepSolver starts afresh after an event detector that changes what f reads", T, float, double) {
    // The detector switches the command and leaves the state: the next step once took f under the old command.
    check_relay<T>(AdaptiveStepSolver(DP45<1, T>{}, AdaptiveOptions<1, T>{.max_step = static_cast<T>(0.1)}), false);
    check_relay<T>(AdaptiveStepSolver(RK23<1, T>{}, AdaptiveOptions<1, T>{.max_step = static_cast<T>(0.1)}), false);
}

namespace {

template<template<size_t, typename> class Method, typename T>
void check_output_times() {
    const ColVec<2, T> x0{T{1}, T{0}}; // x = cos t
    const damp::pair   span{T{0}, T{3}};
    AdaptiveOptions    options = tight_options(T{0});
    const auto         steps = adaptive_solve<Method>(oscillator<T>, x0, span, options);
    REQUIRE(steps.success);
    REQUIRE(steps.size() > 5);

    // Both ends, a time that is a step's own, and many times inside the steps
    options.t_eval = {T{0}, steps.t[3]};
    for (T t = static_cast<T>(1.01); t < T{3}; t += static_cast<T>(0.01)) {
        options.t_eval.push_back(t);
    }
    options.t_eval.push_back(T{3});
    AdaptiveStepSolver solver(Method<2, T>{}, options);
    size_t             calls = 0;
    const auto         run = solver.solve(oscillator<T>, x0, span);
    REQUIRE(run.success);
    CHECK(run.t == options.t_eval);
    REQUIRE(run.x.size() == run.t.size());

    // The steps do not depend on them, and a pair's dense output costs no evaluation.
    CHECK(run.n_accepted == steps.n_accepted);
    CHECK(run.n_rejected == steps.n_rejected);
    if constexpr (kStagesPerStep<Method> > 0) {
        CHECK(run.nfev == steps.nfev);
    }
    CHECK(run.x[0](0) == x0(0));
    CHECK(run.x[1](0) == steps.x[3](0));
    CHECK(run.x.back()(0) == steps.x.back()(0));
    // As accurate as the steps themselves
    const auto worst = [](const SolveResult<2, T>& r) {
        T error{0};
        for (const auto& [t, x] : r) {
            error = damp::max(error, damp::max(damp::abs(x(0) - damp::cos(t)), damp::abs(x(1) + damp::sin(t))));
        }
        return error;
    };
    CHECK(worst(steps) < static_cast<T>(damp::is_same_v<T, float> ? 1e-3 : 1e-6));
    CHECK(worst(run) < T{2} * worst(steps));

    // The callbacks still see every step, and a solve stopped at the zero crossing π/2 gives the times before it.
    solver.set_options([&] {
        AdaptiveOptions<2, T> o = options;
        o.t_eval = {static_cast<T>(0.5), static_cast<T>(1.5), T{2}};
        return o;
    }());
    solver.set_on_step([&](T, const ColVec<2, T>&) { ++calls; });
    solver.add_zero_crossing([](T, const ColVec<2, T>& x) { return x(0); });
    solver.set_stop_condition([](T, const ColVec<2, T>& x) { return x(0) <= T{0}; });
    const auto stopped = solver.solve(oscillator<T>, x0, span);
    REQUIRE(stopped.success);
    CHECK(calls == stopped.n_accepted);
    CHECK(stopped.t == std::vector<T>{static_cast<T>(0.5), static_cast<T>(1.5)});
}

} // namespace

TEST_CASE_TEMPLATE("t_eval gives the state at the times asked for, from the steps the solve takes anyway", T, float, double) {
    check_output_times<DP45, T>();
    check_output_times<RK23, T>();
    check_output_times<TRBDF2, T>();
}

TEST_CASE("t_eval at an event gives the state after it, and a time in a step cut short the state before") {
    // A ball dropped from 1 m is caught at impact and dropped again.
    const auto         fall = [](double, const ColVec<2>& x) { return ColVec<2>{x(1), -9.81}; };
    const double       impact = damp::sqrt(2.0 / 9.81);
    AdaptiveOptions<2> options{.first_step = 0.6};
    const auto         drop = [&] {
        AdaptiveStepSolver solver(DP45<2>{}, options);
        solver.add_zero_crossing([](double, const ColVec<2>& x) { return x(0); });
        solver.set_event_detector([](double, const ColVec<2>& x) {
            const bool hit = x(0) <= 0.0;
            return damp::tuple<bool, ColVec<2>, bool>{hit, hit ? ColVec{1.0, 0.0} : x, false};
        });
        return solver.solve(fall, ColVec{1.0, 0.0}, {0.0, 0.8});
    };
    const auto   steps = drop();
    const size_t k = static_cast<size_t>(std::find_if(steps.t.begin(), steps.t.end(), [&](double t) { return t > impact - 1e-6; }) - steps.t.begin());
    REQUIRE(k < steps.size());
    options.t_eval = {0.4, steps.t[k], steps.t[k] + 0.1};
    const auto run = drop();
    REQUIRE(run.success);
    REQUIRE(run.size() == 3);
    CHECK(run.x[0](0) == doctest::Approx(1.0 - (0.5 * 9.81 * 0.16)).epsilon(1e-9));
    CHECK(run.x[1](0) == 1.0);
    CHECK(run.x[2](0) == doctest::Approx(1.0 - (0.5 * 9.81 * 0.01)).epsilon(1e-9));
}

TEST_CASE_TEMPLATE("t_eval out of order, out of the span, or not finite fails the solve", T, float, double) {
    const auto f = [](T, const ColVec<1, T>& x) { return ColVec<1, T>{-x(0)}; };
    const auto solves = [&](std::vector<T> times) {
        const auto run = adaptive_solve<DP45>(f, ColVec<1, T>{T{1}}, {T{0}, T{1}}, {.t_eval = times});
        CHECK((run.success ? run.t == times : run.nfev == 0));
        return run.success;
    };
    const T half = static_cast<T>(0.5);
    CHECK(solves({T{0}, half, T{1}}));
    CHECK(solves({half}));
    CHECK_FALSE(solves({half, static_cast<T>(0.25)}));
    CHECK_FALSE(solves({half, half}));
    CHECK_FALSE(solves({static_cast<T>(-0.1), half}));
    CHECK_FALSE(solves({half, static_cast<T>(1.1)}));
    CHECK_FALSE(solves({runtime_nan<T>()}));
    CHECK_FALSE(solves({half, runtime_nan<T>(), T{1}}));
    CHECK_FALSE(solves({half, damp::test::runtime_inf<T>()}));
    CHECK_FALSE(solves({-damp::test::runtime_inf<T>(), half}));
}

TEST_CASE("linspace ends exactly at end, so its times are a t_eval") {
    const auto f = [](double, const ColVec<1, double>& x) { return ColVec<1, double>{-x(0)}; };
    for (const double start : {0.0, 0.1, 0.3}) {
        for (size_t n = 2; n < 60; ++n) {
            const auto t = analysis::linspace(start, 1.0, n);
            REQUIRE(t.size() == n);
            CHECK(t.front() == start);
            CHECK(t.back() == 1.0);
            CHECK(adaptive_solve<DP45>(f, ColVec<1, double>{1.0}, {start, 1.0}, {.t_eval = t}).success);
        }
    }
    CHECK(analysis::linspace(0.0, 1.0, 0).empty());
}
