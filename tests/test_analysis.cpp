// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <type_traits>
#include <vector>

#include "damp/analysis/analysis.hpp"
#include "damp/backend.hpp"
#include "damp/design/stability.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/math/math.hpp"
#include "damp/matlab.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {
constexpr double pi = std::numbers::pi_v<double>;

} // namespace

TEST_CASE("poles() handles systems larger than 4 states") {
    // Diagonal A with known eigenvalues -1..-6 (6 states > old NX<=4 limit).
    Matrix<6, 6, double> A{};
    const double         expected[6] = {-1.0, -2.0, -3.0, -4.0, -5.0, -6.0};
    for (size_t i = 0; i < 6; ++i) {
        A(i, i) = expected[i];
    }
    const auto p = analysis::poles(A);
    REQUIRE(p.has_value());
    for (size_t i = 0; i < 6; ++i) {
        CHECK((*p)[i].real() == doctest::Approx(expected[i]).epsilon(1e-9));
        CHECK((*p)[i].imag() == doctest::Approx(0.0).epsilon(1e-9));
    }
    CHECK(stability::is_stable(StateSpace<6, 1, 1>{.A = A}));
}

TEST_CASE("poles(), damp() and pzmap(A) report a failed eigensolve, not zero poles") {
    // Zero poles read as deadbeat-stable in discrete time; a NaN entry has no eigenvalues.
    const Matrix<2, 2, double> A{{0.5, runtime_nan()}, {0.0, 0.5}};
    CHECK_FALSE(analysis::poles(A).has_value());
    CHECK_FALSE(analysis::damp(A).has_value());
    CHECK(analysis::pzmap(A).poles.empty());
    CHECK(analysis::rlocus(StateSpace<2, 1, 1>{.A = A}, std::vector<double>{1.0}).open_loop_poles.empty());
}

TEST_CASE("step/impulse/initial response of 1/(s+1)") {
    // 1/(s+1): A=-1, B=1, C=1, D=0
    TransferFunction<1, 2, double> tf{{1.0}, {1.0, 1.0}};
    auto                           t = analysis::linspace(0.0, 5.0, 501);

    auto s = analysis::step(tf, t);
    auto i = analysis::impulse(tf, t);
    for (size_t k = 0; k < t.size(); ++k) {
        CHECK(s.y[k](0, 0) == doctest::Approx(1.0 - std::exp(-t[k])).epsilon(1e-3));
        CHECK(i.y[k](0, 0) == doctest::Approx(std::exp(-t[k])).epsilon(1e-3));
    }

    // initial response from x0=2: y(t) = 2 e^{-t}
    auto   ss = tf.to_state_space().value();
    ColVec x0{2.0};
    auto   in = analysis::initial(ss, x0, t);
    for (size_t k = 0; k < t.size(); ++k) {
        CHECK(in.y[k][0] == doctest::Approx(2.0 * std::exp(-t[k])).epsilon(1e-3));
    }
}

TEST_CASE("step response of a 2x2 MIMO system separates input channels") {
    // Two decoupled first-order plants: A=diag(-1,-2), B=C=I, D=0.
    // Step on input j must drive only output j: y[k](i,j)=0 for i!=j.
    Matrix     A{{-1.0, 0.0}, {0.0, -2.0}};
    Matrix     B{{1.0, 0.0}, {0.0, 1.0}};
    Matrix     C{{1.0, 0.0}, {0.0, 1.0}};
    const auto sys = StateSpace{A, B, C};

    const auto s = analysis::step(sys, analysis::linspace(0.0, 5.0, 501));
    for (size_t k = 0; k < s.t.size(); ++k) {
        CHECK(s.y[k](0, 0) == doctest::Approx(1.0 - std::exp(-s.t[k])).epsilon(1e-3));
        CHECK(s.y[k](1, 1) == doctest::Approx(0.5 * (1.0 - std::exp(-2.0 * s.t[k]))).epsilon(1e-3));
        CHECK(s.y[k](0, 1) == doctest::Approx(0.0).epsilon(1e-9));
        CHECK(s.y[k](1, 0) == doctest::Approx(0.0).epsilon(1e-9));
    }
}

TEST_CASE("lsim drives a system with an arbitrary input (MIMO output)") {
    // 1/(s+1): step input via lsim should match the closed-form 1 - e^{-t}.
    // Two-output C = [1; 2] checks the MIMO result shape (y[k] is a ColVec).
    Matrix     A{{-1.0}};
    Matrix     B{{1.0}};
    Matrix     C{{1.0}, {2.0}};
    const auto sys = StateSpace{A, B, C};

    const auto                t = analysis::linspace(0.0, 5.0, 501);
    const std::vector<double> u(t.size(), 1.0); // unit step
    const auto                res = analysis::lsim(sys, u, t);

    REQUIRE(res.y.size() == t.size());
    for (size_t k = 0; k < t.size(); ++k) {
        const double expected = 1.0 - std::exp(-t[k]);
        CHECK(res.y[k][0] == doctest::Approx(expected).epsilon(1e-3));
        CHECK(res.y[k][1] == doctest::Approx(2.0 * expected).epsilon(1e-3));
    }
}

TEST_CASE("lsim returns empty result when u and time lengths disagree") {
    Matrix     A{{-1.0}};
    Matrix     B{{1.0}};
    Matrix     C{{1.0}};
    const auto sys = StateSpace{A, B, C};

    const auto                t = analysis::linspace(0.0, 1.0, 11);
    const std::vector<double> u_too_short(5, 1.0);
    const auto                bad = analysis::lsim(sys, u_too_short, t);
    CHECK(bad.t.empty());
    CHECK(bad.y.empty());
    CHECK(bad.x.empty());
}

TEST_CASE("discrete step/lsim empty when host grid Ts disagrees with sys.Ts") {
    // Discrete plant at 100 Hz; grid at 50 Hz must not silently re-label steps.
    StateSpace sys{
        .A = Matrix{{0.9}},
        .B = Matrix{{0.1}},
        .C = Matrix{{1.0}},
        .D = Matrix{{0.0}},
        .Ts = 0.01,
    };
    const auto t_bad = analysis::linspace(0.0, 0.1, 6); // dt = 0.02 ≠ 0.01
    CHECK(analysis::step(sys, t_bad).t.empty());
    CHECK(analysis::impulse(sys, t_bad).t.empty());

    const std::vector<double> u(t_bad.size(), 1.0);
    CHECK(analysis::lsim(sys, u, t_bad).t.empty());

    // Matching grid works
    const auto t_ok = analysis::linspace(0.0, 0.1, 11); // dt = 0.01
    const auto s = analysis::step(sys, t_ok);
    REQUIRE(s.t.size() == t_ok.size());
    REQUIRE_FALSE(s.y.empty());
}

TEST_CASE("TF step empty when companion realization fails") {
    TransferFunction<1, 2, double> bad{{1.0}, {0.0, 1.0}}; // leading den = 0
    const auto                     t = analysis::linspace(0.0, 1.0, 11);
    CHECK(analysis::step(bad, t).t.empty());
    CHECK(analysis::impulse(bad, t).t.empty());
}

TEST_CASE("step_info on a first-order system: no overshoot, known rise/settling") {
    // 1/(s+1): y=1-e^{-t}. Rise(10-90%)=ln(9)≈2.197, settle(2%)=ln(50)≈3.912.
    TransferFunction<1, 2, double> tf{{1.0}, {1.0, 1.0}};
    const auto                     info = analysis::step_info(*tf.to_state_space(), analysis::linspace(0.0, 10.0, 2001));

    CHECK(info.overshoot == doctest::Approx(0.0).epsilon(1e-6));
    CHECK(info.rise_time == doctest::Approx(2.197).epsilon(2e-2));
    CHECK(info.settling_time == doctest::Approx(3.912).epsilon(2e-2));
}

TEST_CASE("step_info on an underdamped 2nd-order system matches the overshoot formula") {
    // 1/(s^2+s+1): wn=1, zeta=0.5 → overshoot = exp(-pi*zeta/sqrt(1-zeta^2))*100 ≈ 16.3%.
    TransferFunction<1, 3, double> tf{{1.0}, {1.0, 1.0, 1.0}};
    const auto                     y = analysis::step(*tf.to_state_space(), analysis::linspace(0.0, 20.0, 4001));

    std::vector<double> sig, t = y.t;
    for (const auto& yk : y.y) {
        sig.push_back(yk(0, 0));
    }
    const auto info = analysis::step_info(sig, t, sig.back());
    CHECK(matlab::stepinfo(sig, t, sig.back()).settling_time == info.settling_time);
    CHECK(matlab::stepinfo(sig, t, sig.back(), 0.0, 0.05).settling_time == analysis::step_info(sig, t, sig.back(), {.fraction = 0.05}).settling_time);

    const double expected_os = std::exp(-std::numbers::pi_v<double> * 0.5 / std::sqrt(1.0 - 0.25)) * 100.0;
    CHECK(info.overshoot == doctest::Approx(expected_os).epsilon(2e-2));
    CHECK(info.peak > 1.0); // overshoots past the steady-state value of 1
}

TEST_CASE("matlab::stepinfo measures from yinit, 0 unless given, and its settling extremes from the rise (#505)") {
    //! y = y0 + (yf − y0)(1 − e^{−t}): each time in closed form, to the sample.
    const auto t = analysis::linspace(0.0, 20.0, 20001);
    const auto lag = [&](double y0, double yf) {
        std::vector<double> y;
        for (const double tk : t) {
            y.push_back(yf + ((y0 - yf) * std::exp(-tk)));
        }
        return y;
    };
    const auto unit = matlab::stepinfo(lag(0.0, 1.0), t, 1.0);
    CHECK(unit.rise_time == doctest::Approx(std::log(9.0)).epsilon(2e-3));
    CHECK(unit.settling_min == doctest::Approx(0.9).epsilon(2e-3)); // from 90 % of the change, not from the band's 98 %
    CHECK(unit.settling_max == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(analysis::step_info(lag(0.0, 1.0), t, 1.0).settling_min == doctest::Approx(0.98).epsilon(2e-3));

    //! From 5 to 7 and no yinit, the change is 7: at 10 % of it already, 90 % is 6.3 and the band is 0.14.
    const auto offset = matlab::stepinfo(lag(5.0, 7.0), t, 7.0);
    CHECK(offset.rise_time == doctest::Approx(std::log(2.0 / 0.7)).epsilon(2e-3));
    CHECK(offset.settling_time == doctest::Approx(std::log(2.0 / 0.14)).epsilon(2e-3));
    CHECK(offset.peak == doctest::Approx(7.0).epsilon(1e-6));

    const auto from5 = matlab::stepinfo(lag(5.0, 7.0), t, 7.0, 5.0);
    const auto ours = analysis::step_info(lag(5.0, 7.0), t, 7.0);
    CHECK(from5.rise_time == ours.rise_time);
    CHECK(from5.settling_time == ours.settling_time);
    CHECK(from5.settling_min == doctest::Approx(6.8).epsilon(2e-3));
    CHECK(from5.peak == doctest::Approx(2.0).epsilon(1e-6)); // MATLAB®'s peak is of |y − yinit|

    auto broken = lag(0.0, 1.0);
    broken[100] = damp::test::runtime_nan<double>();
    CHECK(matlab::stepinfo(broken, t, 1.0).overshoot == damp::numeric_limits<double>::max());
}

TEST_CASE("response_info reports extremes and settling of a signal") {
    // 1/(s+1) step: min at t=0 (=0), max →1, settles within 2% at ln(50)≈3.912.
    TransferFunction<1, 2, double> tf{{1.0}, {1.0, 1.0}};
    const auto                     resp = analysis::step(*tf.to_state_space(), analysis::linspace(0.0, 10.0, 2001));

    std::vector<double> sig, t = resp.t;
    for (const auto& yk : resp.y) {
        sig.push_back(yk(0, 0));
    }
    REQUIRE_FALSE(sig.empty());
    const auto info = analysis::response_info(sig, t, sig.back());

    CHECK(info.min == doctest::Approx(0.0).epsilon(1e-9));
    CHECK(info.min_time == doctest::Approx(0.0).epsilon(1e-9));
    CHECK(info.max == doctest::Approx(1.0).epsilon(1e-2));
    CHECK(info.settling_time == doctest::Approx(3.912).epsilon(2e-2));
}

TEST_CASE("pzmap of a transfer function finds poles and zeros") {
    // (s+2) / (s^2 + 3s + 2) = (s+2)/((s+1)(s+2)): zero at -2, poles at -1,-2.
    TransferFunction<2, 3, double> tf{{1.0, 2.0}, {1.0, 3.0, 2.0}};
    const auto                     pz = analysis::pzmap(tf);

    REQUIRE(pz.zeros.size() == 1);
    REQUIRE(pz.poles.size() == 2);
    CHECK(pz.zeros[0].real() == doctest::Approx(-2.0).epsilon(1e-9));

    // Poles are {-1, -2} in some order.
    double pmin = std::min(pz.poles[0].real(), pz.poles[1].real());
    double pmax = std::max(pz.poles[0].real(), pz.poles[1].real());
    CHECK(pmin == doctest::Approx(-2.0).epsilon(1e-9));
    CHECK(pmax == doctest::Approx(-1.0).epsilon(1e-9));
}

TEST_CASE("pzmap of a state matrix returns eigenvalue poles") {
    Matrix     A{{0.0, 1.0}, {-2.0, -3.0}}; // char poly s^2+3s+2 → -1,-2
    const auto pz = analysis::pzmap(A);

    REQUIRE(pz.poles.size() == 2);
    CHECK(pz.zeros.empty()); // a matrix alone has no zeros
    double pmin = std::min(pz.poles[0].real(), pz.poles[1].real());
    double pmax = std::max(pz.poles[0].real(), pz.poles[1].real());
    CHECK(pmin == doctest::Approx(-2.0).epsilon(1e-9));
    CHECK(pmax == doctest::Approx(-1.0).epsilon(1e-9));
}

TEST_CASE("pzmap of a state-space system adds the transmission zeros") {
    // (s + 4)/((s + 1)(s + 2)) in companion form
    const StateSpace sys{
        .A = Matrix{{0.0, 1.0}, {-2.0, -3.0}},
        .B = Matrix{{0.0}, {1.0}},
        .C = Matrix{{4.0, 1.0}},
    };
    const auto pz = analysis::pzmap(sys);
    REQUIRE(pz.poles.size() == 2);
    REQUIRE(pz.zeros.size() == 1);
    CHECK(pz.zeros[0].real() == doctest::Approx(-4.0).epsilon(1e-12));
    CHECK(pz.zeros[0].imag() == 0.0);
}

TEST_CASE("linspace and geomspace support float") {
    const auto lin = analysis::linspace(0.0f, 1.0f, 5);
    const auto log = analysis::geomspace(1.0f, 100.0f, 3);

    CHECK(std::is_same_v<typename decltype(lin)::value_type, float>);
    CHECK(std::is_same_v<typename decltype(log)::value_type, float>);

    CHECK(lin.front() == doctest::Approx(0.0f));
    CHECK(lin.back() == doctest::Approx(1.0f));
    CHECK(log.front() == doctest::Approx(1.0f));
    CHECK(log.back() == doctest::Approx(100.0f));
}

TEST_CASE("geomspace matches geometric progression and endpoints") {
    const auto g = analysis::geomspace(1.0, 1000.0, 4);
    REQUIRE(g.size() == 4);
    CHECK(g[0] == doctest::Approx(1.0));
    CHECK(g[1] == doctest::Approx(10.0).epsilon(1e-12));
    CHECK(g[2] == doctest::Approx(100.0).epsilon(1e-12));
    CHECK(g[3] == doctest::Approx(1000.0));

    CHECK(analysis::geomspace(-1.0, 1.0, 5).empty()); // mixed signs
    CHECK(analysis::geomspace(0.0, 10.0, 5).empty()); // zero endpoint
}

TEST_CASE("arange is half-open like NumPy") {
    const auto a = analysis::arange(0.0, 5.0, 1.0);
    REQUIRE(a.size() == 5);
    CHECK(a.front() == doctest::Approx(0.0));
    CHECK(a.back() == doctest::Approx(4.0));

    const auto b = analysis::arange(1.0, 4.0); // step 1
    REQUIRE(b.size() == 3);
    CHECK(b[0] == doctest::Approx(1.0));
    CHECK(b[2] == doctest::Approx(3.0));

    const auto c = analysis::arange(5.0); // 0..5
    REQUIRE(c.size() == 5);
    CHECK(c.back() == doctest::Approx(4.0));

    const auto d = analysis::arange(5.0, 0.0, -2.0);
    REQUIRE(d.size() == 3);
    CHECK(d[0] == doctest::Approx(5.0));
    CHECK(d[2] == doctest::Approx(1.0));

    CHECK(analysis::arange(0.0, 5.0, 0.0).empty());
    CHECK(analysis::arange(5.0, 0.0, 1.0).empty());
}

TEST_SUITE("Stability Analysis") {
    TEST_CASE("Discrete stability check - stable system") {
        // Stable discrete system: eigenvalues inside unit circle
        Matrix                    A{{0.5, 0.0}, {0.0, 0.8}};
        const StateSpace<2, 1, 1> sys{.A = A, .Ts = 1.0};
        CHECK(stability::is_stable(sys) == true);
        CHECK(stability::stability_margin(sys) > 0.0);
    }

    TEST_CASE("Discrete stability check - unstable system") {
        // Unstable: eigenvalue outside unit circle
        Matrix                    A{{1.5, 0.0}, {0.0, 0.5}};
        const StateSpace<2, 1, 1> sys{.A = A, .Ts = 1.0};
        CHECK(stability::is_stable(sys) == false);
        CHECK(stability::stability_margin(sys) < 0.0);
    }

    TEST_CASE("stability_margin of a system with no states reads no eigenvalue") {
        // A static gain (LQRResult::to_state_space) has no poles: no eigenvalue to start the search from.
        const StateSpace<0, 1, 1> continuous{};
        CHECK(stability::stability_margin(continuous) == std::numeric_limits<double>::max());
        const StateSpace<0, 1, 1> discrete{.Ts = 0.1};
        CHECK(stability::stability_margin(discrete) == 1.0);
    }

    TEST_CASE("closed_loop_poles returns finite poles when eigen converges") {
        // Diagonal A, zero K ⇒ poles are the open-loop eigenvalues (well-conditioned).
        // On non-convergence the API returns nullopt; here the happy path.
        Matrix A{{0.5, 0.0}, {0.0, 0.8}};
        Matrix B{{1.0}, {0.0}};
        Matrix K{{0.0, 0.0}};

        const auto found = stability::closed_loop_poles(A, B, K);
        REQUIRE(found.has_value());
        const auto& poles = *found;
        CHECK(damp::isfinite(poles[0].real()));
        CHECK(damp::isfinite(poles[0].imag()));
        CHECK(damp::isfinite(poles[1].real()));
        CHECK(damp::isfinite(poles[1].imag()));
        // Order is not guaranteed; both diagonal entries must appear.
        const double r0 = poles[0].real();
        const double r1 = poles[1].real();
        const double lo = (r0 < r1) ? r0 : r1;
        const double hi = (r0 < r1) ? r1 : r0;
        CHECK(lo == doctest::Approx(0.5));
        CHECK(hi == doctest::Approx(0.8));
    }
}

TEST_CASE("pzmap ignores leading-zero padding of a TF numerator") {
    const auto pz = analysis::pzmap(design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = 1.0}).tf);
    CHECK(pz.zeros.empty());
    REQUIRE(pz.poles.size() == 2);
    CHECK(pz.poles[0].abs() == doctest::Approx(2.0 * pi));

    TransferFunction<3, 3, double> tf{{0.0, 1.0, 2.0}, {1.0, 3.0, 2.0}};
    const auto                     pz2 = analysis::pzmap(tf);
    REQUIRE(pz2.zeros.size() == 1);
    CHECK(pz2.zeros[0].real() == doctest::Approx(-2.0));
}

TEST_CASE("Discrete impulse is the unit-pulse response") {
    StateSpace s{
        .A = Matrix{{0.5}},
        .B = Matrix{{1.0}},
        .C = Matrix{{1.0}},
        .D = Matrix{{0.25}},
        .Ts = 1.0,
    };
    const auto r = analysis::impulse(s, analysis::linspace(0.0, 3.0, 4));
    REQUIRE(r.y.size() == 4);
    CHECK(r.y[0](0, 0) == doctest::Approx(0.25)); // D
    CHECK(r.y[1](0, 0) == doctest::Approx(1.0));  // CB
    CHECK(r.y[2](0, 0) == doctest::Approx(0.5));  // CAB
    CHECK(r.y[3](0, 0) == doctest::Approx(0.25));
}

TEST_CASE("Non-uniform time grids are rejected") {
    TransferFunction<1, 2, double> tf{{1.0}, {1.0, 1.0}};
    const std::vector<double>      t{0.0, 0.1, 0.2, 0.5, 0.6};
    CHECK(analysis::step(tf, t).t.empty());
    // float linspace with a long horizon still counts as uniform
    TransferFunction<1, 2, float> tff{{1.0f}, {1.0f, 1.0f}};
    CHECK(analysis::step(tff, analysis::linspace(0.0f, 100.0f, 100001)).t.size() == 100001);
}

TEST_CASE("step_info flags a response that never reaches 90%") {
    const std::vector<double> t{0.0, 1.0, 2.0, 3.0};
    const std::vector<double> y{0.0, 0.2, 0.5, 0.6};
    const auto                info = analysis::step_info(y, t, 1.0);
    CHECK_FALSE(info.risen);
    CHECK(info.rise_time == doctest::Approx(0.0));
    CHECK(analysis::step_info(y, std::vector<double>{0.0, 1.0}, 1.0).peak == doctest::Approx(0.0));
}

TEST_CASE("response_info settles a decay to zero") {
    std::vector<double> t, y;
    for (int k = 0; k <= 1000; ++k) {
        t.push_back(k * 0.01);
        y.push_back(std::exp(-k * 0.01));
    }
    const auto info = analysis::response_info(y, t, 0.0);
    CHECK(matlab::lsiminfo(y, t, 0.0).settling_time == info.settling_time);
    CHECK(matlab::lsiminfo(y, t, 0.0, 0.1).settling_time == analysis::response_info(y, t, 0.0, {.fraction = 0.1}).settling_time);
    CHECK(info.settling_time == doctest::Approx(std::log(50.0)).epsilon(1e-2));
}

TEST_CASE("the measures of a run read a channel over a window, its times from the window's start") {
    // y₀ steps to 1 − e^{−t} at t = 0 and, from 10 s, to 2 − e^{−(t−10)}; y₁ is not looked at; x₀ = −y₀
    analysis::LsimResult<1, 2> run;
    for (int k = 0; k <= 2000; ++k) {
        const double t = k * 0.01;
        const double y = (t < 10.0) ? 1.0 - std::exp(-t) : 2.0 - std::exp(-(t - 10.0));
        run.t.push_back(t);
        run.y.push_back(ColVec{y, 99.0});
        run.x.push_back(ColVec{-y});
    }
    const auto second = analysis::step_info(run, 0, {10.0, 20.0}, 2.0);
    CHECK(second.settling_time == doctest::Approx(std::log(50.0)).epsilon(1e-2));
    CHECK(second.rise_time == doctest::Approx(std::log(9.0)).epsilon(1e-2));
    CHECK(second.overshoot == 0.0);
    CHECK(analysis::step_info(run, 0, {10.0, 20.0}, 2.0, {.fraction = 0.1}).settling_time == doctest::Approx(std::log(10.0)).epsilon(1e-2));
    CHECK(analysis::step_info(run, analysis::StateIndex{0}, {10.0, 20.0}, -2.0).settling_time == second.settling_time);
    CHECK(analysis::response_info(run, 0, {0.0, 5.0}, 1.0).max == doctest::Approx(1.0 - std::exp(-5.0)));

    // The error e^{−t} from 1 at 10 s: back within 0.1 at ln 10, ∫|e| = 1 and ∫e² = 1/2
    const auto error = analysis::error_info(run, 0, {10.0, 20.0}, 2.0, {.error = 0.1});
    CHECK(error.worst == doctest::Approx(1.0));
    CHECK(error.worst_time == 0.0);
    CHECK(error.recovered);
    CHECK(error.recovery_time == doctest::Approx(std::log(10.0)).epsilon(1e-2));
    CHECK(error.integral == doctest::Approx(1.0).epsilon(1e-2));
    CHECK(error.rms == doctest::Approx(std::sqrt(0.5 / 10.0)).epsilon(1e-2));
    CHECK(error.last == doctest::Approx(-std::exp(-10.0)));
    CHECK_FALSE(analysis::error_info(run, 0, {10.0, 11.0}, 2.0, {.error = 0.1}).recovered);
    CHECK(analysis::error_info(run, 0, {50.0, 60.0}, 2.0).worst == 0.0); // no sample there
    const auto leaves = [](const std::vector<double>& errors) {          // a sample a second over 6 s, the band 0.5
        analysis::LsimResult<1, 1> at;
        for (const double e : errors) {
            at.t.push_back(static_cast<double>(at.t.size()));
            at.y.push_back(ColVec{e});
        }
        return analysis::error_info(at, 0, {0.0, 6.0}, 0.0, {.error = 0.5});
    };
    CHECK(leaves({0.0, 5.0, 0.0, 0.0, 0.0, 0.0}).recovery_time == 2.0);
    CHECK(leaves({0.0, 5.0, 0.0, 5.0, 5.0, 5.0}).recovery_time == 6.0); // out again at the end
    CHECK(leaves({5.0, 5.0}).recovery_time == 6.0);
    CHECK(leaves({0.0, 0.0}).recovery_time == 0.0);
    CHECK(leaves({}).recovery_time == 6.0);
    const auto jump = [] { // two samples at one time, before and after an event
        analysis::LsimResult<1, 1> at;
        at.t = {1.0, 1.0};
        at.y = {ColVec{0.0}, ColVec{3.0}};
        return analysis::error_info(at, 0, {0.0, 2.0}, 0.0);
    }();
    CHECK(damp::isfinite(jump.rms)); // no time passes
    CHECK(jump.rms == 0.0);
    CHECK(jump.worst == 3.0);
}

TEST_CASE("command_info counts a command's travel, reversals and time on its limits") {
    // A command per second, held: onto the upper limit, off it and back, then down to the lower one
    struct Run {
        std::vector<double>    t{0.0, 7.0};
        std::vector<ColVec<1>> u{ColVec{0.0}, ColVec{0.0}};
        std::vector<double>    t_tick{0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        std::vector<ColVec<1>> command{ColVec{0.0}, ColVec{1.0}, ColVec{1.0}, ColVec{0.5}, ColVec{1.0}, ColVec{-1.0}, ColVec{-1.0}};
    };
    const auto info = analysis::command_info(Run{}, 0, {0.0, 7.0}, {.lower = -1.0, .upper = 1.0});
    CHECK(info.peak == 1.0);
    CHECK(info.min == -1.0);
    CHECK(info.travel == doctest::Approx(1.0 + 0.5 + 0.5 + 2.0));
    CHECK(info.reversals == 3);
    CHECK(info.landings == 2); // a move from one limit to the other stays on a limit
    CHECK(info.time_at_upper == doctest::Approx(3.0));
    CHECK(info.time_at_lower == doctest::Approx(2.0));
    CHECK(analysis::command_info(Run{}, 0, {1.0, 2.0}).reversals == 0);

    // A tick's time k·Ts rounds to either side of the window's start written as a literal: 11 × 0.03 < 0.33
    volatile double Ts = 0.03;
    Run             ticks{};
    ticks.t_tick = {10.0 * Ts, 11.0 * Ts, 12.0 * Ts};
    ticks.command = {ColVec{0.0}, ColVec{7.0}, ColVec{1.0}};
    CHECK(analysis::command_info(ticks, 0, {0.33, 1.0}).peak == 7.0);
    // A float law's limit of 3.3 is under the double's
    Run near;
    near.command.assign(7, ColVec{static_cast<double>(3.3f)});
    CHECK(analysis::command_info(near, 0, {0.0, 7.0}, {.lower = -3.3, .upper = 3.3}).time_at_upper == doctest::Approx(7.0));
}
