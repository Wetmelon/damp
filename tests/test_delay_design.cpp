// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Design families on a plant with an input delay. The delay is part of the model,
// discretize(plant, Ts, design::InputDelay<N>{θ}): NX + N·NU states, the delay states v(k−1) … v(k−N) last.
// Every design takes that model like any other plant, with zero weight on the delay state. A
// measured-state law reads [x; u(k−1)], the last applied input appended by the caller; a Kalman
// filter estimates the delay state like any other state. The design on the delayed model holds
// the loop; the same design on the delay-blind model does not. The true plants are the
// delay-state form (tests/delay_state_form.hpp), built independently of discretize.
//
// A late reading, OutputDelay<M>{θ}, is an option of the filter designs alone: the filter carries
// the delay states of the readings already taken, the gain reads none of them.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "delay_state_form.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;

/// Lightly damped mass-spring (ω = 2 rad/s, ζ = 0.1): position, speed; force in; position out.
/// Process noise on both states, measurement noise on the reading.
constexpr StateSpace<2, 1, 1, double, 2, 1> mass_spring() {
    StateSpace<2, 1, 1, double, 2, 1> s{};
    s.A(0, 1) = 1.0;
    s.A(1, 0) = -4.0;
    s.A(1, 1) = -0.4;
    s.B(1, 0) = 1.0;
    s.C(0, 0) = 1.0;
    return s; // G = I, H = I by default
}

/// A structured input sequence.
double u_at(int k) {
    return (k < 0) ? 0.0 : std::sin(0.037 * k) + ((k / 150) % 2 == 0 ? 0.5 : -0.5);
}

const auto kUndelayed = discretize(mass_spring(), kTs).value();
const auto kDelayed = discretize(mass_spring(), kTs, design::InputDelay{kTs}).value(); // the design model: one whole period
const auto kTrue1 = test::delay_state_form<1>(mass_spring(), kTs, kTs);                // the true plant: one whole period
const auto kTrue2 = test::delay_state_form<2>(mass_spring(), kTs, 2.0 * kTs);          // two periods, a model built by hand

/// The weight on the position alone, on the delayed model: none on the speed or the delay state.
constexpr Matrix<3, 3> position_weight(double q) {
    return Matrix<3, 3>{{q, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
}

/// The process noise on the plant states as given (G = I), as the offset-free designs model it;
/// the delay state of the delayed model gets none.
const auto kUndelayedG = [] {
    auto s = kUndelayed;
    s.G = Matrix<2, 2>::identity();
    return s;
}();
const auto kDelayedG = [] {
    auto s = kDelayed;
    s.G = Matrix{{1.0, 0.0}, {0.0, 1.0}, {0.0, 0.0}};
    return s;
}();

/// A load at the plant input, not delayed with the command: B_d = Γ on the plant states, 0 on the delay state.
const Matrix<3, 1> kLoadOnPlant{{kUndelayed.B(0, 0)}, {kUndelayed.B(1, 0)}, {0.0}};

/// The true plant: a delay-augmented model (exact; see test_input_delay.cpp). A load adds to the
/// command, so it is delayed with it.
template<size_t N>
struct Truth {
    StateSpace<N, 1, 1, double, 2, 1> m{};
    ColVec<N>                         x{};
    ColVec<1>                         y() const { return ColVec<1>(m.C * x); }
    [[nodiscard]] double              position() const { return x[0]; }
    ColVec<2>                         plant() const { return ColVec<2>{x[0], x[1]}; }
    void                              step(double u, double load = 0.0) { x = m.A * x + m.B * ColVec<1>{u + load}; }
};

/// The delayed model's state as a measured-state law reads it: the plant state and the input applied last period.
ColVec<3> with_last_input(const ColVec<2>& x, double u_last) {
    return ColVec<3>{x[0], x[1], u_last};
}

/// Largest |value| over the last quarter of a run: ≈ 0 when the loop holds.
struct Tail {
    double worst = 0.0;
    void   add(int k, int n, double v) {
        if (4 * k >= 3 * n) {
            worst = std::max(worst, std::abs(v));
        }
    }
};

/// The inputs a law applied, newest first: what the caller of a measured-state law keeps for the delay states.
template<size_t N>
struct AppliedInputs {
    ColVec<N> u{};

    void push(double v) {
        for (size_t j = N - 1; j > 0; --j) {
            u[j] = u[j - 1];
        }
        u[0] = v;
    }

    ColVec<2 + N> after(const ColVec<2>& x) const {
        ColVec<2 + N> out{};
        out[0] = x[0];
        out[1] = x[1];
        for (size_t j = 0; j < N; ++j) {
            out[2 + j] = u[j];
        }
        return out;
    }
};

/// The position weight on N delay states' model: none on the speed or the delay states.
template<size_t N>
Matrix<2 + N, 2 + N> position_weight_on(double q) {
    return blkdiag(Matrix<2, 2>{{q, 0.0}, {0.0, 0.0}}, Matrix<N, N>{});
}

/// design::observer on a model with N delay states: the plant's poles as asked, the delay states' at 0, and the error gone on the true plant.
template<size_t N>
void check_placed_observer(double Ts) {
    constexpr size_t NS = 2 + N;
    CAPTURE(N);
    const auto                model = discretize(mass_spring(), Ts, design::InputDelay<N>{static_cast<double>(N) * Ts}).value();
    design::ObserverPoles<NS> poles{};
    poles.poles[0] = complex<double>{0.9, 0.0};
    poles.poles[1] = complex<double>{0.92, 0.0};
    const auto placed = design::observer(model, poles);
    REQUIRE(placed.success);
    CHECK(placed.is_stable());
    FixedGainObserver observer{placed};
    ColVec<NS>        x0{};
    x0[0] = 1.0;
    Truth<NS> t{test::delay_state_form<N>(mass_spring(), Ts, static_cast<double>(N) * Ts), x0};
    Tail      e;
    for (int k = 0; k < 600; ++k) {
        observer.update(t.y());
        e.add(k, 600, std::abs(observer.state_estimate()[0] - t.x[0]) + std::abs(observer.state_estimate()[1] - t.x[1]));
        observer.predict(ColVec<1>{u_at(k)});
        t.step(u_at(k));
    }
    CHECK(e.worst < 1e-9);
}

/// Every estimator, from a wrong initial state: the delay states known, the plant's estimate the undelayed filter's.
template<size_t N>
void check_estimators(double theta) {
    constexpr size_t NS = 2 + N;
    constexpr int    n = 3000;
    const auto       model = discretize(mass_spring(), kTs, design::InputDelay<N>{theta}).value();
    const auto       truth = test::delay_state_form<N>(mass_spring(), kTs, theta);
    const Matrix     Qn{{1e-6, 0.0}, {0.0, 1e-4}};
    ColVec<NS>       x0{};
    x0[0] = 1.0;

    const design::KalmanNoise<2, 1> noise{.Q = Qn, .R = 1e-6};
    const auto                      filter = design::kalman(model, noise);
    const auto                      undelayed = design::kalman(kUndelayed, noise);
    REQUIRE(filter.success);
    REQUIRE(undelayed.success);
    CHECK((Matrix<2, 1>(mat::block<2, 1>(filter.M, 0, 0)) - undelayed.M).norm() <= 1e-9 * undelayed.M.norm());
    CHECK(Matrix<N, 1>(mat::block<N, 1>(filter.M, 2, 0)).norm() == 0.0); // a command already sent is known

    const auto run = [&](auto& est, const char* name) {
        CAPTURE(name);
        Truth<NS> t{truth, x0};
        Tail      e;
        for (int k = 0; k < n; ++k) {
            est.update(t.y());
            const auto x_hat = [&] {
                if constexpr (requires { est.state_estimate(); }) {
                    return est.state_estimate();
                } else {
                    return est.state();
                }
            }();
            e.add(k, n, std::abs(x_hat[0] - t.x[0]) + std::abs(x_hat[1] - t.x[1]));
            est.predict(ColVec<1>{u_at(k)});
            t.step(u_at(k));
        }
        CHECK(e.worst < 1e-6);
    };
    FixedGainObserver fixed{filter};
    run(fixed, "Kalman gain");
    KalmanFilter recursive{model, {.Q = Qn, .R = 1e-6}};
    run(recursive, "recursive Kalman");

    const auto art = design::mhe<6>(model, design::KalmanNoise{.Q = Qn, .R = 1e-6});
    REQUIRE(art.success);
    MHE<MheShape{.nx = NS, .nu = 1, .ny = 1, .nh = 6}, double> mhe{art};
    Truth<NS>                                                  t{truth, x0};
    Tail                                                       e;
    for (int k = 0; k < n; ++k) {
        const auto x_hat = mhe.step(t.y(), ColVec<1>{u_at(k - 1)});
        e.add(k, n, x_hat[1] - t.x[1]);
        t.step(u_at(k));
    }
    CHECK(e.worst < 1e-6);
}

/// The mass-spring with d as a state of no dynamics, d pushing the mass through @p Bd and reaching
/// the reading through @p Cd: [x; d], [A, B_d; 0, 0] read through [C, C_d].
StateSpace<3, 1, 1> held_disturbance(const Matrix<2, 1>& Bd, const Matrix<1, 1>& Cd) {
    const auto          p = mass_spring();
    StateSpace<3, 1, 1> s{};
    s.A.block<2, 2>(0, 0) = p.A;
    s.A.block<2, 1>(0, 2) = Bd;
    s.B.block<2, 1>(0, 0) = p.B;
    s.C.block<1, 2>(0, 0) = p.C;
    s.C.block<1, 1>(0, 2) = Cd;
    return s;
}

/// The largest gap in A, B, C and D between a filter's model, [x; delay states; d], and @p held,
/// discretize's model of held_disturbance, [x; d; delay states].
template<size_t N, size_t NW, size_t NV>
double held_model_gap(const StateSpace<N, 1, 1, double, NW, NV>& filter, const StateSpace<N, 1, 1>& held) {
    const auto at = [](size_t i) { return (i < 2) ? i : ((i + 1 < N) ? i + 1 : size_t{2}); }; // the filter's state i in held's order
    double     gap = std::abs(filter.D(0, 0) - held.D(0, 0));
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            gap = std::max(gap, std::abs(filter.A(i, j) - held.A(at(i), at(j))));
        }
        gap = std::max(gap, std::abs(filter.B(i, 0) - held.B(at(i), 0)));
        gap = std::max(gap, std::abs(filter.C(0, i) - held.C(0, at(i))));
    }
    return gap;
}

/// The noise of one period on [x; d; the late reading], q on the force and @p walk on d, both forces on
/// the plant @p p of 2 states: ẋ = Ax + B(d + w), ḋ = w_d, and the reading Cx + Dd taken @p s into the
/// period. An integral by Simpson's rule on the impulse responses, beside the design's Van Loan.
Matrix<4, 4> walked_noise(const StateSpace<2, 1, 1, double, 1, 1>& p, double q, double walk, double Ts, double s) {
    constexpr int n = 400;
    Matrix<3, 3>  Ac{};
    Ac.block<2, 2>(0, 0) = p.A;
    Ac.block<2, 1>(0, 2) = p.B;
    const Matrix<3, 1> w{{p.G(0, 0)}, {p.G(1, 0)}, {0.0}};
    const Matrix<3, 1> wd{{0.0}, {0.0}, {1.0}};
    const Matrix<1, 3> R{{p.C(0, 0), p.C(0, 1), p.D(0, 0)}};
    const auto         arrived = [&](double t, const Matrix<3, 1>& from) { return mat::expm(Ac * t).value() * from; };
    Matrix<4, 4>       Q{};
    const auto         add = [&](double from, double to) { // the impulses of that part of the period
        const double h = (to - from) / n;
        for (int i = 0; i <= n; ++i) {
            const double at = from + (h * i);
            const double rule = ((i == 0 || i == n) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0)) * h / 3.0;
            const auto   response = [&](const Matrix<3, 1>& push, double density) {
                const Matrix<3, 1> end = arrived(Ts - at, push);
                const double       read = (to <= s) ? (R * arrived(s - at, push))(0, 0) : 0.0;
                const Matrix<4, 1> all{{end(0, 0)}, {end(1, 0)}, {end(2, 0)}, {read}};
                Q = Q + (all * all.t() * (density * rule));
            };
            response(w, q);
            response(wd, walk);
        }
    };
    if (s > 0.0) {
        add(0.0, s);
    }
    add(s, Ts);
    return Q;
}

/// The largest gap between the noise of a filter's model on [x; delay states; d], its late reading's first
/// delay state at @p late (0: none), and @p by_hand (walked_noise), each entry in the deviations of its two.
template<size_t N>
double noise_gap(const Matrix<N, N>& Q, const Matrix<4, 4>& by_hand, size_t late) {
    const size_t at[4] = {0, 1, N - 1, late};
    double       gap = 0.0;
    for (size_t i = 0; i < ((late > 0) ? 4U : 3U); ++i) {
        for (size_t j = 0; j < ((late > 0) ? 4U : 3U); ++j) {
            const double unit = std::sqrt(by_hand(i, i) * by_hand(j, j));
            gap = std::max(gap, (unit > 0.0) ? std::abs(Q(at[i], at[j]) - by_hand(i, j)) / unit : std::abs(Q(at[i], at[j])));
        }
    }
    return gap;
}

/// A force on the mass that the reading also sees, and the noise of a filter estimating it: the plant's and the reading's, and the force's walk.
const Matrix                    kForce{{0.0}, {1.0}};
const Matrix                    kBias{{0.5}};
const design::KalmanNoise<2, 1> kHeldNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-6}}};
const double                    kHeldWalk = 1e-2;

} // namespace

TEST_SUITE("Design on the delayed model") {
    TEST_CASE("LQR on the delayed model holds a loop that the delay-blind design loses") {
        // The per-step weights Q/R = 1e8 put the delay-blind loop's poles near 100 rad/s
        // (|z| ≈ 0.5, ω·Ts ≈ 1); one whole sample of delay moves two of them outside the unit
        // circle (|z| ≈ 1.22). The design on the delayed model plans with the command landing a
        // period late; it measures the last applied input as its third state.
        const Matrix R{{1e-4}};
        const auto   naive = design::state_feedback(kUndelayed, design::LQRCost{.Q = Matrix{{1e4, 0.0}, {0.0, 0.0}}, .R = R});
        const auto   aware = design::state_feedback(kDelayed, design::LQRCost{.Q = position_weight(1e4), .R = R});
        REQUIRE(naive.success);
        CHECK(within_ulps(naive.K, design::detail::discrete_lqr(kUndelayed.A, kUndelayed.B, Matrix{{1e4, 0.0}, {0.0, 0.0}}, R).K, 64.0)); // the bare gain's, to the rounding of two instantiations
        REQUIRE(aware.success);
        CHECK(aware.is_stable());

        constexpr int                          n = 600;
        Truth<3>                               a{kTrue1, ColVec{1.0, 0.0, 0.0}};
        Truth<3>                               b = a;
        LQR                                    ka{aware};
        LQR<LqShape{.nx = 2, .nu = 1}, double> kb{naive};
        double                                 u_last = 0.0;
        Tail                                   ta;
        Tail                                   tb;
        for (int k = 0; k < n; ++k) {
            const double u = ka.step(with_last_input(a.plant(), u_last));
            a.step(u);
            u_last = u;
            b.step(std::clamp(kb.step(b.plant()), -1e6, 1e6));
            ta.add(k, n, a.position());
            tb.add(k, n, b.position());
        }
        CHECK(ta.worst < 1e-6);
        CHECK(tb.worst > 1.0); // unstable through one sample of delay
    }

    TEST_CASE("a Kalman filter on the delayed model, fed the command, converges on the true state; the delay-blind filter lags") {
        // The delay state is a state of the filter's model: the filter takes the command when it is
        // sent and carries it until the plant receives it. The delay-blind filter takes the
        // command to act at once. A fraction of a period and a whole one; the plant starts away
        // from the estimate.
        const Matrix Qn{{1e-6, 0.0}, {0.0, 1e-4}};
        const Matrix Rn{{1e-6}};
        for (const double theta : {0.4 * kTs, kTs}) {
            const auto                                                          model = discretize(mass_spring(), kTs, design::InputDelay{theta}).value();
            FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1}, double> aware{design::kalman(model, design::KalmanNoise{.Q = Qn, .R = Rn})};
            FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> naive{design::kalman(kUndelayed, design::KalmanNoise{.Q = Qn, .R = Rn})};
            Truth<3>                                                            t{test::delay_state_form<1>(mass_spring(), kTs, theta), ColVec{0.5, -0.2, 0.0}};
            Tail                                                                ea;
            Tail                                                                eb;
            constexpr int                                                       n = 2000;
            for (int k = 0; k < n; ++k) {
                const ColVec<1> y = t.y();
                const ColVec<1> u{u_at(k)};
                aware.update(y);
                naive.update(y);
                ea.add(k, n, aware.state()[1] - t.x[1]);
                eb.add(k, n, naive.state()[1] - t.x[1]);
                aware.predict(u); // the command as sent
                naive.predict(u);
                t.step(u[0]);
            }
            CHECK(ea.worst < 1e-9);
            CHECK(eb.worst > 1e-3);
        }
    }

    TEST_CASE("LQGI on the delayed model tracks a step under a load about its reference point; the delay-blind LQGI goes unstable") {
        // One sample of input delay. The reference point is on the model's states: the plant at
        // rest at 0.3 and, in the delay state, the input that holds it there, u* = 4·0.3 (the
        // spring), which is also the input reference. The integrator takes up the load.
        const Matrix              Qi{{1e6}}; // on ∫e
        const Matrix              R{{1e-7}};
        const design::KalmanNoise noise{.Q = Matrix<2, 2>::identity(), .R = Matrix{{1e-6}}};
        const auto                aware = design::state_feedback(kDelayed, design::LQRCost{.Q = position_weight(1e3), .R = R}, noise, design::IntegralAction{.Q = Qi});
        const auto                naive = design::state_feedback(kUndelayed, design::LQRCost{.Q = Matrix{{1e3, 0.0}, {0.0, 0.0}}, .R = R}, noise, design::IntegralAction{.Q = Qi});
        REQUIRE(aware.success);
        REQUIRE(naive.success);
        LQGI            ca{aware};
        LQGI            cb{naive};
        Truth<3>        a{kTrue1};
        Truth<3>        b{kTrue1};
        const double    u_star = 4.0 * 0.3;
        const ColVec    r{0.3};
        const ColVec<1> u_ref{u_star};
        Tail            ta;
        Tail            tb;
        constexpr int   n = 2000;
        for (int k = 0; k < n; ++k) {
            a.step(ca.step(r, ColVec<3>{0.3, 0.0, u_star}, u_ref, a.y()), 0.2);
            b.step(std::clamp(cb.step(r, ColVec{0.3, 0.0}, u_ref, b.y()), -1e6, 1e6), 0.2);
            ta.add(k, n, a.position() - 0.3);
            tb.add(k, n, b.position() - 0.3);
        }
        CHECK(ta.worst < 1e-4);
        CHECK(tb.worst > 1e-2);
    }

    TEST_CASE("LQI on [x; u(k−1)] and LQGI on the reading, a fraction of a period and a whole one, offset-free under a load") {
        // The delayed model of each delay; the true plant is the delay-state form of each. The LQI
        // reads the plant state and the input it applied last period; the LQGI the position alone.
        const Matrix Qi{{1e3}}; // on ∫e dt
        const Matrix R{{1e-4}};
        for (const double theta : {0.4 * kTs, kTs}) {
            const auto model = discretize(mass_spring(), kTs, design::InputDelay{theta}).value();
            const auto lqi = design::state_feedback(model, design::LQRCost{.Q = position_weight(1e3), .R = R}, design::IntegralAction{.Q = Qi});
            const auto lqgi = design::state_feedback(model, design::LQRCost{.Q = position_weight(1e3), .R = R}, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 1e-6}, design::IntegralAction{.Q = Qi});
            REQUIRE(lqi.success);
            REQUIRE(lqgi.success);
            LQI           li{lqi};
            LQGI          lg{lqgi};
            const auto    truth = test::delay_state_form<1>(mass_spring(), kTs, theta);
            Truth<3>      a{truth};
            Truth<3>      b{truth};
            const ColVec  r{0.3};
            double        u_last = 0.0;
            Tail          ta;
            Tail          tb;
            constexpr int n = 3000;
            for (int k = 0; k < n; ++k) {
                const double u = li.step(r, with_last_input(a.plant(), u_last));
                a.step(u, 0.2);
                u_last = u;
                b.step(lg.step(r, b.y()), 0.2);
                ta.add(k, n, a.position() - 0.3);
                tb.add(k, n, b.position() - 0.3);
            }
            CHECK(ta.worst < 1e-4);
            CHECK(tb.worst < 1e-4);
        }
    }

    TEST_CASE("the offset-free LQG on the delayed model tracks a moving reference, its feedforward one period ahead") {
        // The delay state holds the input the plant receives this period, so the reference point
        // for the delayed model is [x*(t); u*(t)] with the input reference u*(t + Ts): the
        // command leads the plant by the delay, and x_ref(k+1) = A·x_ref(k) + B·u_ref(k) holds
        // in the delay state row. u* is the exact force that moves the mass-spring along
        // x* = 0.2·sin(ωt); the plant holds each sample of it for a period, the residual the
        // stiff loop leaves of that is below a micrometre. At R = 1e-7 the delay-blind law is
        // fast enough that the delay destabilizes it.
        const Matrix              R{{1e-7}};
        const design::KalmanNoise noise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-6}}};
        const auto                aware = design::state_feedback(kDelayedG, design::LQRCost{.Q = position_weight(1e4), .R = R}, noise, design::CustomDisturbance{.Bd = kLoadOnPlant, .walk = 1e-2});
        const auto                naive = design::state_feedback(kUndelayedG, design::LQRCost{.Q = Matrix{{1e4, 0.0}, {0.0, 0.0}}, .R = R}, noise, design::CustomDisturbance{.Bd = kUndelayedG.B, .walk = 1e-2});
        REQUIRE(aware.success);
        REQUIRE(naive.success);

        LQG              ca{aware};
        LQG              cc{aware}; // the same law, its feedforward not led
        LQG              cb{naive};
        Truth<3>         a{kTrue1};
        Truth<3>         c{kTrue1};
        Truth<3>         b{kTrue1};
        constexpr double w = 1.5;
        const auto       x_star = [](double t) { return ColVec<2>{0.2 * std::sin(w * t), 0.2 * w * std::cos(w * t)}; };
        const auto       u_star = [](double t) { return (0.2 * (4.0 - w * w) * std::sin(w * t)) + (0.4 * 0.2 * w * std::cos(w * t)); };
        Tail             ta;
        Tail             tc;
        Tail             tb;
        constexpr int    n = 2000;
        for (int k = 0; k < n; ++k) {
            const double    t = k * kTs;
            const ColVec<2> xs = x_star(t);
            ta.add(k, n, a.position() - xs[0]); // x(k) against x*(t_k)
            tc.add(k, n, c.position() - xs[0]);
            tb.add(k, n, b.position() - xs[0]);
            const ColVec<3> x_ref{xs[0], xs[1], u_star(t)};
            a.step(ca.step({}, x_ref, ColVec<1>{u_star(t + kTs)}, a.y()), 0.3);
            c.step(cc.step({}, x_ref, ColVec<1>{u_star(t)}, c.y()), 0.3);
            b.step(std::clamp(cb.step({}, xs, ColVec<1>{u_star(t)}, b.y()), -1e6, 1e6), 0.3);
        }
        CHECK(ta.worst < 2e-6); // of the 0.2 amplitude, under the load
        CHECK(ta.worst < tc.worst);
        CHECK(ca.disturbance_estimate() == doctest::Approx(0.3).epsilon(1e-3));
        CHECK(tb.worst > 0.1);
    }

    TEST_CASE("MHE on a hand-built delay-augmented model, Q sized to the plant, tracks the true state") {
        const Matrix Qn{{1e-6, 0.0}, {0.0, 1e-4}};
        const auto   art = design::mhe<10>(kTrue2, design::KalmanNoise{.Q = Qn, .R = 1e-6}); // G leaves the delay states noise-free
        REQUIRE(art.success);
        MHE<MheShape{.nx = 4, .nu = 1, .ny = 1, .nh = 10}, double> mhe{art};
        Truth<4>                                                   t{kTrue2};
        Tail                                                       e;
        constexpr int                                              n = 1200;
        for (int k = 0; k < n; ++k) {
            const auto x_hat = mhe.step(t.y(), ColVec<1>{u_at(k - 1)});
            e.add(k, n, x_hat[1] - t.x[1]);
            t.step(u_at(k));
        }
        CHECK(e.worst < 1e-9);
    }

    TEST_CASE("the estimators take N delay states: whole samples, a fraction, spare capacity") {
        check_estimators<2>(2.0 * kTs);
        check_estimators<5>(5.0 * kTs);
        check_estimators<3>(2.4 * kTs);
        check_estimators<5>(2.4 * kTs);
    }

    TEST_CASE("LQR on N delay states is the delay-free LQR on the state the command will meet") {
        // K = K₀·[Aᴺ, B, A·B, …, Aᴺ⁻¹·B]: the delay states are newest first, and the newest has the
        // longest to travel, so x(k+N) = Aᴺx + Σⱼ Aʲ⁻¹·B·v(k−j).
        constexpr size_t N = 5;
        const auto       model = discretize(mass_spring(), kTs, design::InputDelay<N>{N * kTs}).value();
        const auto       free = design::state_feedback(kUndelayed, design::LQRCost{.Q = Matrix{{1e4, 0.0}, {0.0, 0.0}}, .R = Matrix{{1e-4}}});
        const auto       held = design::state_feedback(model, design::LQRCost{.Q = position_weight_on<N>(1e4), .R = Matrix{{1e-4}}});
        REQUIRE(free.success);
        REQUIRE(held.success);
        Matrix<1, 2 + N> expected{};
        Matrix<2, 2>     power = Matrix<2, 2>::identity();
        for (size_t j = 0; j < N; ++j) {
            expected(0, 2 + j) = (free.K * (power * kUndelayed.B))(0, 0);
            power = power * kUndelayed.A;
        }
        const Matrix<1, 2> on_plant = free.K * power;
        expected(0, 0) = on_plant(0, 0);
        expected(0, 1) = on_plant(0, 1);
        CHECK((held.K - expected).norm() <= 1e-9 * expected.norm());
    }

    TEST_CASE("a clamped command: the filter's delay states hold what back_calculate recorded") {
        constexpr size_t N = 3;
        constexpr size_t NS = 2 + N;
        const auto       model = discretize(mass_spring(), kTs, design::InputDelay<N>{N * kTs}).value();
        const auto       truth = test::delay_state_form<N>(mass_spring(), kTs, N * kTs);
        const auto       res = design::state_feedback(model, design::LQRCost{.Q = position_weight_on<N>(1e4), .R = Matrix{{1e-4}}}, design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1e-6});
        REQUIRE(res.success);
        LQG        law{res};
        ColVec<NS> x0{};
        x0[0] = 1.0;
        Truth<NS>        t{truth, x0};
        AppliedInputs<N> applied;
        double           worst = 0.0;
        int              clamped = 0;
        for (int k = 0; k < 300; ++k) {
            law.update(t.y());
            const double requested = law.control();
            const double u = std::clamp(requested, -0.5, 0.5);
            clamped += (u != requested) ? 1 : 0;
            law.back_calculate(ColVec<1>{u});
            law.predict();
            applied.push(u);
            t.step(u);
            for (size_t j = 0; j < N; ++j) {
                worst = std::max(worst, std::abs(law.state_estimate()[2 + j] - applied.u[j]));
            }
        }
        CHECK(clamped > 10);
        CHECK(worst < 1e-12);
    }

    TEST_CASE("a placed observer on N delay states: their poles at 0, and every delay state read") {
        //! Two or more delay states repeat the pole at 0, and the placement on (A, C A) then turned on
        //! roundoff: refused at some Ts, and at Ts = 0.01 only under -O3.
        for (const double Ts : {0.001, 0.01, 0.1, 0.5}) {
            CAPTURE(Ts);
            check_placed_observer<1>(Ts);
            check_placed_observer<2>(Ts);
            check_placed_observer<3>(Ts);
            check_placed_observer<5>(Ts);
        }

        // Delay states the plant never reads cannot be observed: refused, where the Kalman gain takes them.
        const auto               spare = discretize(mass_spring(), kTs, design::InputDelay<3>{1.0 * kTs}).value();
        design::ObserverPoles<5> poles{};
        poles.poles[0] = complex<double>{0.9, 0.0};
        poles.poles[1] = complex<double>{0.92, 0.0};
        CHECK(design::observer(spare, poles).status == design::DesignStatus::not_placeable);

        // A pole the pinned mode cannot have is still refused, with the fallback in the way.
        const auto                  whole = discretize(mass_spring(), kTs, design::InputDelay<2>{2.0 * kTs}).value();
        const design::ObserverPoles slow{0.9, 0.92, 0.5, 0.6};
        CHECK(design::observer(whole, slow).status == design::DesignStatus::not_placeable);

        //! A⁺L is a gain only where A M = L. It was accepted on the poles it showed, with a tolerance
        //! that grew with the gain: unstable observers at a faster Ts, ρ = 1.6 at 1 ms.
        for (const double ts : {1e-3, 1e-4}) {
            CAPTURE(ts);
            const auto fast = discretize(mass_spring(), ts, design::InputDelay<2>{2.0 * ts}).value();
            CHECK(design::observer(fast, slow).status == design::DesignStatus::not_placeable);
        }
        CHECK(design::observer(kDelayed, design::ObserverPoles{0.7, 0.7, 0.7}).status == design::DesignStatus::not_placeable);
    }

    TEST_CASE("a disturbance in G is discretized with the plant and kept off the delay state") {
        auto plant = mass_spring();
        plant.G = Matrix{{0.0, 0.0}, {0.0, 1.0}}; // a force on the mass, the second column
        const auto plain = discretize(plant, kTs).value();
        const auto delayed = discretize(plant, kTs, design::InputDelay{0.4 * kTs}).value();
        CHECK(within_ulps(Matrix<2, 2>(delayed.G.block<2, 2>(0, 0)), plain.G, 64.0)); // the plant's ZOH, to the rounding of two discretizations
        CHECK(Matrix<1, 2>(delayed.G.block<1, 2>(2, 0)).norm() == 0.0);               // not delayed with the command
        CHECK(std::abs(plain.G(0, 1) - plain.B(0, 0)) < 1e-15);                       // the same ZOH as the input
        CHECK(std::abs(plain.G(1, 1) - plain.B(1, 0)) < 1e-15);
    }

    TEST_CASE("a late reading: the filter on it is the one on the hand-built model, its noise up to when the reading was taken") {
        // Whole samples: the reading's delay states load the state at a sample instant, so they
        // take no noise, and the filter is design::kalman on discretize(plant, Ts, OutputDelay)
        // with G = [I; 0] and the plant's noise over the period.
        const Matrix Qc{{1e-4, 0.0}, {0.0, 1e-2}};
        const Matrix Rn{{1e-6}};
        const auto   late = design::kalman(mass_spring(), kTs, design::KalmanNoise{.Q = Qc, .R = Rn}, design::OutputDelay<2>{2.0 * kTs});
        REQUIRE(late.success);
        auto hand = discretize(mass_spring(), kTs, design::OutputDelay<2>{2.0 * kTs}).value();
        hand.G = Matrix{{1.0, 0.0}, {0.0, 1.0}, {0.0, 0.0}, {0.0, 0.0}};
        const auto Qd = design::detail::noise_per_step(mass_spring().A, mass_spring().G, Qc, kTs);
        REQUIRE(Qd);
        const auto by_hand = design::kalman(hand, design::KalmanNoise{.Q = *Qd, .R = Rn});
        REQUIRE(by_hand.success);
        for (size_t i = 0; i < 4; ++i) {
            CHECK(late.M(i, 0) == doctest::Approx(by_hand.M(i, 0)).epsilon(1e-9));
        }

        //! A fraction: the reading taken s = 0.6·Ts into the period holds the noise up to then,
        //! C·Q(s)·Cᵀ, and shares e^{A(Ts−s)}·Q(s)·Cᵀ with the state at the period's end.
        const auto frac = design::kalman(mass_spring(), kTs, design::KalmanNoise{.Q = Qc, .R = Rn}, design::OutputDelay<2>{1.4 * kTs});
        REQUIRE(frac.success);
        const double s_in = 0.6 * kTs;
        const auto   Qs = design::detail::noise_per_step(mass_spring().A, mass_spring().G, Qc, s_in);
        const auto   E = mat::expm(mass_spring().A * (kTs - s_in));
        REQUIRE(Qs);
        REQUIRE(E);
        const Matrix<2, 2> EQ = *E * *Qs;
        CHECK(frac.Q(2, 2) == doctest::Approx((*Qs)(0, 0)).epsilon(1e-9)); // C = [1 0]
        CHECK(frac.Q(0, 2) == doctest::Approx(EQ(0, 0)).epsilon(1e-9));
        CHECK(frac.Q(1, 2) == doctest::Approx(EQ(1, 0)).epsilon(1e-9));
        CHECK(frac.Q(3, 3) == 0.0); // the older reading holds no new noise
    }

    TEST_CASE("the law's model read off the filter's is the plant's sampled without the late readings") {
        // Two inputs and two readings with feedthrough: the law's readings take D on the input held at
        // the sample, in B's place or in the delay state that holds it.
        const StateSpace<2, 2, 2, double, 1, 1> two{
            .A = mass_spring().A,
            .B = {{0.0, 0.3}, {1.0, 0.0}},
            .C = {{1.0, 0.0}, {0.5, 1.0}},
            .D = {{0.1, 0.2}, {0.3, 0.4}},
            .G = {{0.0}, {1.0}},
            .H = {{1.0}, {0.0}}
        };
        const auto law_of = [&](const auto& in, const auto& late) {
            using design::detail::Domain;
            const auto delay = design::detail::PlantDelays<damp::remove_cvref_t<decltype(in)>, damp::remove_cvref_t<decltype(late)>>{in, late};
            const auto of_filter = design::detail::sampled_model(two, kTs, Domain::sampled, delay);
            const auto law = design::detail::law_model(two, kTs, of_filter, delay);
            const auto alone = design::detail::sampled_model(two, kTs, Domain::sampled, in);
            REQUIRE(of_filter.status == design::DesignStatus::ok);
            REQUIRE(law.status == design::DesignStatus::ok);
            CHECK(within_ulps(law.law.A, alone.law.A, 4.0));
            CHECK(within_ulps(law.law.B, alone.law.B, 4.0));
            CHECK(within_ulps(law.law.C, alone.law.C, 4.0));
            CHECK(within_ulps(law.law.D, alone.law.D, 4.0));
            CHECK(law.law.Ts == kTs);
        };
        for (const double late : {0.4, 1.0, 1.4}) { // of a period
            CAPTURE(late);
            const design::OutputDelay<2> out{late * kTs};
            law_of(design::detail::NoDelay{}, out);
            law_of(design::InputDelay<1>{0.4 * kTs}, out);
            law_of(design::InputDelay<2>{1.4 * kTs}, out);
            law_of(design::InputDelay<2, ColVec<2>>{{0.0, 1.0 * kTs}}, out); // u₀ reaches the reading at once, u₁ through its delay state
        }
    }

    TEST_CASE("two late readings: each holds its noise up to when it was taken, whichever was taken first, or both at once") {
        const StateSpace both{.A = mass_spring().A, .B = mass_spring().B, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
        const Matrix     Qc{{1e-4, 0.0}, {0.0, 1e-2}};
        const Matrix     Rn{{1e-6, 0.0}, {0.0, 1e-6}};
        const auto       noise = [&](double t) { return design::detail::noise_per_step(both.A, Matrix{{1.0, 0.0}, {0.0, 1.0}}, Qc, t).value(); };
        for (const auto& late : {ColVec{0.3, 0.8}, ColVec{0.8, 0.3}, ColVec{0.4, 0.4}, ColVec{0.4, 0.0}}) { // of a period
            CAPTURE(late(0));
            CAPTURE(late(1));
            const auto kf = design::kalman(both, kTs, design::KalmanNoise{.Q = Qc, .R = Rn}, design::OutputDelay<1, ColVec<2>>{{late(0) * kTs, late(1) * kTs}});
            REQUIRE(kf.success);
            const double tol = 1e-12 * noise(kTs).norm();
            for (size_t i = 0; i < 2; ++i) {
                const double si = (late(i) > 0.0) ? (1.0 - late(i)) * kTs : 0.0; // read at the sample: no new noise
                for (size_t c = 0; c < 2; ++c) {
                    const double with_state = (si > 0.0) ? (mat::expm(both.A * (kTs - si)).value() * noise(si))(c, i) : 0.0;
                    CHECK(std::abs(kf.Q(c, 2 + i) - with_state) <= tol);
                    CHECK(kf.Q(2 + i, c) == kf.Q(c, 2 + i));
                }
                for (size_t j = 0; j < 2; ++j) {
                    const double sj = (late(j) > 0.0) ? (1.0 - late(j)) * kTs : 0.0;
                    const double m = std::min(si, sj);
                    const double shared = (m > 0.0) ? (mat::expm(both.A * (si - m)).value() * noise(m) * mat::expm(both.A * (sj - m)).value().t())(i, j) : 0.0;
                    CHECK(std::abs(kf.Q(2 + i, 2 + j) - shared) <= tol);
                }
            }
        }
    }

    TEST_CASE("a filter told the reading is late converges on the true state and its LQG regulates; the ones that take it as current lag") {
        // The true plant is the late-reading model itself (discretize is exact under ZOH): the
        // reading that arrives now was taken 1.4 periods ago.
        const Matrix                                                        Qc{{1e-4, 0.0}, {0.0, 1e-2}};
        const Matrix                                                        Rn{{1e-6}};
        FixedGainObserver<ObserverShape{.nx = 4, .nu = 1, .ny = 1}, double> aware{design::kalman(mass_spring(), kTs, design::KalmanNoise{.Q = Qc, .R = Rn}, design::OutputDelay<2>{1.4 * kTs})};
        FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> naive{design::kalman(mass_spring(), kTs, design::KalmanNoise{.Q = Qc, .R = Rn})};
        Truth<4>                                                            t{discretize(mass_spring(), kTs, design::OutputDelay<2>{1.4 * kTs}).value(), ColVec{0.5, -0.2, 0.0, 0.0}};
        Tail                                                                ea;
        Tail                                                                eb;
        constexpr int                                                       n = 2000;
        for (int k = 0; k < n; ++k) {
            const ColVec<1> y = t.y();
            const ColVec<1> u{u_at(k)};
            aware.update(y);
            naive.update(y);
            ea.add(k, n, aware.state()[1] - t.x[1]);
            eb.add(k, n, naive.state()[1] - t.x[1]);
            aware.predict(u);
            naive.predict(u);
            t.step(u[0]);
        }
        CHECK(ea.worst < 1e-9);
        CHECK(eb.worst > 1e-3);

        // An LQG on it regulates a released spring with a twelfth of the delay-blind LQG's
        // squared error: the blind filter feeds the gain a state 1.4 periods old.
        const Matrix              Q{{1e6, 0.0}, {0.0, 0.0}};
        const Matrix              R{{1e-4}};
        const design::KalmanNoise noise{.Q = Qc, .R = Rn};
        LQG                       la{design::state_feedback(mass_spring(), kTs, design::LQRCost{.Q = Q, .R = R}, noise, design::OutputDelay<2>{1.4 * kTs})};
        LQG                       lb{design::state_feedback(mass_spring(), kTs, design::LQRCost{.Q = Q, .R = R}, noise)};
        Truth<4>                  a{t.m, ColVec{1.0, 0.0, 1.0, 1.0}};
        Truth<4>                  b = a;
        double                    ja = 0.0;
        double                    jb = 0.0;
        for (int k = 0; k < 1000; ++k) {
            a.step(la.step(a.y()));
            b.step(lb.step(b.y()));
            ja += a.position() * a.position();
            jb += b.position() * b.position();
        }
        CHECK(ja < 0.1 * jb);
    }

    TEST_CASE("an offset-free LQG on a late reading, and an LQGI with the input late too, hold a step under a load") {
        // The gain is the plant's (and the input-delayed plant's): a late reading only adds
        // delay states to the filter, none to the gain. The true plants are the late models.
        const Matrix                    Q{{1e3, 0.0}, {0.0, 0.0}};
        const Matrix                    R{{1e-3}};
        const design::KalmanNoise<2, 1> dnoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-6}}};
        const auto                      of = design::state_feedback(mass_spring(), kTs, design::LQRCost{.Q = Q, .R = R}, dnoise, design::InputDisturbance{.walk = 1e-2}, design::OutputDelay<2>{1.4 * kTs});
        REQUIRE(of.success);
        static_assert(decltype(of)::NK == 2); // the gain reads the plant's state alone
        LQG           cof{of};
        Truth<4>      a{discretize(mass_spring(), kTs, design::OutputDelay<2>{1.4 * kTs}).value()};
        const ColVec  r{0.3};
        Tail          ta;
        constexpr int n = 3000;
        for (int k = 0; k < n; ++k) {
            a.step(cof.step(r, a.y()), 0.2);
            ta.add(k, n, a.position() - 0.3);
        }
        CHECK(ta.worst < 1e-4);
        CHECK(cof.disturbance_estimate() == doctest::Approx(0.2).epsilon(1e-3));

        const design::KalmanNoise noise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-6}}};
        const auto                lqgi = design::state_feedback(mass_spring(), kTs, design::LQRCost{.Q = Q, .R = R}, noise, design::IntegralAction{.Q = 1e2}, design::InputDelay{0.4 * kTs}, design::OutputDelay<2>{1.4 * kTs});
        REQUIRE(lqgi.success);
        static_assert(decltype(lqgi)::NK == 4); // the plant, the input's delay state, the integrator
        LQGI     cgi{lqgi};
        Truth<5> b{discretize(mass_spring(), kTs, design::InputDelay{0.4 * kTs}, design::OutputDelay<2>{1.4 * kTs}).value()};
        Tail     tb;
        for (int k = 0; k < 2 * n; ++k) { // the integrator settles slower than the disturbance estimate
            b.step(cgi.step(r, b.y()), 0.2);
            tb.add(k, 2 * n, b.position() - 0.3);
        }
        CHECK(tb.worst < 1e-4);
    }

    TEST_CASE("an estimated d on a late reading: the filter is on the delayed model of the plant with d held, each reading holding d as it was when taken") {
        // d is a state of no dynamics, [A, B_d; 0, 0] read through [C, C_d], discretized with the
        // delays as the plant is: the reading taken s into a period holds what the plant moved
        // under d until then and what C_d read of it. An OutputDisturbance is B_d = 0, C_d = 1.
        const design::OutputDelay<2>    late{1.4 * kTs};
        const design::InputDelay<1>     in{0.4 * kTs};
        const design::CustomDisturbance dm{.Bd = kForce, .Cd = kBias, .walk = kHeldWalk};
        const auto                      held = held_disturbance(kForce, kBias);
        const auto                      offset = held_disturbance(Matrix<2, 1>{}, Matrix{{1.0}});
        const auto                      a = design::kalman(mass_spring(), kTs, kHeldNoise, dm, late);
        const auto                      b = design::kalman(mass_spring(), kTs, kHeldNoise, dm, in, late);
        const auto                      c = design::kalman(mass_spring(), kTs, kHeldNoise, design::OutputDisturbance{.walk = 1e-2}, late);
        const auto                      e = design::kalman(mass_spring(), kTs, kHeldNoise, design::OutputDisturbance{.walk = 1e-2}, in, late);
        REQUIRE(a.success);
        REQUIRE(b.success);
        REQUIRE(c.success);
        REQUIRE(e.success);
        const auto held_late = discretize(held, kTs, late).value();
        const auto held_both = discretize(held, kTs, in, late).value();
        CHECK(held_model_gap(a.sys, held_late) < 1e-12);
        CHECK(held_model_gap(b.sys, held_both) < 1e-12);
        CHECK(held_model_gap(c.sys, discretize(offset, kTs, late).value()) < 1e-12);
        CHECK(held_model_gap(e.sys, discretize(offset, kTs, in, late).value()) < 1e-12);
        //! A PlantDisturbance is B_d = G, C_d = H: the same force and bias named on the plant.
        const StateSpace<2, 1, 1, double, 1, 1> gh{.A = mass_spring().A, .B = mass_spring().B, .C = mass_spring().C, .G = kForce, .H = kBias};
        const design::KalmanNoise<1, 1>         gh_noise{.Q = Matrix{{1e-2}}, .R = Matrix{{1e-6}}};
        const auto                              p = design::kalman(gh, kTs, gh_noise, design::PlantDisturbance{.walk = 1e-2}, in, late);
        REQUIRE(p.success);
        CHECK(held_model_gap(p.sys, held_both) < 1e-12);
        //! The reading that arrives reads d as it was, in its delay state, which loads
        //! C·∫₀ˢ e^{Aη} dη·B_d + C_d, s = 0.6·Ts into the period.
        const auto moved = discretize(StateSpace<2, 1, 1>{.A = mass_spring().A, .B = kForce, .C = mass_spring().C}, 0.6 * kTs).value();
        CHECK(a.sys.C(0, 4) == 0.0);
        CHECK(a.sys.A(2, 4) == doctest::Approx(moved.B(0, 0) + kBias(0, 0)).epsilon(1e-12));
        CHECK(moved.B(0, 0) > 1e-6);

        //! The filter of the LQG and the MPC with a disturbance model is that one.
        const design::MPCCost w{.Qy = 1e3, .Rdu = 1e-3};
        const auto            of = design::state_feedback(mass_spring(), kTs, design::LQRCost{.Q = Matrix{{1e3, 0.0}, {0.0, 0.0}}, .R = 1e-3}, kHeldNoise, dm, in, late);
        const auto            ofm = design::mpc<20, 5>(mass_spring(), kTs, w, kHeldNoise, dm, in, late);
        REQUIRE(of.success);
        REQUIRE(ofm.success);
        CHECK(held_model_gap(of.estimator.sys, held_both) < 1e-12);
        CHECK(held_model_gap(ofm.estimator.sys, held_both) < 1e-12);

        //! The reading's noise holds d's walk up to when it was taken: [C, C_d]·Q(s)·[C, C_d]ᵀ on [x; d].
        Matrix<3, 3> Qc{};
        Qc.block<2, 2>(0, 0) = kHeldNoise.Q;
        Qc(2, 2) = kHeldWalk;
        const auto Qs = design::detail::noise_per_step(offset.A, Matrix<3, 3>::identity(), Qc, 0.6 * kTs);
        REQUIRE(Qs);
        CHECK(c.Q(2, 2) == doctest::Approx((*Qs)(0, 0) + (2.0 * (*Qs)(0, 2)) + (*Qs)(2, 2)).epsilon(1e-9));

        //! The target holds a late reading's delay states at the steady output, C·x_t + C_d·d̂: per
        //! unit d̂ the output r holds does not move.
        const auto tg = design::detail::steady_state_target(mass_spring(), kTs, dm, late);
        REQUIRE(tg.success);
        static_assert(std::is_same_v<decltype(tg.target_d), Matrix<5, 1>>); // [x; the readings on their way] then u
        CHECK(tg.target_d(0, 0) == doctest::Approx(-0.5).epsilon(1e-12));
        CHECK(std::abs(tg.target_d(2, 0)) < 1e-12);
        CHECK(std::abs(tg.target_d(3, 0)) < 1e-12);
        CHECK(tg.target_y_ref(2, 0) == doctest::Approx(1.0).epsilon(1e-12));
    }

    TEST_CASE("the walk of an InputDisturbance moves the plant within the period, whether the reading is late or not") {
        // The load on a motor's torque, estimated from its angle. A late reading holds nothing back from
        // the plant, so the noise on [x; d] is the one without a delay.
        constexpr double               Ts = 1e-3;
        const design::KalmanNoise      noise{.Q = 1e-4, .R = 1e-8};
        const design::InputDisturbance load{.walk = 1.0};
        const design::OutputDelay<1>   late{0.4 * Ts};
        for (const double through : {0.0, 0.5}) { // a reading that sees the torque too holds d itself as it was when taken
            CAPTURE(through);
            const StateSpace<2, 1, 1, double, 1, 1> motor{
                .A = Matrix{{0.0, 1.0}, {0.0, -5.0}},
                .B = Matrix{{0.0}, {5000.0}},
                .C = Matrix{{1.0, 0.0}},
                .D = Matrix{{through}},
                .G = Matrix{{0.0}, {5000.0}}
            };
            const auto now = design::kalman(motor, Ts, noise, load);
            const auto whole = design::kalman(motor, Ts, noise, load, design::OutputDelay<1>{Ts});
            const auto part = design::kalman(motor, Ts, noise, load, late);
            const auto more = design::kalman(motor, Ts, noise, load, design::OutputDelay<2>{1.4 * Ts});
            REQUIRE(now.success);
            REQUIRE(whole.success);
            REQUIRE(part.success);
            REQUIRE(more.success);
            CHECK(noise_gap(now.Q, walked_noise(motor, 1e-4, 1.0, Ts, 0.0), 0) < 1e-9);
            CHECK(noise_gap(whole.Q, walked_noise(motor, 1e-4, 1.0, Ts, 0.0), 2) < 1e-9); // taken at the sample: no new noise in it
            CHECK(noise_gap(part.Q, walked_noise(motor, 1e-4, 1.0, Ts, 0.6 * Ts), 2) < 1e-9);
            CHECK(noise_gap(more.Q, walked_noise(motor, 1e-4, 1.0, Ts, 0.6 * Ts), 2) < 1e-9);
            CHECK(more.Q(3, 3) == 0.0);

            //! The same load given as a CustomDisturbance, B_d = B and C_d = D, is the same filter.
            const auto custom = design::kalman(motor, Ts, noise, design::CustomDisturbance{.Bd = motor.B, .Cd = motor.D, .walk = 1.0}, late);
            REQUIRE(custom.success);
            CHECK((part.M - custom.M).norm() <= 1e-9 * custom.M.norm());

            //! Behind an InputDelay d rides u through the delay states, and its walk reaches the plant through them alone.
            const auto rides = design::kalman(motor, Ts, noise, load, design::InputDelay<1>{Ts}, late);
            REQUIRE(rides.success);
            CHECK(noise_gap(rides.Q, walked_noise({.A = motor.A, .C = motor.C, .G = motor.G}, 1e-4, 1.0, Ts, 0.6 * Ts), 3) < 1e-9);

            //! The filter of an LQG is that one, and an MPC's, which takes no feedthrough on a weighed output.
            const auto lqg = design::state_feedback(motor, Ts, design::LQRCost{.Q = Matrix{{1.0, 0.0}, {0.0, 0.0}}, .R = 1.0}, noise, load, late);
            REQUIRE(lqg.success);
            CHECK((lqg.estimator.M - part.M).norm() <= 1e-12 * part.M.norm());
            if (through == 0.0) {
                const auto mpc = design::mpc<20, 5>(motor, Ts, design::MPCCost{.Qy = 1.0, .Rdu = 1.0}, noise, load, late);
                REQUIRE(mpc.success);
                CHECK((mpc.estimator.M - part.M).norm() <= 1e-12 * part.M.norm());
            }
        }
    }

    TEST_CASE("after a step in an estimated d, an LQG with a disturbance model on a late reading predicts every reading exactly, and its d̂ settles at d") {
        // The true plant is the delayed model of the plant with d held, d stepping to 0.2 at k0.
        // Told the step at once (reset to the true state), the filter predicts each late reading
        // exactly: those taken before the step hold the old d, the first taken after it what the
        // plant moved under the new one until then, and d̂ stays at d. Not told, d̂ settles at d
        // and the output at r.
        const design::OutputDelay<2> late{1.4 * kTs};
        const auto                   of = design::state_feedback(mass_spring(), kTs, design::LQRCost{.Q = Matrix{{1e3, 0.0}, {0.0, 0.0}}, .R = 1e-3}, kHeldNoise, design::CustomDisturbance{.Bd = kForce, .Cd = kBias, .walk = 1e-2}, late);
        REQUIRE(of.success);
        const auto truth = discretize(held_disturbance(kForce, kBias), kTs, late).value(); // [x; d; z(k−1); z(k−2)]
        for (const bool told : {true, false}) {
            CAPTURE(told);
            LQG           law{of};
            ColVec<5>     s{};
            const ColVec  r{0.3};
            constexpr int k0 = 1500;
            constexpr int n = 4000;
            double        before = 0.0; // the largest prediction error on the reading, before the step and after it
            double        after = 0.0;
            double        drift = 0.0; // the largest |d̂ − d| after the step
            for (int k = 0; k < n; ++k) {
                const double u = law.step(r, truth.C * s);
                double&      worst = (k <= k0) ? before : after;
                worst = std::max(worst, std::abs(law.estimator.innovation()(0)));
                if (k > k0) {
                    drift = std::max(drift, std::abs(law.estimator.disturbance_estimate() - 0.2));
                }
                if (k == k0) {
                    s(2) = 0.2; // held from this period on
                    if (told) {
                        CHECK(law.estimator.reset(ColVec<4>{s(0), s(1), s(3), s(4)}, ColVec{0.2}));
                    }
                }
                s = (truth.A * s) + (truth.B * ColVec<1>{u});
            }
            CHECK(before < 1e-12);
            if (told) {
                CHECK(after < 1e-12);
                CHECK(drift < 1e-12);
            }
            CHECK(law.estimator.disturbance_estimate() == doctest::Approx(0.2).epsilon(1e-9));
            CHECK((truth.C * s)(0) == doctest::Approx(0.3).epsilon(1e-9));
        }
    }
}
