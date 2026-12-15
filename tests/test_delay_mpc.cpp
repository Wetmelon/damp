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
#include "damp/design/disturbance.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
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
    [[nodiscard]] ColVec<1>           y() const { return ColVec<1>(m.C * x); }
    [[nodiscard]] double              position() const { return x[0]; }
    [[nodiscard]] ColVec<2>           plant() const { return ColVec<2>{x[0], x[1]}; }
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

    [[nodiscard]] ColVec<2 + N> after(const ColVec<2>& x) const {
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

/// The measured-state laws, each on the true plant with the true delay.
template<size_t N>
void check_measured_laws(double theta) {
    constexpr size_t NS = 2 + N;
    const auto       model = discretize(mass_spring(), kTs, design::InputDelay<N>{theta}).value();
    const auto       truth = test::delay_state_form<N>(mass_spring(), kTs, theta);
    ColVec<NS>       x0{};
    x0[0] = 1.0;

    const auto lqr = design::state_feedback(model, design::LQRCost{.Q = position_weight_on<N>(1e4), .R = Matrix{{1e-4}}});
    REQUIRE(lqr.success);
    CHECK(lqr.is_stable());
    LQR              regulator{lqr};
    Truth<NS>        a{truth, x0};
    AppliedInputs<N> applied_a;
    Tail             ta;
    for (int k = 0; k < 1000; ++k) {
        const double u = regulator.step(applied_a.after(a.plant()));
        a.step(u);
        applied_a.push(u);
        ta.add(k, 1000, a.position());
    }
    CHECK(ta.worst < 1e-6);

    // Named: in a template, clang deduces nothing from .Q = 1e6 (docs/known_limitations.md).
    const auto lqi = design::state_feedback(model, design::LQRCost{.Q = position_weight_on<N>(1e3), .R = Matrix{{1e-7}}}, design::IntegralAction<double>{.Q = 1e6});
    REQUIRE(lqi.success);
    LQI              integrating{lqi};
    Truth<NS>        b{truth};
    AppliedInputs<N> applied_b;
    Tail             tb;
    for (int k = 0; k < 2000; ++k) {
        const double u = integrating.step(ColVec{0.3}, applied_b.after(b.plant()));
        b.step(u, 0.2);
        applied_b.push(u);
        tb.add(k, 2000, b.position() - 0.3);
    }
    CHECK(tb.worst < 1e-4);

    design::MPCCost<double, double> w{.Qy = 1e4, .Rdu = 1e-4}; // named: clang deduces nothing here (llvm/llvm-project#114870)
    const auto                      mpc = design::mpc<20 + N, 5>(model, w, design::TrackedOutputs{});
    REQUIRE(mpc.success);
    MPC              planner{mpc};
    Truth<NS>        c{truth};
    AppliedInputs<N> applied_c;
    Tail             tc;
    for (int k = 0; k < 1500; ++k) {
        const double u = planner.step(ColVec{0.2}, applied_c.after(c.plant()));
        c.step(u);
        applied_c.push(u);
        tc.add(k, 1500, c.position() - 0.2);
    }
    CHECK(tc.worst < 1e-4);
}

/// The laws that read the output, offset-free under a load the command carries.
template<size_t N>
void check_output_laws(double theta) {
    constexpr size_t NS = 2 + N;
    const auto       model = discretize(mass_spring(), kTs, design::InputDelay<N>{theta}).value();
    const auto       truth = test::delay_state_form<N>(mass_spring(), kTs, theta);

    const design::KalmanNoise lqgi_noise{.Q = Matrix<2, 2>::identity(), .R = Matrix{{1e-6}}};
    const auto                lqgi = design::state_feedback(model, design::LQRCost{.Q = position_weight_on<N>(1e3), .R = Matrix{{1e-7}}}, lqgi_noise, design::IntegralAction<double>{.Q = 1e6});
    REQUIRE(lqgi.success);
    LQGI      integrating{lqgi};
    Truth<NS> a{truth};
    Tail      ta;
    for (int k = 0; k < 2000; ++k) {
        a.step(integrating.step(ColVec{0.3}, a.y()), 0.2);
        ta.add(k, 2000, a.position() - 0.3);
    }
    CHECK(ta.worst < 1e-4);

    const design::KalmanNoise noise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-6}}};
    const auto                lqg_dist = design::state_feedback(model, design::LQRCost{.Q = position_weight_on<N>(1e3), .R = Matrix{{1e-4}}}, noise, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(lqg_dist.success);
    LQG       holding{lqg_dist};
    Truth<NS> b{truth};
    Tail      tb;
    for (int k = 0; k < 2000; ++k) {
        b.step(holding.step(ColVec{0.3}, b.y()), (k > 500) ? 0.5 : 0.0);
        tb.add(k, 2000, b.position() - 0.3);
    }
    CHECK(tb.worst < 1e-4);

    design::MPCCost<double, double> w{.Qy = 1e3, .Rdu = 1e-4}; // named: clang deduces nothing here (llvm/llvm-project#114870)
    const auto                      mpc_dist = design::mpc<20 + N, 5>(model, w, noise, design::InputDisturbance{.walk = 1e-2});
    REQUIRE(mpc_dist.success);
    MPC       planner{mpc_dist};
    Truth<NS> c{truth};
    Tail      tc;
    for (int k = 0; k < 2000; ++k) {
        c.step(planner.step(ColVec{0.2}, c.y()), (k > 500) ? 0.5 : 0.0);
        tc.add(k, 2000, c.position() - 0.2);
    }
    CHECK(tc.worst < 1e-4);

    // Deployed in float: the same offset-free law, to float's precision.
    LQG       single{lqg_dist.template as<float>()};
    Truth<NS> d{truth};
    Tail      td;
    for (int k = 0; k < 2000; ++k) {
        const ColVec<1, float> y{static_cast<float>(d.y()[0])};
        d.step(static_cast<double>(single.step(ColVec{0.3F}, y)), (k > 500) ? 0.5 : 0.0);
        td.add(k, 2000, d.position() - 0.3);
    }
    CHECK(td.worst < 1e-3);
}


} // namespace

TEST_SUITE("Design on the delayed model: MPC and N-delay laws") {
    TEST_CASE("MPC on the delayed model tracks; the delay-blind MPC rings") {
        // The state measured, the last applied input appended; the position the controlled
        // output. The same per-step weights on both models. A switch inside the period (0.4·Ts)
        // and a whole period; the true plant is the delay-state form of each.
        design::MPCCost w{.Qy = 1e4, .Rdu = 1e-4};
        const auto      naive = design::mpc<40, 10>(kUndelayed, w, design::TrackedOutputs{});
        REQUIRE(naive.success);
        for (const double theta : {0.4 * kTs, kTs}) {
            const auto aware = design::mpc<40, 10>(discretize(mass_spring(), kTs, design::InputDelay{theta}).value(), w, design::TrackedOutputs{});
            REQUIRE(aware.success);
            MPC           ca{aware};
            MPC           cb{naive};
            const auto    truth = test::delay_state_form<1>(mass_spring(), kTs, theta);
            Truth<3>      a{truth};
            Truth<3>      b{truth};
            const ColVec  r{0.2};
            double        u_last = 0.0;
            Tail          ta;
            Tail          tb;
            constexpr int n = 800;
            for (int k = 0; k < n; ++k) {
                const double u = ca.step(r, with_last_input(a.plant(), u_last));
                a.step(u);
                u_last = u;
                b.step(std::clamp(cb.step(r, b.plant()), -1e6, 1e6));
                ta.add(k, n, a.position() - 0.2);
                tb.add(k, n, b.position() - 0.2);
            }
            CHECK(ta.worst < 1e-6);
            if (theta == kTs) { // at 0.4·Ts the delay-blind MPC still holds; a whole sample it does not
                CHECK(tb.worst > 1e-2);
            }
        }
    }

    TEST_CASE("offset-free MPC on the delayed model rejects a load; the delay-blind one does not") {
        // One sample of input delay, the position read. The load adds to the command, so it is
        // delayed with it; in steady state it acts as Γ·d on the plant either way, so both
        // disturbance models estimate d̂ = the load. At RΔu = 1e-8 the delay-blind MPC moves
        // fast enough that the delay destabilizes it.
        design::MPCCost           w{.Qy = 1e3, .Rdu = 1e-8};
        const design::KalmanNoise noise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-6}}};
        const auto                naive = design::mpc<40, 10>(kUndelayedG, w, noise, design::CustomDisturbance{.Bd = kUndelayedG.B, .walk = 1e-2});
        REQUIRE(naive.success);
        const auto run = [&](const auto& aware) {
            REQUIRE(aware.success);
            MPC           ca{aware};
            MPC           cb{naive};
            Truth<3>      a{kTrue1};
            Truth<3>      b{kTrue1};
            const ColVec  r{0.2};
            Tail          ta;
            Tail          tb;
            constexpr int n = 2000;
            for (int k = 0; k < n; ++k) {
                const double load = (k > n / 4) ? 0.5 : 0.0;
                a.step(ca.step(r, a.y()), load);
                b.step(std::clamp(cb.step(r, b.y()), -1e6, 1e6), load);
                ta.add(k, n, a.position() - 0.2);
                tb.add(k, n, b.position() - 0.2);
            }
            CHECK(ta.worst < 1e-5);
            CHECK(tb.worst > 1e-2);
            CHECK(ca.disturbance_estimate()(0) == doctest::Approx(0.5).epsilon(1e-3));
        };
        SUBCASE("a load on the plant states, not delayed (B_d zero on the delay state)") {
            run(design::mpc<40, 10>(kDelayedG, w, noise, design::CustomDisturbance{.Bd = kLoadOnPlant, .walk = 1e-2}));
        }
        SUBCASE("an input disturbance, delayed with the command through the delay state") {
            run(design::mpc<40, 10>(kDelayedG, w, noise, design::InputDisturbance{.walk = 1e-2}));
        }
    }

    TEST_CASE("the MPC's output cost over a delayed period is the continuous integral: a switch inside the period, then a whole period and a fraction") {
        // s = [z; u′; r′], z = [x; v(k−1); …]: the plant holds the older command until the switch,
        // then the newer, the command itself when the delay is shorter than a period. The oracle
        // integrates (C·x(t)/s_y − r′)ᵀ·Q_y·(…) by Simpson's rule on the exactly sampled plant.
        const auto check = [](auto delay_states, double theta) {
            constexpr size_t N = decltype(delay_states)::value;
            constexpr size_t NX = 2 + N;
            const auto       p = mass_spring();
            const auto       split = ::damp::detail::channel_delay_splits<1>(theta, kTs, N);
            REQUIRE(split.has_value());
            const design::detail::MpcContinuousCost<2, 1, 1, 0, double> plant{.A = p.A, .B = p.B, .C = p.C, .Ts = kTs, .on = true, .inputs = *split};
            const Matrix                                                Qy{{3.0}};
            const ColVec                                                su{2.0};
            const ColVec                                                sy{0.5};
            const auto                                                  W = design::detail::mpc_delayed_period_cost<NX>(plant, Qy, su, sy);
            REQUIRE(W.has_value());
            ColVec<NX + 2> sv{};
            for (size_t i = 0; i < NX + 2; ++i) {
                sv[i] = 0.3 + (0.7 * static_cast<double>(i)) - (0.2 * static_cast<double>(i * i)); // z, then u′, then r′
            }
            constexpr int M = 2000; // 5 µs steps: the switches fall on nodes
            const double  h = kTs / M;
            const auto    step = discretize(StateSpace<2, 1, 1>{.A = p.A, .B = p.B, .C = p.C}, h).value();
            const auto    half = discretize(StateSpace<2, 1, 1>{.A = p.A, .B = p.B, .C = p.C}, h / 2.0).value();
            ColVec<2>     x{sv[0], sv[1]};
            const auto    held = [&](int i) { // the input the plant holds over sub-step i
                const double t = h * (i + 0.5);
                const bool   before = (*split)[0].fraction > 0.0 && t < (*split)[0].fraction;
                const size_t age = (*split)[0].whole + (before ? 1 : 0);
                return (age == 0) ? su[0] * sv[NX] : sv[1 + age]; // the command u = s_u·u′, or a delay state
            };
            const auto e = [&](const ColVec<2>& xs) { return ((p.C * xs)(0, 0) / sy[0]) - sv[NX + 1]; };
            double     sum = 0.0;
            double     prev = e(x);
            ColVec<2>  mid{};
            for (int i = 0; i < M; ++i) {
                const ColVec<1> v{held(i)};
                // Simpson on [t_i, t_i+1], the midpoint from the exact half-step model
                mid = ColVec<2>((half.A * x) + (half.B * v));
                x = ColVec<2>((step.A * x) + (step.B * v));
                const double next = e(x);
                const double em = e(mid);
                sum += (h / 6.0) * Qy(0, 0) * ((prev * prev) + (4.0 * em * em) + (next * next));
                prev = next;
            }
            const double quad = (sv.transpose() * (*W * sv))(0, 0);
            CHECK(quad == doctest::Approx(sum).epsilon(1e-9));
        };
        check(std::integral_constant<size_t, 1>{}, 0.4 * kTs); // inside the period: v(k−1), then the command
        check(std::integral_constant<size_t, 2>{}, 1.4 * kTs); // v(k−2), then v(k−1)
        check(std::integral_constant<size_t, 1>{}, kTs);       // a whole period: v(k−1) all of it
    }

    TEST_CASE("MPC with an InputDelay takes the plant's state and holds the commands on their way; the delay-blind MPC rings") {
        // The design from the continuous plant with the delay as an option, per-second weights; the
        // runtime takes the plant's state and holds the delay states itself. The true plant is the
        // delay-state form of each delay.
        const design::MPCCost w{.Qy = 1e6, .Rdu = 1e-6}; // per second: 1e4 and 1e-4 per step at Ts = 0.01
        const auto            naive = design::mpc<40, 10>(mass_spring(), kTs, w, design::TrackedOutputs{});
        REQUIRE(naive.success);
        const auto run = [&](const auto& aware, double theta, bool blind_rings) {
            REQUIRE(aware.success);
            MPC           ca{aware};
            MPC           cb{naive};
            const auto    truth = test::delay_state_form<1>(mass_spring(), kTs, theta);
            Truth<3>      a{truth};
            Truth<3>      b{truth};
            const ColVec  r{0.2};
            Tail          ta;
            Tail          tb;
            constexpr int n = 800;
            for (int k = 0; k < n; ++k) {
                a.step(ca.step(r, a.plant())); // the plant's state only
                b.step(std::clamp(cb.step(r, b.plant()), -1e6, 1e6));
                ta.add(k, n, a.position() - 0.2);
                tb.add(k, n, b.position() - 0.2);
            }
            CHECK(ta.worst < 1e-6);
            if (blind_rings) {
                CHECK(tb.worst > 1e-2);
            }
        };
        run(design::mpc<40, 10>(mass_spring(), kTs, w, design::InputDelay{0.4 * kTs}, design::TrackedOutputs{}), 0.4 * kTs, false); // at 0.4·Ts the delay-blind MPC still holds
        run(design::mpc<40, 10>(mass_spring(), kTs, w, design::InputDelay{kTs}, design::TrackedOutputs{}), kTs, true);
    }

    TEST_CASE("offset-free MPC with an InputDelay: design::kalman's filter with the same delay, offset-free under a load") {
        // The noise as densities of the continuous plant; the filter and the target are the ones
        // design::kalman and design::detail::steady_state_target give with the same options.
        const design::MPCCost     w{.Qy = 1e5, .Rdu = 1e-10};
        const design::KalmanNoise noise{.Q = Matrix{{1e-2, 0.0}, {0.0, 1.0}}, .R = Matrix{{1e-6}}};
        const auto                aware = design::mpc<40, 10>(mass_spring(), kTs, w, noise, design::InputDisturbance{.walk = 1.0}, design::InputDelay{kTs});
        REQUIRE(aware.success);
        CHECK(within_ulps(aware.observer.M, design::kalman(mass_spring(), kTs, noise, design::InputDisturbance{.walk = 1.0}, design::InputDelay{kTs}).M, 64.0)); // two instantiations of one design: to rounding
        CHECK(within_ulps(aware.target.target_d, design::detail::steady_state_target(mass_spring(), kTs, design::InputDisturbance{}, design::InputDelay{kTs}).target_d, 64.0));
        MPC           ca{aware};
        Truth<3>      a{kTrue1};
        const ColVec  r{0.2};
        Tail          ta;
        constexpr int n = 2000;
        for (int k = 0; k < n; ++k) {
            const double load = (k > n / 4) ? 0.5 : 0.0;
            a.step(ca.step(r, a.y()), load);
            ta.add(k, n, a.position() - 0.2);
        }
        CHECK(ta.worst < 1e-5);
        CHECK(ca.disturbance_estimate()(0) == doctest::Approx(0.5).epsilon(1e-3));
    }

    TEST_CASE("an MPC with a disturbance model on a late reading: the filter and the target of design::kalman and steady_state_target with the same delays, offset-free with the input late too") {
        // The QP is on the input-delayed plant as without the late reading; the filter carries the
        // readings' delay states after it. The true plants are the late models themselves.
        const design::MPCCost        w{.Qy = 1e5, .Rdu = 1e-10};
        const design::KalmanNoise    dnoise{.Q = Matrix{{1e-2, 0.0}, {0.0, 1.0}}, .R = Matrix{{1e-6}}};
        const design::InputDelay     in{0.4 * kTs};
        const design::OutputDelay<2> out{1.4 * kTs};
        const auto                   both = design::mpc<40, 10>(mass_spring(), kTs, w, dnoise, design::InputDisturbance{.walk = 1.0}, in, out);
        REQUIRE(both.success);
        static_assert(decltype(both.mpc)::NXA == 3 + 1 + 1); // [x; v(k−1)], u′ and d: none of the readings' delay states
        const auto kf = design::kalman(mass_spring(), kTs, dnoise, design::InputDisturbance{.walk = 1.0}, in, out);
        CHECK(within_ulps(both.observer.M, kf.M, 64.0)); // two instantiations of one design: to rounding
        CHECK(within_ulps(both.target.target_d, design::detail::steady_state_target(mass_spring(), kTs, design::InputDisturbance{}, in, out).target_d, 64.0));
        MPC           cb{both};
        Truth<5>      b{discretize(mass_spring(), kTs, in, out).value()};
        const ColVec  r{0.2};
        Tail          tb;
        constexpr int n = 2000;
        for (int k = 0; k < n; ++k) {
            b.step(cb.step(r, b.y()), (k > n / 4) ? 0.5 : 0.0);
            tb.add(k, n, b.position() - 0.2);
        }
        CHECK(tb.worst < 1e-5);
        CHECK(cb.disturbance_estimate()(0) == doctest::Approx(0.5).epsilon(1e-3));

        //! Without a disturbance the target is the nominal one, on the filter's model: the readings' delay states at the steady output
        const design::KalmanNoise noise{.Q = Matrix{{1e-2, 0.0}, {0.0, 1.0}}, .R = Matrix{{1e-6}}};
        const auto                late = design::mpc<40, 10>(mass_spring(), kTs, w, noise, design::TrackedOutputs{}, out);
        REQUIRE(late.success);
        CHECK(late.target.target_r(0, 0) == doctest::Approx(1.0).epsilon(1e-9)); // per unit r: the position
        CHECK(late.target.target_r(2, 0) == doctest::Approx(1.0).epsilon(1e-9)); // and both readings on their way
        CHECK(late.target.target_r(3, 0) == doctest::Approx(1.0).epsilon(1e-9));
    }

    TEST_CASE("the measured-state laws take N delay states: whole samples, a fraction, spare capacity") {
        check_measured_laws<2>(2.0 * kTs);
        check_measured_laws<5>(5.0 * kTs);
        check_measured_laws<3>(2.4 * kTs);
        check_measured_laws<5>(2.4 * kTs);
    }

    TEST_CASE("the laws that read the output take N delay states: whole samples, a fraction, spare capacity") {
        check_output_laws<2>(2.0 * kTs);
        check_output_laws<5>(5.0 * kTs);
        check_output_laws<3>(2.4 * kTs);
        check_output_laws<5>(2.4 * kTs);
    }

    TEST_CASE("two inputs on two delay states each: offset-free LQG and MPC on the true plant") {
        const StateSpace<2, 2, 2, double, 2, 2> plant{.A = {{-1.0, 0.2}, {0.1, -2.0}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};
        constexpr double                        theta = 2.0 * kTs;
        const auto                              model = discretize(plant, kTs, design::InputDelay<2>{theta}).value();
        const auto                              truth = test::delay_state_form<2>(plant, kTs, theta);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(model)>, StateSpace<6, 2, 2, double, 2, 2>>);
        const design::KalmanNoise noise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-6};
        const Matrix<2, 2>        walk = Matrix<2, 2>::identity() * 1e-2;
        const ColVec              r{0.3, -0.2};
        const ColVec              load{0.4, 0.1};

        const auto run = [&](auto& law) {
            ColVec<6> x{};
            Tail      e;
            for (int k = 0; k < 2000; ++k) {
                const ColVec<2> y = truth.C * x;
                const ColVec<2> u = law.step(r, y);
                e.add(k, 2000, std::abs(y[0] - r[0]) + std::abs(y[1] - r[1]));
                x = truth.A * x + truth.B * ColVec<2>((k > 500) ? ColVec<2>(u + load) : u);
            }
            CHECK(e.worst < 1e-4);
        };

        const auto lq = design::state_feedback(model, design::LQRCost{.Q = blkdiag(Matrix<2, 2>::identity() * 1e3, Matrix<4, 4>{}), .R = Matrix<2, 2>::identity() * 1e-2}, noise, design::InputDisturbance{.walk = walk});
        REQUIRE(lq.success);
        LQG holding{lq};
        run(holding);

        design::MPCCost w{.Qy = Matrix<2, 2>::identity() * 1e3, .Rdu = Matrix<2, 2>::identity() * 1e-2};
        const auto      mpc = design::mpc<30, 5>(model, w, noise, design::InputDisturbance{.walk = walk});
        REQUIRE(mpc.success);
        MPC planning{mpc};
        run(planning);
    }

    TEST_CASE("a law on N delay states is designed at compile time and deployed in float") {
        static constexpr StateSpace<1, 1, 1, double, 1, 1> lag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
        static constexpr auto                              model = *discretize(lag, 0.05, design::InputDelay<2>{0.075});
        static constexpr auto                              res = design::state_feedback(model, design::LQRCost{.Q = blkdiag(Matrix{{1.0}}, Matrix<2, 2>{}), .R = 0.1}, design::KalmanNoise{.Q = 0.05, .R = 0.001});
        static_assert(res.success);
        static constinit LQG law{res.as<float>()};
        CHECK(damp::isfinite(law.step(ColVec{1.0F})));
    }
}
