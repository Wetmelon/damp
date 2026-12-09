// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_offset_free_mpc.cpp
 * @brief Offset-free MPC: design::mpc with a KalmanNoise and a disturbance model, run as OFMPC from the
 *        output measurement alone.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "delay_state_form.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double Ts = 0.1;

// Double integrator, ZOH-discretized at Ts = 0.1, position output only; process noise on both
// states (G = I), measurement noise on the reading (H = I).
constexpr StateSpace<2, 1, 1, double, 2, 1> double_integrator{
    .A = {{1.0, Ts}, {0.0, 1.0}},
    .B = {{0.5 * Ts * Ts}, {Ts}},
    .C = {{1.0, 0.0}},
    .Ts = Ts,
};

/// The estimator's noise: unit process and measurement noise; the input disturbance's walk is unit too (offset_free).
constexpr design::KalmanNoise<2, 1> kUnitNoise{.Q = Matrix<2, 2>::identity(), .R = 1.0};

constexpr ColVec<2> plant_step(const ColVec<2>& x, double u_effective) {
    return ColVec<2>{
        x(0) + (Ts * x(1)) + (0.5 * Ts * Ts * u_effective),
        x(1) + (Ts * u_effective),
    };
}

/// An offset-free design on the double integrator: an input disturbance of unit walk, the position held, and any further options @p opts.
template<size_t NP, size_t NC, typename Cost, typename... Opts>
constexpr auto offset_free(const Cost& w, const design::InputLimits<1>& c = {}, const design::KalmanNoise<2, 1>& noise = kUnitNoise, const Opts&... opts) {
    return design::mpc<NP, NC>(double_integrator, w, c, noise, design::InputDisturbance{.walk = 1.0}, opts...);
}

auto move_weight(double rdu) {
    design::MPCCost w{.Rdu = rdu};
    return w;
}

} // namespace

TEST_CASE("offset-free MPC rejects an unknown input disturbance from output feedback") {
    // The controller sees only y = position; the plant carries a constant
    // unmodeled load d. The disturbance estimate must converge to d and the
    // output must settle on the reference with no offset — the case the bare
    // velocity-form MPC cannot handle.
    const auto art = offset_free<15, 5>(move_weight(0.05), {}, design::KalmanNoise{Matrix<2, 2>::identity(), Matrix{{0.01}}});
    REQUIRE(art.success);

    OFMPC        controller{art};
    ColVec<2>    x{};
    const ColVec r{0.5};
    const double d_load = 0.3;

    for (size_t k = 0; k < 600; ++k) {
        const auto u = controller.step(r, ColVec<1>{x(0)});
        x = plant_step(x, u(0) + d_load);
    }

    CHECK(x(0) == doctest::Approx(0.5).epsilon(1e-3));
    CHECK(x(1) == doctest::Approx(0.0).epsilon(1e-3));
    CHECK(controller.disturbance_estimate()(0) == doctest::Approx(d_load).epsilon(1e-3));
    // Steady state: the applied input cancels the load.
    CHECK(controller.applied()(0) == doctest::Approx(-d_load).epsilon(1e-2));
}

TEST_CASE("the disturbance limit clamps OFMPC's disturbance estimate, and moves at run time") {
    const auto art = offset_free<15, 5>(move_weight(0.05), {}, design::KalmanNoise{Matrix<2, 2>::identity(), Matrix{{0.01}}});
    REQUIRE(art.success);
    OFMPC        controller{art};
    ColVec<2>    x{};
    const double d_load = 0.3;
    const auto   hold = [&] {
        double worst = 0.0;
        for (size_t k = 0; k < 600; ++k) {
            const auto u = controller.step(ColVec{0.5}, ColVec<1>{x(0)});
            x = plant_step(x, u(0) + d_load);
            worst = std::fmax(worst, std::fabs(controller.disturbance_estimate()(0)));
        }
        return worst;
    };
    auto lim = controller.limits();
    CHECK(lim.disturbance.upper(0) == damp::numeric_limits<double>::max()); // unbounded by default
    lim.disturbance = {.lower = -0.1, .upper = 0.1};
    REQUIRE(controller.set_limits(lim));
    CHECK(hold() <= 0.1);
    CHECK(controller.disturbance_estimate()(0) == 0.1);
    lim.disturbance.upper(0) = 1.0;
    REQUIRE(controller.set_limits(lim));
    static_cast<void>(hold());
    CHECK(controller.disturbance_estimate()(0) == doctest::Approx(d_load).epsilon(1e-3));
    CHECK(x(0) == doctest::Approx(0.5).epsilon(1e-3)); // offset-free again

    // The filter is the law's to restart, as the LQ laws' is, from an absolute estimate: the anchor stays.
    REQUIRE(controller.estimator.anchor_disturbance()(0) != 0.0);
    controller.estimator.reset(ColVec{0.2, 0.0}, ColVec{0.05});
    CHECK(controller.estimator.state_estimate()(0) == doctest::Approx(0.2).epsilon(1e-12));
    CHECK(controller.estimator.state_estimate()(1) == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(controller.estimator.disturbance_estimate()(0) == doctest::Approx(0.05).epsilon(1e-12));
}

TEST_CASE("OutputLimits index the plant's outputs; a disturbance model's list is the outputs r holds") {
    //! Three readings (two positions and the first axis's speed), the positions held offset-free:
    //! InputDisturbance{{0, 2}} holds readings 0 and 2 at r, and the QP weighs and bounds every
    //! reading, so OutputLimits' index 2 is reading 2. Before the weights covered every output they
    //! and the limits were on the two listed ones (a 2 × 2 Qy, the bound at index 1); a zero
    //! weight on the speed reproduces that design, and the numbers below were recorded with it.
    constexpr double              big = damp::numeric_limits<double>::max();
    constexpr StateSpace<4, 2, 3> two_axes{
        .A = {{1.0, Ts, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, Ts}, {0.0, 0.0, 0.0, 1.0}},
        .B = {{0.5 * Ts * Ts, 0.0}, {Ts, 0.0}, {0.0, 0.5 * Ts * Ts}, {0.0, Ts}},
        .C = {{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}},
        .Ts = Ts,
    };
    const design::MPCCost        w{.Qy = diag(1.0, 0.0, 1.0), .Rdu = Matrix<2, 2>::identity() * 0.1}; // the speed unweighted, as when the weights were on the listed outputs alone
    const design::InputLimits<2> limits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};
    const design::KalmanNoise    noise{.Q = Matrix<4, 4>::identity() * 0.01, .R = Matrix<3, 3>::identity() * 0.001};
    const Matrix<2, 2>           walk = Matrix<2, 2>::identity() * 0.01;
    const design::OutputLimits   second{.outputs = {2}, .upper = {0.4}};
    const design::OutputLimits   both{.outputs = {0, 2}, .lower = {-big, -big}, .upper = {big, 0.4}};

    const auto a = design::mpc<12, 4>(two_axes, w, limits, noise, design::InputDisturbance{.outputs = {0, 2}, .walk = walk}, second, design::TerminalCost{}); // the plain cost y_lim's commands were recorded on
    const auto b = design::mpc<12, 4>(two_axes, w, limits, both, noise, design::InputDisturbance{.outputs = {0, 2}, .walk = walk}, design::TerminalCost{});
    REQUIRE(a.success);
    REQUIRE(b.success);
    static_assert(std::remove_cvref_t<decltype(a.mpc)>::NI == (2 * 8) + (2 * 12) && std::remove_cvref_t<decltype(b.mpc)>::NI == (2 * 8) + (2 * 12 * 2));
    CHECK(design::mpc<12, 4>(two_axes, w, limits, noise, design::InputDisturbance{.outputs = {0, 2}, .walk = walk}, design::OutputLimits{.outputs = {3}}).status == design::DesignStatus::invalid_parameter); // three readings

    OFMPC        la{a};
    OFMPC        lb{b};
    ColVec<4>    x{};
    const ColVec load{0.1, -0.1};
    double       peak = 0.0;
    for (size_t k = 0; k < 60; ++k) {
        const ColVec<3> y = two_axes.C * x;
        const auto      ua = la.step(ColVec{1.0, 0.5}, y);
        const auto      ub = lb.step(ColVec{1.0, 0.5}, y);
        CHECK(ua(0) == doctest::Approx(ub(0)).epsilon(1e-12));
        CHECK(ua(1) == doctest::Approx(ub(1)).epsilon(1e-12));
        //! What y_lim = {.lower = {−max, −max}, .upper = {max, 0.4}} gave.
        if (k == 5) {
            CHECK(ua(1) == doctest::Approx(0.60094661314027675).epsilon(1e-8));
        }
        if (k == 8) {
            CHECK(ua(0) == doctest::Approx(0.89143486515705095).epsilon(1e-8));
            CHECK(ua(1) == doctest::Approx(-0.80115779012431809).epsilon(1e-8));
        }
        if (k == 15) {
            CHECK(ua(1) == doctest::Approx(0.0080972289661150956).epsilon(1e-8));
        }
        x = (two_axes.A * x) + (two_axes.B * (ua + load));
        peak = damp::max(peak, x(2));
    }
    CHECK(peak <= 0.4 + 0.02); // reading 2, soft, held near its bound under the load
}

TEST_CASE("StateLimits bound an estimated state of an offset-free MPC: on the estimate's prediction") {
    // Only the position is measured; the speed is the filter's, bounded at 0.3 (2 without the bound).
    const design::InputLimits<1> limits{.lower = {-2.0}, .upper = {2.0}};
    const design::StateLimits    speed{.states = {1}, .lower = {-0.3}, .upper = {0.3}};
    const auto                   art = design::mpc<15, 5>(double_integrator, move_weight(0.01), limits, speed, design::KalmanNoise{Matrix<2, 2>::identity(), Matrix{{0.01}}}, design::InputDisturbance{.walk = 1.0});
    REQUIRE(art.success);
    const auto run = [&](double load) {
        OFMPC     controller{art};
        ColVec<2> x{};
        double    peak = 0.0;
        for (size_t k = 0; k < 600; ++k) {
            const auto u = controller.step(ColVec{2.0}, ColVec<1>{x(0)});
            x = plant_step(x, u(0) + load);
            peak = std::fmax(peak, x(1));
        }
        CHECK(x(0) == doctest::Approx(2.0).epsilon(1e-3)); // offset-free
        return peak;
    };
    CHECK(run(0.0) <= 0.3 + 1e-3); // the model is the plant: the bound holds, to its soft slack
    // A load the filter has not caught yet carries the plant past what the estimate predicts
    // (0.44 here): the bound is on the estimate, so it is as good as the estimate.
    CHECK(run(0.3) <= 0.5);
}

TEST_CASE("offset-free MPC removes steady-state error under plant gain mismatch") {
    // The real plant has 30% more input gain than the model. The disturbance
    // integrator absorbs the mismatch at steady state.
    const auto art = offset_free<15, 5>(move_weight(0.05));
    REQUIRE(art.success);

    OFMPC        controller{art};
    ColVec<2>    x{};
    const ColVec r{1.0};

    for (size_t k = 0; k < 800; ++k) {
        const auto u = controller.step(r, ColVec<1>{x(0)});
        x = plant_step(x, 1.3 * u(0)); // plant gain != model gain
    }

    CHECK(x(0) == doctest::Approx(1.0).epsilon(5e-3));
    CHECK(x(1) == doctest::Approx(0.0).epsilon(5e-3));
}

TEST_CASE("offset-free MPC removes a sensor bias (OutputDisturbance, C_d = I)") {
    // The bias reaches the controlled output, not the state: the target and the QP's reference
    // both hold C·x + C_d·d̂ at r. Without the C_d term the reading settled at r + d.
    constexpr StateSpace<2, 1, 1, double, 2, 1> plant{.A = {{0.9, 0.1}, {0.0, 0.8}}, .B = {{0.0}, {0.2}}, .C = {{1.0, 0.0}}, .Ts = 0.01};
    const design::KalmanNoise<2, 1>             noise{.Q = Matrix<2, 2>::identity() * 0.01, .R = 0.01};
    const auto                                  art = design::mpc<15, 5>(plant, move_weight(0.05), noise, design::OutputDisturbance{.walk = 0.01});
    REQUIRE(art.success);

    OFMPC        controller{art};
    ColVec<2>    x{};
    const double bias = 0.3;
    double       y = 0.0;
    for (int k = 0; k < 6000; ++k) {
        y = (plant.C * x)(0) + bias;
        const auto u = controller.step(ColVec{1.0}, ColVec<1>{y});
        x = (plant.A * x) + (plant.B * u);
    }
    CHECK(y == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(controller.disturbance_estimate()(0) == doctest::Approx(bias).epsilon(1e-4));

    // A finite output limit scales the outputs by its span, C_d·d̂ included: unscaled, the limit row
    // counted the bias 4 times, so r = 1.5 settled at 1.09 and r = 3 under a −1 bias at 3.0.
    const design::OutputLimits limit{.outputs = {0}, .lower = {-2.0}, .upper = {2.0}};
    const auto                 limited = design::mpc<15, 5>(plant, move_weight(0.05), noise, design::OutputDisturbance{.walk = 0.01}, limit);
    REQUIRE(limited.success);
    const auto settle = [&](double b, double r) {
        OFMPC     ctl{limited};
        ColVec<2> xs{};
        double    ys = 0.0;
        for (int k = 0; k < 6000; ++k) {
            ys = (plant.C * xs)(0) + b;
            const auto u = ctl.step(ColVec<1>{r}, ColVec<1>{ys});
            xs = (plant.A * xs) + (plant.B * u);
        }
        return ys;
    };
    CHECK(settle(0.4, 1.5) == doctest::Approx(1.5).epsilon(1e-4));
    CHECK(settle(-1.0, 3.0) == doctest::Approx(2.0).epsilon(1e-3));
}

TEST_CASE("offset-free MPC respects input limits while rejecting a load") {
    design::InputLimits<1> limits{.lower = {-0.6}, .upper = {0.6}};

    const auto art = offset_free<15, 5>(move_weight(0.05), limits);
    REQUIRE(art.success);

    OFMPC        controller{art};
    ColVec<2>    x{};
    const ColVec r{0.5};

    for (size_t k = 0; k < 800; ++k) {
        const auto u = controller.step(r, ColVec<1>{x(0)});
        CHECK(u(0) <= 0.6 + 1e-9);
        CHECK(u(0) >= -0.6 - 1e-9);
        x = plant_step(x, u(0) + 0.3); // load leaves ±0.3 of authority
    }
    CHECK(x(0) == doctest::Approx(0.5).epsilon(5e-3));
}

TEST_CASE("caller-sequenced predict/update/control matches the fused tick") {
    const auto art = offset_free<10, 4>(move_weight(0.05));
    REQUIRE(art.success);

    OFMPC fused{art};
    OFMPC sequenced{art};

    ColVec       xf{0.2, -0.1};
    ColVec       xs{0.2, -0.1};
    const ColVec r{0.4};

    for (size_t k = 0; k < 50; ++k) {
        const auto uf = fused.step(r, ColVec<1>{xf(0)});

        sequenced.back_calculate(sequenced.applied());
        sequenced.predict();
        sequenced.update(ColVec<1>{xs(0)});
        const auto us = sequenced.control(r);

        CHECK(uf(0) == doctest::Approx(us(0)).epsilon(1e-12));
        xf = plant_step(xf, uf(0));
        xs = plant_step(xs, us(0));
    }
}

TEST_CASE("ofmpc rejects undetectable disturbance models") {
    // B = 0: the input disturbance never reaches the output — the
    // Pannocchia–Rawlings rank condition fails.
    StateSpace<1, 1, 1, double, 1, 1> plant{};
    plant.A = Matrix{{0.9}};
    plant.B = Matrix{{0.0}};
    plant.C = Matrix{{1.0}};
    plant.Ts = 0.1;

    const auto art = design::mpc<5, 5>(plant, design::MPCCost{}, design::KalmanNoise<1, 1>{.Q = 1.0, .R = 1.0}, design::InputDisturbance{.walk = 1.0});
    CHECK_FALSE(art.success);
    CHECK(art.status == design::DesignStatus::not_detectable);
}

TEST_CASE("offset-free mpc is constexpr") {
    constexpr auto art = offset_free<3, 3>(design::MPCCost{});
    static_assert(art.success);
    static_assert(art.status == design::DesignStatus::ok);
    static_assert(art.observer.sys.Ts == Ts); // the plant's, not an invented sample time
}

TEST_CASE("a continuous plant is refused by the discrete form; continuous plant + Ts designs at Ts") {
    auto continuous = double_integrator;
    continuous.Ts = 0.0;
    const auto refused = design::mpc<15, 5>(continuous, design::MPCCost{}, kUnitNoise, design::InputDisturbance{.walk = 1.0});
    CHECK_FALSE(refused.success);
    CHECK(refused.status == design::DesignStatus::invalid_sample_time);
    const auto refused_model = design::mpc<15, 5>(continuous, design::MPCCost{}, kUnitNoise, design::CustomDisturbance{.Bd = continuous.B, .walk = 1.0});
    CHECK_FALSE(refused_model.success);
    CHECK(refused_model.status == design::DesignStatus::invalid_sample_time);

    //! The sample-time form takes the continuous plant only: a discrete one would be discretized twice.
    constexpr StateSpace<2, 1, 1, double, 2, 1> di{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
    const auto                                  sampled = design::mpc<10, 4>(di, 0.1, design::MPCCost{}, kUnitNoise, design::InputDisturbance{.walk = 1.0});
    CHECK(sampled.success);
    CHECK(sampled.status == design::DesignStatus::ok);
    CHECK(sampled.observer.sys.Ts == 0.1);
    StateSpace<2, 1, 1, double, 2, 1> discrete{};
    discrete.A = discretize(di, 0.1)->A;
    discrete.B = discretize(di, 0.1)->B;
    discrete.C = di.C;
    discrete.Ts = 0.1;
    CHECK(design::mpc<10, 4>(discrete, 0.1, design::MPCCost{}, kUnitNoise, design::InputDisturbance{.walk = 1.0}).status == design::DesignStatus::invalid_sample_time);
    CHECK(design::mpc<10, 4>(di, 0.0, design::MPCCost{}, kUnitNoise, design::InputDisturbance{.walk = 1.0}).status == design::DesignStatus::invalid_sample_time);
}

TEST_CASE("offset-free MPC deploys in float") {
    const auto art = offset_free<10, 4>(move_weight(0.05));
    REQUIRE(art.success);

    OFMPC            controller{art.as<float>()};
    ColVec<2, float> x{};
    const ColVec     r{0.5F};

    for (size_t k = 0; k < 600; ++k) {
        const auto u = controller.step(r, ColVec<1, float>{x(0)});
        x = ColVec<2, float>{
            x(0) + (0.1F * x(1)) + (0.005F * (u(0) + 0.3F)),
            x(1) + (0.1F * (u(0) + 0.3F)),
        };
    }
    CHECK(x(0) == doctest::Approx(0.5).epsilon(0.01));
}

TEST_CASE_TEMPLATE("offset-free MPC with soft output bounds, started outside them, solves every tick", T, float, double) {
    //! From the position reading alone, under an unknown load at the input. The float active set
    //! ended Degenerate on 18 of the 600 ticks from 1.5 and on 22 from 5: a row met through the
    //! slack alone lies at a sine of 2·10⁻⁴ from the active normals (qp.hpp).
    design::InputLimits<1>     limits{.lower = {-1.0}, .upper = {1.0}};
    design::InputRateLimits<1> moves{.lower = {-0.2 / Ts}, .upper = {0.2 / Ts}}; // 0.2 a tick
    const auto                 art = offset_free<30, 10>(move_weight(0.01), limits, kUnitNoise, moves, design::OutputLimits{.outputs = {0}, .lower = {-0.5}, .upper = {0.5}});
    REQUIRE(art.success);
    constexpr double load = 0.3; // unknown to the controller
    for (const double x0 : {1.5, 5.0}) {
        CAPTURE(x0);
        OFMPC     controller{art.template as<T>()};
        ColVec<2> x{x0, 0.0};
        size_t    unsolved = 0;
        for (size_t k = 0; k < 600; ++k) {
            const auto u = controller.step(ColVec<1, T>{T{0}}, ColVec<1, T>{static_cast<T>(x(0))});
            unsolved += (controller.last_status() != design::QPStatus::Success) ? 1U : 0U;
            x = plant_step(x, static_cast<double>(u(0)) + load);
        }
        CHECK(unsolved == 0);
        CHECK(x(0) == doctest::Approx(0.0).scale(1.0).epsilon(1e-6)); // offset-free: 2·10⁻⁸ in float
        CHECK(static_cast<double>(controller.disturbance_estimate()(0)) == doctest::Approx(load).epsilon(1e-4));
    }
}

TEST_CASE("step with the applied input: a downstream clamp reaches the held input and the estimator") {
    const auto art = offset_free<15, 5>(move_weight(0.05), {}, design::KalmanNoise{Matrix<2, 2>::identity(), Matrix{{0.01}}});
    REQUIRE(art.success);

    OFMPC        fused{art};
    OFMPC        split{art};
    const ColVec r{0.5};
    ColVec<2>    x{};
    for (size_t k = 0; k < 5; ++k) {
        const ColVec<1> y{x(0)};
        const auto      u_fused = fused.step(r, y);
        split.back_calculate(split.applied());
        const auto u_req = split.step(r, y);
        CHECK(u_req(0) == doctest::Approx(u_fused(0)));
        CHECK(split.applied()(0) == u_req(0)); // the command is the input applied until a back_calculate says otherwise
        x = plant_step(x, u_fused(0));
    }

    // A tighter downstream clamp: the next step predicts with the applied input, and its move starts from it.
    const ColVec<1> y{x(0)};
    split.back_calculate(ColVec{0.01});
    CHECK(split.applied()(0) == 0.01);
    const auto u_next = split.step(ColVec{5.0}, y);
    CHECK(split.applied()(0) == u_next(0));
}

namespace {

/// Motor and load masses on a compliant transmission: x = [p_motor, v_motor, p_load, v_load].
/// The motor force is the input; a force on the load is the disturbance. Sensors: the motor
/// encoder and an accelerometer on the load, which feels the load force directly. Nothing
/// measures the load position, the one output that matters: it is a third output row whose
/// reading the filter all but ignores (a variance of 10⁴ m²), listed as the controlled output.
struct CompliantDrive {
    static constexpr double Ts = 0.01;
    static constexpr double k = 400.0; ///< [N/m] transmission stiffness
    static constexpr double m = 1.0;   ///< [kg] each mass

    StateSpace<4, 1, 3, double, 4, 3> sys{};     ///< motor force in; encoder, accelerometer, load position out
    Matrix<4, 1>                      G_load{};  ///< discrete entry of the load force
    Matrix<3, 1>                      Cd_load{}; ///< the accelerometer feels it directly

    CompliantDrive() {
        Matrix<4, 4> Ac{};
        Ac(0, 1) = 1.0;
        Ac(1, 0) = -k / m;
        Ac(1, 1) = -2.0;
        Ac(1, 2) = k / m;
        Ac(2, 3) = 1.0;
        Ac(3, 0) = k / m;
        Ac(3, 2) = -k / m;
        Ac(3, 3) = -2.0;
        StateSpace<4, 2, 3> cont{.A = Ac};
        cont.B(1, 0) = 1.0 / m; // motor force
        cont.B(3, 1) = 1.0 / m; // load force
        cont.C(0, 0) = 1.0;
        for (std::size_t c = 0; c < 4; ++c) {
            cont.C(1, c) = Ac(3, c);
        }
        cont.C(2, 2) = 1.0;
        const auto disc = discretize(cont, Ts, DiscretizationMethod::ZOH).value();
        sys.A = disc.A;
        sys.B = disc.B.block<4, 1>(0, 0);
        sys.C = disc.C;
        sys.Ts = Ts;
        G_load = disc.B.block<4, 1>(0, 1);
        Cd_load(1, 0) = 1.0 / m;
    }

    [[nodiscard]] ColVec<3> measure(const ColVec<4>& x, double load_force) const {
        return (sys.C * x) + (Cd_load * ColVec<1>{load_force});
    }
    [[nodiscard]] ColVec<4> step(const ColVec<4>& x, double u, double load_force) const {
        return (sys.A * x) + (sys.B * ColVec<1>{u}) + (G_load * ColVec<1>{load_force});
    }
};

/// The load position (row 2) weighed alone: the design the weights on the listed output gave.
auto load_weights() {
    design::MPCCost w{.Qy = diag(0.0, 0.0, 1.0e6), .Rdu = 1.0};
    return w;
}


/// The load force where it acts, felt by the accelerometer; the load position (row 2) held.
design::CustomDisturbance<4, 3, 1, 1, double, 1> load_force_model(const CompliantDrive& plant) {
    return design::CustomDisturbance{.Bd = plant.G_load, .Cd = plant.Cd_load, .outputs = {2}, .walk = 1.0};
}

/// The estimator's noise on the drive: the encoder exact, the accelerometer noisy, the load position unread.
design::KalmanNoise<4, 3> drive_noise() {
    return design::KalmanNoise<4, 3>{
        .Q = Matrix<4, 4>::identity() * 1.0e-8,
        .R = Matrix{{1.0e-8, 0.0, 0.0}, {0.0, 1.0e-2, 0.0}, {0.0, 0.0, 1.0e4}},
    };
}

} // namespace

TEST_CASE("offset-free MPC: a load force sensed by an accelerometer, the load held at r") {
    // Two sensors, one input, a disturbance where it acts, and a controlled output nobody
    // measures. The load-force model holds the load exactly at r. The input-disturbance
    // model, given the same controlled output, explains the load force as a motor force,
    // so it believes the spring relaxed and leaves the load off by F/k.
    const CompliantDrive plant;
    const auto           art_load = design::mpc<40, 8>(plant.sys, load_weights(), drive_noise(), load_force_model(plant));
    const auto           art_input = design::mpc<40, 8>(plant.sys, load_weights(), drive_noise(), design::InputDisturbance{.outputs = {2}, .walk = 1.0});
    REQUIRE(art_load.success);
    REQUIRE(art_input.success);
    static_assert(decltype(OFMPC{art_load})::NDE == 1);
    static_assert(decltype(OFMPC{art_load})::NYM == 3);

    OFMPC        c_load{art_load};
    OFMPC        c_input{art_input};
    ColVec<4>    x_load{};
    ColVec<4>    x_input{};
    const ColVec r{0.01};
    const double force = -0.8;
    for (int i = 0; i < 1500; ++i) {
        x_load = plant.step(x_load, c_load.step(r, plant.measure(x_load, force))(0), force);
        x_input = plant.step(x_input, c_input.step(r, plant.measure(x_input, force))(0), force);
    }
    const double deflection = std::abs(force) / CompliantDrive::k;
    CHECK(x_load(2) == doctest::Approx(0.01).epsilon(1e-4));                         // offset-free
    CHECK(c_load.disturbance_estimate()(0) == doctest::Approx(force).epsilon(1e-3)); // and the force found
    CHECK(std::abs(x_input(2) - 0.01) > 0.5 * deflection);                           // ≈ F/k off
    CHECK(std::abs(c_input.state_estimate()(0) - c_input.state_estimate()(2)) < 0.1 * deflection);
}

TEST_CASE("offset-free MPC with a general disturbance model honours the input and rate limits") {
    const CompliantDrive       plant;
    design::InputLimits<1>     limits{.lower = {-1.0}, .upper = {1.0}};
    design::InputRateLimits<1> moves{.lower = {-0.05 / CompliantDrive::Ts}, .upper = {0.05 / CompliantDrive::Ts}}; // 0.05 a tick
    const auto                 art = design::mpc<40, 8>(plant.sys, load_weights(), limits, moves, drive_noise(), load_force_model(plant));
    REQUIRE(art.success);

    OFMPC        ctrl{art};
    ColVec<4>    x{};
    const ColVec r{0.01};
    const double force = -0.8; // holding it takes u = 0.8 of the ±1 authority
    double       u_prev = 0.0;
    double       worst_u = 0.0;
    double       worst_du = 0.0;
    for (int i = 0; i < 2000; ++i) {
        const double u = ctrl.step(r, plant.measure(x, force))(0);
        worst_u = std::max(worst_u, std::abs(u));
        worst_du = std::max(worst_du, std::abs(u - u_prev));
        u_prev = u;
        x = plant.step(x, u, force);
    }
    CHECK(worst_u <= 1.0 + 1e-9);
    CHECK(worst_du <= 0.05 + 1e-9);
    CHECK(worst_du > 0.04); // the rate limit was reached, not idle
    CHECK(x(2) == doctest::Approx(0.01).epsilon(1e-4));
}

TEST_CASE("offset-free MPC on the ADMM policy reports an infeasible tick like the active-set default") {
    // A held input of 2.0 outside |u| <= 0.5, which |Δu| <= 0.1 cannot reach in one move.
    design::InputLimits<1>     limits{.lower = {-0.5}, .upper = {0.5}};
    design::InputRateLimits<1> moves{.lower = {-0.1 / Ts}, .upper = {0.1 / Ts}}; // 0.1 a tick
    const auto                 art = offset_free<15, 5>(move_weight(0.05), limits, kUnitNoise, moves, design::QPIterations{20000});
    REQUIRE(art.success);

    using Ctl = decltype(OFMPC{art});
    OFMPC        exact{art};
    OFMPC        admm{art, design::AdmmSolver<Ctl::NZ1, Ctl::NI1, double>{}};
    const ColVec r{1.0};
    const ColVec y{0.0};

    exact.back_calculate(ColVec{2.0});
    admm.back_calculate(ColVec{2.0});
    const auto ue = exact.step(r, y);
    const auto ua = admm.step(r, y);
    CHECK(exact.last_status() == design::QPStatus::Infeasible);
    CHECK(admm.last_status() == design::QPStatus::Infeasible);
    CHECK(admm.last_iterations() < 1000);
    CHECK(ue(0) == doctest::Approx(0.5));
    CHECK(ua(0) == doctest::Approx(0.5));

    exact.back_calculate(ColVec{0.3});
    admm.back_calculate(ColVec{0.3});
    const auto ue2 = exact.step(r, y);
    const auto ua2 = admm.step(r, y);
    CHECK(exact.last_status() == design::QPStatus::Success);
    CHECK(admm.last_status() == design::QPStatus::Success);
    CHECK(ua2(0) == doctest::Approx(ue2(0)).epsilon(1e-4));
}

TEST_CASE("offset-free MPC: InputDisturbance is the explicit model B_d = B, z = y") {
    const auto by_spec = offset_free<10, 4>(move_weight(0.05));
    const auto by_model = design::mpc<10, 4>(double_integrator, move_weight(0.05), kUnitNoise, design::CustomDisturbance{.Bd = double_integrator.B, .walk = 1.0});
    static_assert(std::is_same_v<decltype(by_spec), decltype(by_model)>);
    REQUIRE(by_spec.success);
    REQUIRE(by_model.success);
    CHECK(within_ulps(by_spec.mpc.H, by_model.mpc.H, 64.0)); // two instantiations of one design: to rounding
    CHECK(within_ulps(by_spec.mpc.F_x, by_model.mpc.F_x, 64.0));
    CHECK(within_ulps(by_spec.observer.M, by_model.observer.M, 64.0));
}

TEST_CASE("offset-free MPC rejects an undetectable or unsupported general disturbance model") {
    // Two disturbances that both enter exactly as the input does: the sensors cannot tell
    // them apart (rank [A−I, Bd; C, Cd] < NX + ND).
    const CompliantDrive                             plant;
    design::CustomDisturbance<4, 3, 2, 1, double, 2> twins{.outputs = {2}, .walk = diag(1.0, 1.0)};
    twins.Bd.block<4, 1>(0, 0) = plant.sys.B;
    twins.Bd.block<4, 1>(0, 1) = plant.sys.B;
    const auto twins_art = design::mpc<10, 4>(plant.sys, load_weights(), design::KalmanNoise<4, 3>{.Q = Matrix<4, 4>::identity(), .R = Matrix<3, 3>::identity()}, twins);
    CHECK_FALSE(twins_art.success);
    CHECK(twins_art.status == design::DesignStatus::not_detectable);

    // A controlled output with feedthrough is outside the condensed MPC (D_z = 0 only).
    auto feedthrough = plant.sys;
    feedthrough.D(2, 0) = 1.0;
    const auto refused = design::mpc<10, 4>(feedthrough, load_weights(), drive_noise(), load_force_model(plant));
    CHECK_FALSE(refused.success);

    // A failed design still deploys: zero estimate, finite (zero) move.
    OFMPC      idle{refused};
    const auto u = idle.step(ColVec{0.01}, ColVec<3>{});
    CHECK(damp::isfinite(u(0)));

    // A controlled output out of range is refused.
    CHECK(design::mpc<10, 4>(plant.sys, load_weights(), drive_noise(), design::InputDisturbance{.outputs = {3}, .walk = 1.0}).status == design::DesignStatus::bad_weights);
}

namespace {

/// The heater of examples/control/heater_ofmpc with its 2.5-sample dead time in the model, the
/// process noise on the block's temperature (G = e₀).
constexpr StateSpace<1, 1, 1, double, 1, 1> kBlock{.A = {{-1.0 / 30.0}}, .B = {{6.0 / 30.0}}, .C = {{1.0}}};

constexpr StateSpace<4, 1, 1, double, 1, 1> heater_model() {
    auto m = test::delay_state_form<3>(kBlock, 2.0, 5.0);
    m.G = Matrix{{1.0}, {0.0}, {0.0}, {0.0}};
    return m;
}

constexpr auto kHeater = heater_model();

/// The heater's offset-free design: the power in [0, @p u_max], an input disturbance.
template<size_t NC>
auto heater_design(double u_max, bool terminal_weight = true) {
    design::MPCCost<double, double> w{.Qy = 1.0, .Rdu = 10.0}; // named: clang deduces nothing here (llvm/llvm-project#114870)
    if (terminal_weight) {
    }
    design::InputLimits<1> c{.lower = {0.0}, .upper = {u_max}};
    const auto             art = design::mpc<30, NC>(kHeater, w, c, design::KalmanNoise{.Q = Matrix{{0.01}}, .R = Matrix{{0.01}}}, design::InputDisturbance{.walk = 0.05});
    REQUIRE(art.success);
    return art;
}

} // namespace

TEST_SUITE("offset-free MPC float runtime") {
    // At a 185-unit operating point the QP gradient F_x·x − F_r·r is a small difference of
    // large terms, and in float the lost digits left the heater example's power chattering
    // by 0.3 W every period at steady state. Posed about the steady-state target (x_t, u_t)
    // the gradient is a sum of small terms and the held input is constant.
    TEST_CASE("the held input does not chatter at a large operating point") {
        OFMPC mpc{heater_design<4>(40.0).as<float>()};

        // the model itself as the plant, in double
        ColVec<4>   x{};
        const float r = 185.0f;
        float       u_lo = 1e9f;
        float       u_hi = -1e9f;
        for (int k = 0; k < 400; ++k) {
            const float y = static_cast<float>((kHeater.C * x)(0, 0));
            const float u = mpc.step(ColVec<1, float>{r}, ColVec<1, float>{y})[0];
            x = kHeater.A * x + kHeater.B * ColVec<1>{static_cast<double>(u)};
            if (k >= 300) {
                u_lo = std::min(u_lo, u);
                u_hi = std::max(u_hi, u);
            }
        }
        CHECK(u_hi - u_lo < 5e-3f); // was ≈ 0.3 about the origin
        CHECK(u_hi == doctest::Approx(185.0 / 6.0).epsilon(1e-3));
    }

    // A Δu-form Hessian is graded: the first move drives every later output, so its diagonal
    // is 10⁴ times the last move's. Cholesky's pivot floor once scaled with the matrix size
    // (N·64·eps); with 30 moves in float it refused the early pivots, which carry only a few
    // terms' roundoff, every tick reported NotPositiveDefinite and the heater stayed at 0 W.
    TEST_CASE("a float runtime factors the Hessian of a 30-move control horizon") {
        const auto art = heater_design<30>(40.0, false);
        CHECK(mat::cholesky(art.mpc.H.as<float>()).has_value());

        OFMPC     mpc{art.as<float>()};
        ColVec<4> x{};
        float     u_peak = 0.0f;
        float     u = 0.0f;
        int       failed_solves = 0;
        for (int k = 0; k < 300; ++k) {
            const float y = static_cast<float>((kHeater.C * x)(0, 0));
            u = mpc.step(ColVec{185.0f}, ColVec<1, float>{y})[0];
            failed_solves += (mpc.last_status() != design::QPStatus::Success) ? 1 : 0;
            u_peak = std::max(u_peak, u);
            x = kHeater.A * x + kHeater.B * ColVec<1>{static_cast<double>(u)};
        }
        CHECK(failed_solves == 0);
        CHECK(u_peak == doctest::Approx(40.0)); // full power during the heat-up
        CHECK(u == doctest::Approx(185.0 / 6.0).epsilon(1e-3));
    }
}

TEST_SUITE("offset-free MPC error-state estimator") {
    /// The tick in absolute coordinates, from public parts: the steady-state filter on [x; d] and
    /// an MPC on the measured state that takes the estimate as its state and d̂ as a measured
    /// disturbance (the same QP).
    template<typename T>
    struct AbsoluteReplica {
        static constexpr auto law_design(double u_max) {
            const StateSpace                plant{.A = kHeater.A, .B = kHeater.B, .C = kHeater.C, .Ts = kHeater.Ts};
            design::MPCCost<double, double> w{.Qy = 1.0, .Rdu = 10.0}; // named: clang deduces nothing here (llvm/llvm-project#114870)
            design::InputLimits<1>          c{.lower = {0.0}, .upper = {u_max}};
            return design::mpc<30, 4>(plant, w, c, design::MeasuredDisturbance{kHeater.B}, design::TrackedOutputs{});
        }
        using Law = decltype(MPC{law_design(1.0).template as<T>()});

        Law                           mpc;
        FixedGainObserver<5, 1, 1, T> kf;
        ColVec<1, T>                  u_prev{};
        template<typename Art>
        AbsoluteReplica(const Art& a, double u_max)
            : mpc(law_design(u_max).template as<T>()), kf(a.observer) {}
        T tick(T r, T y) {
            kf.predict(u_prev);
            kf.update(ColVec<1, T>{y}, u_prev);
            ColVec<4, T> x{};
            for (size_t i = 0; i < 4; ++i) {
                x(i) = kf.state()(i);
            }
            const ColVec<1, T> d{kf.state()(4)};
            const ColVec<1, T> u = mpc.step(ColVec<1, T>{r}, d, x); // the estimate as the measured state, d̂ as a measured disturbance
            u_prev = u;
            return u(0);
        }
    };

    TEST_CASE("equal to the absolute-coordinate tick in double, through saturation and a load step") {
        const auto              art = heater_design<4>(40.0);
        OFMPC                   esk{art};
        AbsoluteReplica<double> abs{art, 40.0};
        ColVec<4>               xa{};
        ColVec<4>               xb{};
        double                  worst = 0.0;
        for (int k = 0; k < 400; ++k) {
            const double w = (k >= 200) ? -0.8 : 0.0; // an unmeasured heat loss
            const double ua = esk.step(ColVec{185.0}, ColVec<1>{(kHeater.C * xa)(0, 0)})[0];
            const double ub = abs.tick(185.0, (kHeater.C * xb)(0, 0));
            worst = std::max(worst, std::abs(ua - ub));
            xa = kHeater.A * xa + kHeater.B * ColVec<1>{ua + w};
            xb = kHeater.A * xb + kHeater.B * ColVec<1>{ub + w};
        }
        CHECK(worst <= 1e-9 * 40.0);
        CHECK(std::abs((kHeater.C * xa)(0, 0) - 185.0) < 1e-6);
        // the public estimates are absolute
        CHECK(esk.state_estimate()(0) == doctest::Approx(185.0).epsilon(1e-6));
        CHECK(esk.disturbance_estimate()(0) == doctest::Approx(-0.8).epsilon(1e-4));
    }

    TEST_CASE("float at a large operating point: the deviation form holds the measurement's floor") {
        // Setpoint 1e5 (in whatever unit), input bound 5e4. A float holds 1e5 to 8e-3, and the
        // measurement y arrives as a float, so that resolution is the floor of any form. The
        // deviation form removes the filter recursion's and the gradient's own rounding at that
        // magnitude: the held input stays within a few ulp(y)·gain of 16667.
        OFMPC     esk{heater_design<4>(5.0e4).as<float>()};
        ColVec<4> xa{};
        float     lo_e = 1e30f;
        float     hi_e = -1e30f;
        for (int k = 0; k < 600; ++k) {
            const float ua = esk.step(ColVec{1.0e5f}, ColVec<1, float>{static_cast<float>((kHeater.C * xa)(0, 0))})[0];
            xa = kHeater.A * xa + kHeater.B * ColVec<1>{static_cast<double>(ua)};
            if (k >= 500) {
                lo_e = std::min(lo_e, ua);
                hi_e = std::max(hi_e, ua);
            }
        }
        const float held = 1.0e5f / 6.0f;
        CHECK(hi_e - lo_e <= 3e-5f * held); // within a few ulp(y)·gain: the measurement's floor
        CHECK(std::abs((kHeater.C * xa)(0, 0) - 1.0e5) < 1.0);
    }
}

TEST_SUITE("offset-free MPC terminal") {
    TEST_CASE("default design: the DARE terminal cost, no terminal rows") {
        const auto art = offset_free<8, 4>(design::MPCCost{});
        REQUIRE(art.success);
        CHECK(art.mpc.n_terminal == 0);
        CHECK(art.mpc.terminal == design::detail::MPCTerminal::dare_cost);
        CHECK(mat::cholesky(art.mpc.P).has_value());
        const auto plain = offset_free<8, 4>(design::MPCCost{}, {}, kUnitNoise, design::TerminalCost{});
        REQUIRE(plain.success);
        CHECK(plain.mpc.terminal == design::detail::MPCTerminal::weight);
        CHECK(plain.mpc.P(0, 0) == 0.0);
        static_assert(decltype(OFMPC{art})::NYM == 1); // the measurement is the reading y, not the state: a filter reconstructs x
        static_assert(decltype(OFMPC{art})::NDE == 1);
    }

    TEST_CASE("DareCost fills a PD terminal Hessian") {
        const auto art = offset_free<8, 4>(design::MPCCost{}, {}, kUnitNoise, design::DareCost{});
        REQUIRE(art.success);
        CHECK(art.mpc.n_terminal == 0);
        CHECK(art.mpc.terminal == design::detail::MPCTerminal::dare_cost);
        CHECK(art.mpc.P(0, 0) != doctest::Approx(0.0));
        CHECK(mat::cholesky(art.mpc.P).has_value());
    }

    TEST_CASE("an InvariantSet: the set moves with the estimated disturbance's target") {
        design::InputLimits<1>     limits{.lower = {-1.0}, .upper = {1.0}};
        const design::OutputLimits position{.outputs = {0}, .lower = {-1.0}, .upper = {1.0}};

        const auto art = offset_free<4, 4>(move_weight(0.01), limits, kUnitNoise, position, design::InvariantSet<64>{});
        REQUIRE(art.success);
        REQUIRE(art.mpc.n_terminal > 0);
        CHECK(art.mpc.terminal == design::detail::MPCTerminal::invariant_set);

        OFMPC law{art};
        static_assert(decltype(law)::NI1 == (2 * 4) + (2 * 4) + 64 + 1);

        // Regulation from the reading under an unmeasured load: the terminal set sits about the
        // target the load estimate moves (u_t = −d̂), so every solve stays feasible.
        const ColVec r{0.0};
        ColVec       x{0.02, 0.0};
        for (size_t k = 0; k < 300; ++k) {
            const auto u = law.step(r, ColVec<1>{x(0)});
            CHECK(law.last_status() == design::QPStatus::Success);
            CHECK(u(0) <= 1.0 + 1e-9);
            CHECK(u(0) >= -1.0 - 1e-9);
            x = plant_step(x, u(0) + 0.2);
        }
        CHECK(x(0) == doctest::Approx(0.0).scale(1.0).epsilon(1e-3));
        CHECK(law.disturbance_estimate()(0) == doctest::Approx(0.2).epsilon(1e-3));

        //! The set was built for the QP's limits, not d̂'s: set_limits moves the disturbance limit and
        //! refuses a change of the others, changing nothing then.
        auto lim = law.limits();
        lim.disturbance = {.lower = -0.1, .upper = 0.1};
        REQUIRE(law.set_limits(lim));
        CHECK(law.limits().disturbance.upper(0) == 0.1);
        lim.disturbance = {.lower = -0.05, .upper = 0.05};
        lim.input = {.lower = -0.8, .upper = 0.8};
        CHECK_FALSE(law.set_limits(lim));
        CHECK(law.limits().disturbance.upper(0) == 0.1);
        CHECK(law.limits().input.upper(0) == 1.0);
        for (size_t k = 0; k < 50; ++k) {
            static_cast<void>(law.step(r, ColVec<1>{x(0)}));
            x = plant_step(x, law.applied()(0) + 0.2);
        }
        CHECK(law.disturbance_estimate()(0) == 0.1); // held at its limit, short of the load
    }
}

TEST_CASE("more outputs than inputs: the listed one held, an equilibrium, so d̂ stays 0 on an exact model") {
    //! The stacked least squares put the target off the equilibria: d̂ = −0.019 with no
    //! disturbance and y = (0.334, 0.334) against the measured-state MPC's (0.493, 0.493), the
    //! least squares of r = (1, 0) over the equilibria x₁ = x₂ = u. Both outputs held no longer
    //! compiles; the first, listed, is held at r = 1, and the second sits at the target's 1.
    const StateSpace plant{
        .A = {{0.9, 0.0}, {0.0, 0.8}},
        .B = {{0.1}, {0.2}},
        .C = {{1.0, 0.0}, {0.0, 1.0}},
        .G = Matrix<2, 2>::identity(),
        .H = Matrix<2, 2>::identity(),
        .Ts = 0.1,
    };
    design::MPCCost                 w{.Rdu = 0.1};
    const design::KalmanNoise<2, 2> noise{.Q = Matrix<2, 2>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 1e-4};
    const auto                      art = design::mpc<20, 5>(plant, w, noise, design::InputDisturbance{.outputs = {0}, .walk = 1e-4});
    REQUIRE(art.success);
    const auto nominal = design::mpc<20, 5>(StateSpace{.A = plant.A, .B = plant.B, .C = plant.C, .Ts = 0.1}, w, design::TrackedOutputs{{0}});
    REQUIRE(nominal.success);
    OFMPC     law{art};
    MPC       reference{nominal};
    ColVec<2> x{};
    ColVec<2> x_ref{};
    ColVec<1> u{};
    for (size_t k = 0; k < 600; ++k) {
        u = law.step(1.0, x);
        x = ColVec<2>{(0.9 * x(0)) + (0.1 * u(0)), (0.8 * x(1)) + (0.2 * u(0))};
        const auto u_ref = reference.step(1.0, x_ref);
        x_ref = ColVec<2>{(0.9 * x_ref(0)) + (0.1 * u_ref(0)), (0.8 * x_ref(1)) + (0.2 * u_ref(0))};
    }
    CHECK(law.disturbance_estimate()(0) == doctest::Approx(0.0).scale(1.0).epsilon(1e-9));
    CHECK(x(0) == doctest::Approx(1.0).epsilon(1e-6)); // held at r
    CHECK(x(1) == doctest::Approx(1.0).epsilon(1e-6)); // where the steady state puts it
    CHECK(x(0) == doctest::Approx(x_ref(0)).epsilon(1e-6));
    CHECK(x(1) == doctest::Approx(x_ref(1)).epsilon(1e-6));
}

TEST_CASE("back_calculate: a clamp is the applied input, the next move starts from it") {
    design::InputLimits<1> limits{.lower = {-0.3}, .upper = {0.3}};
    const auto             art = offset_free<10, 4>(move_weight(0.05), limits);
    REQUIRE(art.success);
    OFMPC     ctrl{art};
    ColVec<2> x{};
    double    last = 0.0;
    for (int k = 0; k < 80; ++k) {
        const auto   u = ctrl.step(ColVec{5.0}, ColVec<1>{x[0]});
        const double applied = damp::clamp(u[0], -0.3, 0.3);
        ctrl.back_calculate(ColVec<1>{applied});
        CHECK(applied >= -0.3);
        CHECK(applied <= 0.3);
        x = plant_step(x, applied);
        last = applied;
    }
    CHECK(damp::abs(last) == doctest::Approx(0.3));
}

TEST_CASE("ofmpc reads a plant with no noise inputs as noise on every state and reading") {
    constexpr StateSpace bare{.A = double_integrator.A, .B = double_integrator.B, .C = double_integrator.C, .Ts = Ts};
    static_assert(std::is_same_v<decltype(bare), const StateSpace<2, 1, 1>>);
    const auto w = move_weight(0.1);

    const auto by_bare = design::mpc<10, 3>(bare, w, kUnitNoise, design::InputDisturbance{.walk = 1.0});
    const auto by_full = offset_free<10, 3>(w);
    REQUIRE(by_bare.success);
    CHECK((by_bare.observer.M - by_full.observer.M).norm() <= 1e-12 * by_full.observer.M.norm());
    CHECK((by_bare.mpc.H - by_full.mpc.H).norm() <= 1e-12 * by_full.mpc.H.norm());

    //! From the continuous plant, the noise braced at the call.
    constexpr StateSpace plant{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
    const auto           sampled = design::mpc<10, 3>(plant, Ts, w, design::KalmanNoise{.Q = diag(1.0, 1.0), .R = 1.0}, design::InputDisturbance{.walk = 1.0});
    CHECK(sampled.success);
}

namespace {

/// Whether the MPC refuses the design it is built from: OFMPC's of a design without a disturbance model, its solver detail::OFMPCRefused.
template<size_t NX, size_t NU, size_t NY, size_t NP, size_t NC, size_t ND, typename T, typename Solver, size_t NT, size_t NXC, size_t NYC, size_t NID, size_t NH, size_t NDU, typename Est>
constexpr bool refuses(const MPC<NX, NU, NY, NP, NC, ND, T, Solver, NT, NXC, NYC, NID, NH, NDU, Est>* /*law*/) {
    return requires { Solver::ofmpc_refused; };
}

/// Whether `OFMPC law{res}` runs a design of type R: it deduces from another a law that refuses it.
template<typename R>
concept runs_as_ofmpc = requires(const R& res) { OFMPC{res}; } && !refuses(static_cast<decltype(OFMPC{std::declval<const R&>()})*>(nullptr));

/// Whether OFMPC takes the estimator E, spelled out.
template<typename E>
concept ofmpc_takes = requires { typename OFMPC<2, 1, 1, 10, 3, double, design::WarmStartActiveSetSolver<4, 7, double>, 0, E>; };

} // namespace

TEST_CASE("OFMPC is the MPC of an offset-free design, and refuses a design without a disturbance") {
    using OffsetFree = decltype(offset_free<10, 3>(move_weight(0.1)));
    using Filtered = decltype(design::mpc<10, 3>(double_integrator, move_weight(0.1), design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 1.0}, design::TrackedOutputs{}));
    using Measured = decltype(design::mpc<10, 3>(double_integrator, move_weight(0.1), design::TrackedOutputs{}));
    static_assert(runs_as_ofmpc<OffsetFree>);
    static_assert(!runs_as_ofmpc<Filtered>); // a filter that estimates no disturbance runs as MPC
    static_assert(!runs_as_ofmpc<Measured>); // and so does the measured state
    static_assert(std::is_same_v<decltype(OFMPC{std::declval<const OffsetFree&>()}), decltype(MPC{std::declval<const OffsetFree&>()})>);
    static_assert(ofmpc_takes<FixedGainObserver<3, 1, 1, double, 1>>);
    static_assert(!ofmpc_takes<FixedGainObserver<2, 1, 1, double>> && !ofmpc_takes<NoEstimator>);

    //! The same law under either name.
    const auto art = offset_free<10, 3>(move_weight(0.1));
    REQUIRE(art.success);
    OFMPC     offset_free_law{art};
    MPC       law{art};
    ColVec<2> x{};
    for (int k = 0; k < 50; ++k) {
        const ColVec<1> y{x(0)};
        const ColVec<1> u = law.step(ColVec{1.0}, y);
        CHECK(within_ulps(offset_free_law.step(ColVec{1.0}, y)(0), u(0), 64.0, 1.0)); // two inlined copies of the tick: to rounding, which the filter carries
        x = plant_step(x, u(0) + 0.2);
    }
    CHECK(within_ulps(law.disturbance_estimate()(0), offset_free_law.disturbance_estimate()(0), 64.0, 1.0));
}
