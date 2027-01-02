// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_motor_models.cpp
 * @brief The motor models (#472), against machines simulated in the coordinates of their windings (phase_motor.hpp), against the
 *        balance of power, against the induction motor's equivalent circuit, and as the plant of the designs.
 */

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <random>
#include <type_traits>

#include "damp/control.hpp"
#include "damp/motor/dc_motor.hpp"
#include "damp/motor/induction_motor.hpp"
#include "damp/motor/mechanical_load.hpp"
#include "damp/motor/pmsm.hpp"
#include "damp/motor/stepper.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "phase_motor.hpp"

using namespace damp;
using namespace damp::motor;
using test::kPi;

namespace {

constexpr PMSMModel           kSurface{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.2e-3, .lambda = 0.01, .pole_pairs = 4, .J = 1e-4, .B = 1e-4, .load_torque = 0.3};
constexpr PMSMModel           kInterior{.R = 0.02, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.05, .pole_pairs = 4, .J = 5e-3, .B = 1e-3, .load_torque = 20.0};
constexpr PMSMModel           kReluctance{.R = 0.5, .Ld = 10e-3, .Lq = 2e-3, .lambda = 0.0, .pole_pairs = 2, .J = 2e-3, .B = 1e-3, .load_torque = 2.0};
constexpr PMSMModel           kStepperFoc{.R = 0.9, .Ld = 2.5e-3, .Lq = 2.5e-3, .lambda = 0.004, .pole_pairs = 50, .phases = 2, .J = 3e-5, .B = 1e-4, .load_torque = 0.1};
constexpr InductionMotorModel kInduction{.Rs = 0.5, .Rr = 0.4, .Ls = 62e-3, .Lr = 62.5e-3, .Lm = 60e-3, .pole_pairs = 2, .J = 0.02, .B = 1e-3, .load_torque = 10.0};
constexpr DCMotorModel        kDc{.R = 1.0, .L = 0.5e-3, .Kt = 0.05, .J = 2e-5, .B = 1e-5, .load_torque = 0.05};
constexpr SEPEXModel          kSepex{.Ra = 0.02, .La = 0.1e-3, .Rf = 1.0, .Lf = 0.05, .Laf = 0.01, .J = 0.05, .B = 1e-3, .load_torque = 10.0};
constexpr StepperModel        kStepper{.R = 0.9, .L = 2.5e-3, .lambda = 0.004, .J = 3e-5, .B = 1e-4, .load_torque = 0.1};

template<size_t N>
std::array<double, N> to_array(const ColVec<N>& x) {
    std::array<double, N> out{};
    for (size_t i = 0; i < N; ++i) {
        out[i] = x[i];
    }
    return out;
}

template<size_t N>
ColVec<N> to_colvec(const std::array<double, N>& x) {
    ColVec<N> out{};
    for (size_t i = 0; i < N; ++i) {
        out[i] = x[i];
    }
    return out;
}

/// Phase quantities of a dq pair at an electrical angle, by the definition: an axis at θ and one a quarter turn ahead, seen from each winding
template<size_t M>
std::array<double, M> phases_of(double d, double q, double theta) {
    std::array<double, M> out{};
    for (size_t k = 0; k < M; ++k) {
        const double a = theta - test::SynchronousCoils<M>::axis(k);
        out[k] = (d * std::cos(a)) - (q * std::sin(a));
    }
    return out;
}

/// A voltage that leaves nothing at rest: a step with two tones on it
DirectQuadrature<double> stirred(const DirectQuadrature<double>& v, double size, double t) {
    return {.d = v.d + (size * std::sin(700.0 * t)), .q = v.q + (size * (0.5 + std::cos(450.0 * t)))};
}

/// The worst difference of a synchronous model from its machine in phase coordinates, as a share of each state's size, over @p span
template<size_t M>
double against_phases(const PMSMModel<double>& model, double speed, double span) {
    const double                    half = static_cast<double>(M) / 2;
    const double                    leakage = 0.1 * damp::min(model.Ld, model.Lq);
    const test::SynchronousCoils<M> coils{
        .R = model.R,
        .leakage = leakage,
        .even = (((model.Ld + model.Lq) / 2) - leakage) / half,
        .second = (model.Ld - model.Lq) / 2 / half,
        .flux = model.lambda
    };
    REQUIRE(coils.Ld() == doctest::Approx(model.Ld));
    REQUIRE(coils.Lq() == doctest::Approx(model.Lq));
    const test::PhaseMotor<M, test::SynchronousCoils<M>> machine{.coils = coils, .pole_pairs = static_cast<double>(model.pole_pairs), .J = model.J, .B = model.B, .load = model.load_torque};

    const auto   op = model.rest_point(speed);
    const auto   v0 = DirectQuadrature<double>{op.u[0], op.u[1]};
    const double size = 0.3 * v0.abs();
    const double angle0 = 0.1; // [rad] of the shaft
    const auto   voltage = [&](double t) { return stirred(v0, size, t); };

    auto         x = to_array(op.x);
    auto         y = machine.with_currents(phases_of<M>(op.x[0], op.x[1], angle0 * model.pole_pairs), angle0, 2 * kPi * speed);
    const double h = 2e-6;
    double       worst = 0;
    const double i_size = std::hypot(op.x[0], op.x[1]);
    for (int k = 0; k < static_cast<int>(span / h); ++k) {
        const double t = k * h;
        x = test::rk4([&](double s, const std::array<double, 3>& z) { return to_array(model(to_colvec(z), ColVec{voltage(s).d, voltage(s).q})); }, t, x, h);
        y = test::rk4([&](double s, const typename decltype(machine)::State& z) { return machine.derivative(z, phases_of<M>(voltage(s).d, voltage(s).q, z[M] * model.pole_pairs)); }, t, y, h);
        const auto i = machine.currents(y);
        const auto expected = phases_of<M>(x[0], x[1], y[M] * model.pole_pairs);
        for (size_t p = 0; p < M; ++p) {
            worst = damp::max(worst, std::abs(i[p] - expected[p]) / i_size);
        }
        worst = damp::max(worst, std::abs((y[M + 1] / (2 * kPi)) - x[2]) / speed);
    }
    CHECK(std::abs(x[2] - speed) > 0.02 * speed); // the speed moved
    return worst;
}

/// Power in, copper loss, stored energy, and power out of a model along a run; the three that it integrates sum to 0
struct Balance {
    double in{};
    double copper{};
    double shaft{};
    double stored{}; ///< what the magnetic energy grew by

    [[nodiscard]] double error() const { return std::abs(in - copper - shaft - stored) / (std::abs(in) + std::abs(copper) + std::abs(shaft)); }
};

/// Integrates a model for @p span with the input u(t) and sums its powers, power(x, u) → {in, copper}, and the shaft's from the speed's own derivative
template<typename Model, size_t NX, typename Input, typename Power, typename Energy>
Balance balance_of(const Model& model, const ColVec<NX>& x0, size_t i_speed, const Input& input, const Power& power, const Energy& energy, double span, double h) {
    std::array<double, NX + 3> x{};
    for (size_t i = 0; i < NX; ++i) {
        x[i] = x0[i];
    }
    const auto states = [](const std::array<double, NX + 3>& z) {
        ColVec<NX> out{};
        for (size_t i = 0; i < NX; ++i) {
            out[i] = z[i];
        }
        return out;
    };
    const auto f = [&](double t, const std::array<double, NX + 3>& z) {
        std::array<double, NX + 3> dz{};
        const ColVec<NX>           s = states(z);
        const auto                 u = input(t);
        const ColVec<NX>           ds = model(s, u);
        for (size_t i = 0; i < NX; ++i) {
            dz[i] = ds[i];
        }
        const double omega = 2 * kPi * s[i_speed];
        const auto   p = power(s, u);
        dz[NX] = p[0];
        dz[NX + 1] = p[1];
        dz[NX + 2] = omega * ((model.J * 2 * kPi * ds[i_speed]) + (model.B * omega) + model.load_torque); // into the inertia, the friction, and the load
        return dz;
    };
    for (int k = 0; k < static_cast<int>(span / h); ++k) {
        x = test::rk4(f, k * h, x, h);
    }
    return {.in = x[NX], .copper = x[NX + 1], .shaft = x[NX + 2], .stored = energy(states(x)) - energy(x0)};
}

/// Sum of v·i and of R·i² over the windings themselves
template<size_t M>
std::array<double, 2> winding_powers(const DirectQuadrature<double>& v, const DirectQuadrature<double>& i, double R) {
    const auto            vp = phases_of<M>(v.d, v.q, 0.7);
    const auto            ip = phases_of<M>(i.d, i.q, 0.7);
    std::array<double, 2> out{};
    for (size_t k = 0; k < M; ++k) {
        out[0] += vp[k] * ip[k];
        out[1] += R * ip[k] * ip[k];
    }
    return out;
}

/// An LQR and an MPC of @p Case, designed at compile time on its model about its point, and their float laws back at that point from 5 % below it
template<typename Case>
void regulates() {
    constexpr auto   op = Case::op;
    constexpr size_t NX = op.states;
    constexpr size_t NU = op.inputs;
    constexpr auto   plant = design::linearize(Case::model, op); // y = x
    static_assert(plant.success && plant.at_rest());
    const auto holds = [&](const char* name, auto tick) {
        INFO("law: ", name);
        auto x = to_array(ColVec<NX>{op.x * 0.95});
        for (int k = 0; k < static_cast<int>(Case::span / Case::Ts); ++k) {
            const ColVec<NU> u = damp::as<double>(ColVec<NU, float>{tick(damp::as<float>(to_colvec(x)))});
            for (int j = 0; j < 10; ++j) {
                x = test::rk4([&](double /*t*/, const std::array<double, NX>& z) { return to_array(Case::model(to_colvec(z), u)); }, 0.0, x, Case::Ts / 10);
            }
        }
        for (size_t i = 0; i < NX; ++i) {
            CHECK(x[i] == doctest::Approx(op.x[i]).epsilon(5e-3).scale(0.01));
        }
    };
    constexpr auto lqr = design::state_feedback(plant, Case::Ts, Case::cost);
    static_assert(lqr.success);
    LQR lqr_law{damp::as<float>(lqr)};
    holds("LQR", [&](const ColVec<NX, float>& x) { return lqr_law.step(x); });

    constexpr auto mpc = design::mpc<10, 2>(plant, Case::Ts, Case::plan);
    static_assert(mpc.success);
    MPC mpc_law{damp::as<float>(mpc)};
    holds("MPC", [&](const ColVec<NX, float>& x) { return mpc_law.step(x); });
}

struct SurfaceCase {
    static constexpr auto   model = kSurface;
    static constexpr auto   op = kSurface.rest_point(30.0);
    static constexpr double Ts = 5e-5;
    static constexpr double span = 0.3;
    static constexpr auto   cost = design::BrysonWeights{.x_max = {10.0, 10.0, 1.0}, .u_max = {5.0, 5.0}};
    static constexpr auto   plan = design::BrysonWeights{.y_max = {10.0, 10.0, 1.0}, .u_max = {5.0, 5.0}}; // y = x
};
struct InteriorCase { // in field weakening
    static constexpr auto   model = kInterior;
    static constexpr auto   op = kInterior.rest_point(20.0, {.v_max = 20.0, .i_max = 200.0});
    static constexpr double Ts = 1e-4;
    static constexpr double span = 1.0;
    static constexpr auto   cost = design::BrysonWeights{.x_max = {50.0, 50.0, 1.0}, .u_max = {10.0, 10.0}};
    static constexpr auto   plan = design::BrysonWeights{.y_max = {50.0, 50.0, 1.0}, .u_max = {10.0, 10.0}}; // y = x
};
struct InductionCase {
    static constexpr auto   model = kInduction;
    static constexpr auto   op = kInduction.rest_point(20.0, 0.5);
    static constexpr double Ts = 1e-4;
    static constexpr double span = 1.0;
    static constexpr auto   cost = design::BrysonWeights{.x_max = {5.0, 5.0, 0.05, 1.0}, .u_max = {50.0, 50.0}};
    static constexpr auto   plan = design::BrysonWeights{.y_max = {5.0, 5.0, 0.05, 1.0}, .u_max = {50.0, 50.0}}; // y = x
};
struct DcCase {
    static constexpr auto   model = kDc;
    static constexpr auto   op = kDc.rest_point(20.0);
    static constexpr double Ts = 1e-4;
    static constexpr double span = 0.3;
    static constexpr auto   cost = design::BrysonWeights{.x_max = {1.0, 1.0}, .u_max = {5.0}};
    static constexpr auto   plan = design::BrysonWeights{.y_max = {1.0, 1.0}, .u_max = {5.0}}; // y = x
};
struct SepexCase {
    static constexpr auto   model = kSepex;
    static constexpr auto   op = kSepex.rest_point(20.0, 15.0);
    static constexpr double Ts = 1e-3;
    static constexpr double span = 3.0;
    static constexpr auto   cost = design::BrysonWeights{.x_max = {20.0, 1.0, 1.0}, .u_max = {5.0, 5.0}};
    static constexpr auto   plan = design::BrysonWeights{.y_max = {20.0, 1.0, 1.0}, .u_max = {5.0, 5.0}}; // y = x
};
struct StepperCase {
    static constexpr auto   model = kStepper;
    static constexpr auto   op = kStepper.rest_point(0.002, 2.0);
    static constexpr double Ts = 1e-4;
    static constexpr double span = 0.5;
    static constexpr auto   cost = design::BrysonWeights{.x_max = {1.0, 1.0, 0.0005, 0.5}, .u_max = {5.0, 5.0}};
    static constexpr auto   plan = design::BrysonWeights{.y_max = {1.0, 1.0, 0.0005, 0.5}, .u_max = {5.0, 5.0}}; // y = x
};

// How the estimate of a disturbance, on a filter with all its other states right, stands to the truth
struct Noise {
    double q{};    // density of each speed's own noise
    double walk{}; // density of the disturbance's walk
    double R{};    // variance of each reading
};
struct DisturbanceError {
    double spread{};
    double mean{};
    double lag{};     // the area between a step and its estimate, over the step [s]
    double settled{}; // what the estimate of a step ends at, over the step
};
template<size_t NX, size_t NY, typename Filter>
DisturbanceError disturbance_error(const StateSpace<NX, 1, NY>& sys, const Matrix<NX, 1>& at, const Filter& filter, const Noise& noise, double Ts) {
    constexpr int kSteps = 5; // of the truth in a period
    const double  h = Ts / kSteps;
    const auto    moved = [&](const ColVec<NX>& x, double d) {
        const auto f = [&](const ColVec<NX>& z) { return ColVec<NX>{(sys.A * z) + (at * d)}; };
        const auto k1 = f(x);
        const auto k2 = f(ColVec<NX>{x + (k1 * (h / 2))});
        const auto k3 = f(ColVec<NX>{x + (k2 * (h / 2))});
        const auto k4 = f(ColVec<NX>{x + (k3 * h)});
        return ColVec<NX>{x + ((k1 + (k2 * 2.0) + (k3 * 2.0) + k4) * (h / 6))};
    };
    DisturbanceError                 out{};
    std::mt19937_64                  random{1};
    std::normal_distribution<double> normal{};
    ColVec<NX>                       x{};
    double                           d = 0;
    auto                             noisy = filter;
    constexpr int                    kTicks = 300000;
    constexpr int                    kFrom = 5000;
    for (int k = 0; k < kTicks; ++k) {
        for (int j = 0; j < kSteps; ++j) {
            x = moved(x, d);
            d += std::sqrt(noise.walk * h) * normal(random);
            for (size_t r = 1; r < NX; r += 2) {
                x[r] += std::sqrt(noise.q * h) * normal(random);
            }
        }
        ColVec<NY> y = sys.C * x;
        for (size_t r = 0; r < NY; ++r) {
            y[r] += std::sqrt(noise.R) * normal(random);
        }
        noisy.predict(ColVec{0.0});
        noisy.update(y);
        const double e = (k < kFrom) ? 0.0 : noisy.disturbance_estimate() - d;
        out.spread += e * e / (kTicks - kFrom);
        out.mean += e / (kTicks - kFrom);
    }
    out.spread = std::sqrt(out.spread);
    x = {};
    auto quiet = filter;
    for (int k = 0; k < 10000; ++k) {
        for (int j = 0; j < kSteps; ++j) {
            x = moved(x, 0.1);
        }
        quiet.predict(ColVec{0.0});
        quiet.update(ColVec<NY>{sys.C * x});
        out.settled = quiet.disturbance_estimate() / 0.1;
        out.lag += (1 - out.settled) * Ts;
    }
    return out;
}

} // namespace

TEST_SUITE("Motor models") {

    TEST_CASE("a synchronous model is its machine in phase coordinates, for two and three phases, with and without saliency") {
        CHECK(against_phases<3>(kSurface, 30.0, 0.02) < 1e-6);
        CHECK(against_phases<3>(kInterior, 20.0, 0.04) < 1e-6);
        CHECK(against_phases<3>(kReluctance, 15.0, 0.05) < 1e-6);
        CHECK(against_phases<2>(kStepperFoc, 4.0, 0.03) < 1e-6);
        auto salient = kStepperFoc;
        salient.Lq = 4e-3;
        CHECK(against_phases<2>(salient, 4.0, 0.03) < 1e-6);
    }

    TEST_CASE("the same phase currents through damp's transforms give the model's currents, and the factor 3/2 its power and torque") {
        const auto   i = DirectQuadrature<double>{-20.0, 50.0};
        const auto   v = kInterior.voltage(i, 20.0);
        const double theta = 1.1;
        const auto   i_abc = phases_of<3>(i.d, i.q, theta);
        const auto   v_abc = phases_of<3>(v.d, v.q, theta);
        const auto   back = clarke_park_transform(ColVec{i_abc[0], i_abc[1], i_abc[2]}, theta);
        CHECK(back.d == doctest::Approx(i.d));
        CHECK(back.q == doctest::Approx(i.q));
        const double watts = (v_abc[0] * i_abc[0]) + (v_abc[1] * i_abc[1]) + (v_abc[2] * i_abc[2]);
        CHECK(kInterior.power(v, i) == doctest::Approx(watts));
        CHECK(instantaneous_power(v, i).p == doctest::Approx(watts));
        CHECK(kInterior.copper_loss(i) == doctest::Approx(kInterior.R * ((i_abc[0] * i_abc[0]) + (i_abc[1] * i_abc[1]) + (i_abc[2] * i_abc[2]))));
        // At rest what goes in is the copper's and the shaft's
        CHECK(kInterior.torque(i) * 2 * kPi * 20.0 == doctest::Approx(watts - kInterior.copper_loss(i)));
        // A two-phase machine's windings are α and β: no factor
        const auto v2 = kStepperFoc.voltage({0.0, 2.0}, 3.0);
        const auto p2 = winding_powers<2>(v2, {0.0, 2.0}, kStepperFoc.R);
        CHECK(kStepperFoc.power(v2, {0.0, 2.0}) == doctest::Approx(p2[0]));
        CHECK(kStepperFoc.torque_constant() == doctest::Approx(50 * 0.004));
    }

    TEST_CASE("an induction model is its six windings, the rotor's shorted, seen from the rotor's flux") {
        const auto&                                     m = kInduction;
        const test::InductionCoils                      coils{.Rs = m.Rs, .Rr = m.Rr, .leakage_s = m.Ls - m.Lm, .leakage_r = m.Lr - m.Lm, .mutual = m.Lm / 1.5};
        const test::PhaseMotor<6, test::InductionCoils> machine{.coils = coils, .pole_pairs = 2.0, .J = m.J, .B = m.B, .load = m.load_torque};
        const auto                                      op = m.rest_point(20.0, 0.5);
        const auto                                      v0 = DirectQuadrature<double>{op.u[0], op.u[1]};
        const auto                                      voltage = [&](double t) { return stirred(v0, 0.4 * v0.abs(), t); };

        // At t = 0 the flux, the rotor's winding a, and the stator's are in line; the rotor's currents make up the flux
        const auto i_s = phases_of<3>(op.x[0], op.x[1], 0.0);
        const auto i_r = phases_of<3>((op.x[2] - (m.Lm * op.x[0])) / m.Lr, -m.Lm * op.x[1] / m.Lr, 0.0);
        auto       y = machine.with_currents({i_s[0], i_s[1], i_s[2], i_r[0], i_r[1], i_r[2]}, 0.0, 2 * kPi * 20.0);
        // The model, with the angle of its frame beside it
        std::array<double, 5> x{op.x[0], op.x[1], op.x[2], op.x[3], 0.0};
        const auto            frame = [&](double s, const std::array<double, 5>& z) {
            const auto   dx = m(ColVec{z[0], z[1], z[2], z[3]}, ColVec{voltage(s).d, voltage(s).q});
            const double turn = 2 * kPi * ((2.0 * z[3]) + m.slip_frequency(z[2], z[1]));
            return std::array<double, 5>{dx[0], dx[1], dx[2], dx[3], turn};
        };
        const double h = 1e-5;
        double       worst = 0;
        double       flux_low = 1e9;
        double       flux_high = 0;
        for (int k = 0; k < 30000; ++k) { // 0.3 s, two of the rotor's time constants
            const double t = k * h;
            // Both machines get one voltage over a step, at the frame's angles of the model's own stages
            const auto x0 = x;
            x = test::rk4(frame, t, x, h);
            const auto angle = [&](double s) { // within the step, to the fourth order
                const double r = (s - t) / h;
                const double d0 = frame(t, x0)[4] * h;
                const double d1 = frame(t + h, x)[4] * h;
                const double dx = x[4] - x0[4];
                return x0[4] + (r * d0) + (r * r * ((3 * dx) - (2 * d0) - d1)) + (r * r * r * (d0 + d1 - (2 * dx)));
            };
            y = test::rk4([&](double s, const std::array<double, 8>& z) {
                const auto v = phases_of<3>(voltage(s).d, voltage(s).q, angle(s));
                return machine.derivative(z, {v[0], v[1], v[2], 0.0, 0.0, 0.0});
            }, t, y, h);
            const auto i = machine.currents(y);
            const auto expected = phases_of<3>(x[0], x[1], x[4]);
            for (size_t p = 0; p < 3; ++p) {
                worst = damp::max(worst, std::abs(i[p] - expected[p]) / std::hypot(op.x[0], op.x[1]));
            }
            worst = damp::max(worst, std::abs((y[7] / (2 * kPi)) - x[3]) / 20.0);
            flux_low = damp::min(flux_low, x[2]);
            flux_high = damp::max(flux_high, x[2]);
        }
        CAPTURE(worst);
        CHECK(worst < 1e-5);
        CHECK(flux_high > 1.1 * flux_low); // the flux moved
    }

    TEST_CASE("the stepper's windings are a two-phase machine's, seen from the stator") {
        // The PMSM model of the same machine, its current and its voltage turned into the windings
        const auto            op = kStepperFoc.rest_point(4.0);
        std::array<double, 4> x{}; // the stepper's, with the shaft at 0.003 turns
        const double          position0 = 0.003;
        const auto            i0 = phases_of<2>(op.x[0], op.x[1], 2 * kPi * 50 * position0);
        x = {i0[0], i0[1], position0, 4.0};
        auto         z = to_array(op.x);
        const double h = 1e-6;
        for (int k = 0; k < 20000; ++k) {
            const double t = k * h;
            const auto   v = [&](double s) { return stirred({op.u[0], op.u[1]}, 2.0, s); };
            x = test::rk4([&](double s, const std::array<double, 4>& q) {
                const auto ab = phases_of<2>(v(s).d, v(s).q, 2 * kPi * 50 * q[2]);
                return to_array(kStepper(to_colvec(q), ColVec{ab[0], ab[1]}));
            }, t, x, h);
            z = test::rk4([&](double s, const std::array<double, 3>& q) { return to_array(kStepperFoc(to_colvec(q), ColVec{v(s).d, v(s).q})); }, t, z, h);
        }
        const auto i = phases_of<2>(z[0], z[1], 2 * kPi * 50 * x[2]);
        CHECK(x[0] == doctest::Approx(i[0]).epsilon(1e-6));
        CHECK(x[1] == doctest::Approx(i[1]).epsilon(1e-6));
        CHECK(x[3] == doctest::Approx(z[2]).epsilon(1e-6));
    }

    TEST_CASE("power in is the copper's loss, what the fields store, and the shaft's, along a transient") {
        // The voltages and the currents as the windings have them, and the shaft's power from the speed's own derivative
        const auto synchronous = [](const PMSMModel<double>& m, double speed, auto phases) {
            constexpr size_t M = decltype(phases)::value;
            const auto       op = m.rest_point(speed);
            const auto       v0 = DirectQuadrature<double>{op.u[0], op.u[1]};
            const auto       b = balance_of(
                m, op.x, 2,
                [&](double t) { const auto v = stirred(v0, 0.4 * v0.abs(), t); return ColVec{v.d, v.q}; },
                [&](const ColVec<3>& x, const ColVec<2>& u) { return winding_powers<M>({u[0], u[1]}, {x[0], x[1]}, m.R); },
                [&](const ColVec<3>& x) { return static_cast<double>(M) / 4 * ((m.Ld * x[0] * x[0]) + (m.Lq * x[1] * x[1])); }, 0.02, 2e-6
            );
            CHECK(std::abs(b.stored) > 1e-4 * b.in);
            return b.error();
        };
        CHECK(synchronous(kSurface, 30.0, std::integral_constant<size_t, 3>{}) < 1e-9);
        CHECK(synchronous(kInterior, 20.0, std::integral_constant<size_t, 3>{}) < 1e-9);
        CHECK(synchronous(kReluctance, 15.0, std::integral_constant<size_t, 3>{}) < 1e-9);
        CHECK(synchronous(kStepperFoc, 4.0, std::integral_constant<size_t, 2>{}) < 1e-9);

        SUBCASE("induction motor, with the rotor's loss") {
            const auto& m = kInduction;
            const auto  op = m.rest_point(20.0, 0.5);
            const auto  rotor = [](const ColVec<4>& x) { return DirectQuadrature<double>{(x[2] - (m.Lm * x[0])) / m.Lr, -m.Lm * x[1] / m.Lr}; };
            const auto  b = balance_of(
                m, op.x, 3, [&](double t) { const auto v = stirred({op.u[0], op.u[1]}, 40.0, t); return ColVec{v.d, v.q}; },
                [&](const ColVec<4>& x, const ColVec<2>& u) {
                const auto s = winding_powers<3>({u[0], u[1]}, {x[0], x[1]}, m.Rs);
                return std::array<double, 2>{s[0], s[1] + winding_powers<3>({}, rotor(x), m.Rr)[1]};
            },
                [&](const ColVec<4>& x) {
                const auto r = rotor(x);
                return 0.75 * ((m.Ls * ((x[0] * x[0]) + (x[1] * x[1]))) + (2 * m.Lm * ((x[0] * r.d) + (x[1] * r.q))) + (m.Lr * ((r.d * r.d) + (r.q * r.q))));
            }, 0.2, 1e-5
            );
            CHECK(b.error() < 1e-8);
            CHECK(std::abs(b.stored) > 1e-4 * b.in);
        }
        SUBCASE("DC motors and the stepper") {
            const auto dc = balance_of(
                kDc, kDc.rest_point(20.0).x, 1, [](double t) { return ColVec{12.0 * std::cos(300.0 * t)}; },
                [](const ColVec<2>& x, const ColVec<1>& u) { return std::array<double, 2>{u[0] * x[0], kDc.R * x[0] * x[0]}; },
                [](const ColVec<2>& x) { return 0.5 * kDc.L * x[0] * x[0]; }, 0.02, 2e-6
            );
            CHECK(dc.error() < 1e-9);
            const auto sepex = balance_of(
                kSepex, kSepex.rest_point(20.0, 15.0).x, 2, [](double t) { return ColVec{24.0 + (5.0 * std::cos(300.0 * t)), 15.0 * std::cos(30.0 * t)}; },
                [](const ColVec<3>& x, const ColVec<2>& u) { return std::array<double, 2>{(u[0] * x[0]) + (u[1] * x[1]), (kSepex.Ra * x[0] * x[0]) + (kSepex.Rf * x[1] * x[1])}; },
                [](const ColVec<3>& x) { return 0.5 * ((kSepex.La * x[0] * x[0]) + (kSepex.Lf * x[1] * x[1])); }, 0.1, 1e-5
            );
            CHECK(sepex.error() < 1e-9);
            const auto stepper = balance_of(
                kStepper, kStepper.rest_point(0.01, 2.0).x, 3, [](double t) { return ColVec{2.0 * std::cos(400.0 * t), 2.0 * std::sin(400.0 * t)}; },
                [](const ColVec<4>& x, const ColVec<2>& u) { return std::array<double, 2>{(u[0] * x[0]) + (u[1] * x[1]), kStepper.R * ((x[0] * x[0]) + (x[1] * x[1]))}; },
                [](const ColVec<4>& x) { return 0.5 * kStepper.L * ((x[0] * x[0]) + (x[1] * x[1])); }, 0.05, 2e-6
            );
            CHECK(stepper.error() < 1e-8);
        }
    }

    TEST_CASE("the induction motor's torque over the slip is its equivalent circuit's") {
        // A phase of the T circuit at the frequency f and the slip s, peak phasors: R_s + jωL_ls, then jωL_m beside R_r/s + jωL_lr
        using C = std::complex<double>;
        const auto&      m = kInduction;
        constexpr double f = 50.0;
        constexpr double v = 300.0; // [V] the phase's peak
        const double     w = 2 * kPi * f;
        const auto       circuit = [&](double s) {
            const C      rotor{m.Rr / s, w * (m.Lr - m.Lm)};
            const C      magnet{0.0, w * m.Lm};
            const C      z = C{m.Rs, w * (m.Ls - m.Lm)} + (rotor * magnet / (rotor + magnet));
            const C      i = v / z;
            const C      i_r = i * magnet / (rotor + magnet);
            const double gap_power = 1.5 * std::norm(i_r) * m.Rr / s;
            return std::array<double, 2>{gap_power / (w / m.pole_pairs), std::abs(i)};
        };
        double most = 0;
        for (const double s : {-0.3, -0.05, -0.01, 0.005, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0}) {
            // The model in steady state at this slip: i_q/i_d = T_r·s·ω, scaled until the voltage is v
            const double speed = f * (1 - s) / m.pole_pairs;
            const double ratio = m.rotor_time_constant() * s * w;
            const auto   unit = DirectQuadrature<double>{1.0, ratio};
            const auto   i = unit * (v / m.voltage(unit, speed).abs());
            const auto   want = circuit(s);
            CAPTURE(s);
            CHECK(m.slip_frequency(m.Lm * i.d, i.q) == doctest::Approx(s * f));
            CHECK(m.torque(m.Lm * i.d, i.q) == doctest::Approx(want[0]).epsilon(1e-9));
            CHECK(i.abs() == doctest::Approx(want[1]).epsilon(1e-9));
            CHECK(m.power(m.voltage(i, speed), i) - m.copper_loss(i) == doctest::Approx(want[0] * 2 * kPi * speed).epsilon(1e-9)); // the shaft's
            most = damp::max(most, want[0]);
            // And it is where the dynamic model rests, with that load on the shaft
            auto loaded = m;
            loaded.load_torque = want[0] - (m.B * 2 * kPi * speed);
            const auto op = loaded.rest_point(speed, m.Lm * i.d);
            CHECK(op.x[1] == doctest::Approx(i.q));
            CHECK(design::linearize(loaded, op).at_rest());
        }
        // The pull-out torque of the textbook: the rotor's branch matched to the stator's Thevenin impedance
        const C      magnet{0.0, w * m.Lm};
        const C      stator{m.Rs, w * (m.Ls - m.Lm)};
        const double v_th = std::abs(v * magnet / (stator + magnet));
        const C      z_th = stator * magnet / (stator + magnet);
        const double pull_out = 0.75 * v_th * v_th / ((w / m.pole_pairs) * (z_th.real() + std::hypot(z_th.real(), z_th.imag() + (w * (m.Lr - m.Lm)))));
        CHECK(most <= pull_out);
        CHECK(most > 0.95 * pull_out);
    }

    TEST_CASE("the current loops of an induction motor see its transient impedance") {
        // The step of a voltage on a locked rotor without flux: L = σ·L_s first, and then R_σ while the flux has not moved
        const auto&  m = kInduction;
        const double tau = m.transient_inductance() / m.transient_resistance();
        REQUIRE(tau < 0.05 * m.rotor_time_constant());
        auto blocked = m;
        blocked.J = 1e6;
        blocked.load_torque = 0.0;
        std::array<double, 4> x{0.0, 0.0, 1e-9, 0.0};
        const double          h = tau / 1000;
        for (int k = 0; k < 1000; ++k) {
            x = test::rk4([&](double /*t*/, const std::array<double, 4>& z) { return to_array(blocked(to_colvec(z), ColVec{10.0, 0.0})); }, 0.0, x, h);
        }
        CHECK(x[0] == doctest::Approx(10.0 / m.transient_resistance() * (1 - std::exp(-1.0))).epsilon(0.02));
    }

    TEST_CASE("each rest point is at rest, in double and float, and a load past the limits has none") {
        const auto rests = [](const auto& model, const auto&... at) {
            CHECK(design::linearize(model, model.rest_point(at...)).at_rest());
            const auto modelf = damp::as<float>(model);
            CHECK(design::linearize(modelf, modelf.rest_point(static_cast<float>(at)...)).at_rest());
        };
        for (const double speed : {-25.0, 0.0, 40.0}) {
            CAPTURE(speed);
            rests(kSurface, speed);
            rests(kInterior, speed);
            rests(kReluctance, speed);
            rests(kInduction, speed, 0.5);
            rests(kDc, speed);
            rests(kSepex, speed, 15.0);
            rests(kStepper, speed / 100.0, 2.0);
        }
        // In field weakening: at twice the speed that 20 V give the MTPA current
        const double fast = 2 * kInterior.base_speed(kInterior.mtpa(20.0), 20.0);
        const auto   weakened = kInterior.rest_point(fast, {.v_max = 20.0, .i_max = 200.0});
        CHECK(weakened.u.norm() == doctest::Approx(20.0).epsilon(1e-4));
        CHECK(design::linearize(kInterior, weakened).at_rest());
        const auto overloaded = design::linearize(kInterior, kInterior.rest_point(20.0, {.i_max = 20.0}));
        CHECK_FALSE(overloaded.at_rest());
        auto lost = kStepper;
        lost.load_torque = 1.0;
        CHECK_FALSE(design::linearize(lost, lost.rest_point(0.0, 2.0)).at_rest());
    }

    TEST_CASE("the stepper's torque repeats after 1/p of a turn, peaks at the holding torque, and holds the shaft where the current points") {
        auto free = kStepper;
        free.load_torque = 0.0;
        const auto   i = ColVec{2.0 * std::cos(0.8), 2.0 * std::sin(0.8)};
        const double held = 0.8 / (2 * kPi * 50);
        double       most = 0;
        for (int k = 0; k < 2000; ++k) {
            const double position = k / 2000.0 / 50.0;
            const double torque = free.torque(i, position);
            most = damp::max(most, torque);
            CHECK(torque == doctest::Approx(free.torque(i, position + (7.0 / 50.0))).scale(0.1));
            CHECK(torque == doctest::Approx(-free.holding_torque(2.0) * std::sin(2 * kPi * 50 * (position - held))).scale(0.1));
        }
        CHECK(most == doctest::Approx(free.holding_torque(2.0)).epsilon(1e-5));
        CHECK(free.torque(i, held) == doctest::Approx(0.0).scale(1e-3));
        CHECK(free.torque(i, held - 0.001) > 0.0); // and pulls back to it
        CHECK(free.torque(i, held + 0.001) < 0.0);
        // A datasheet: 0.4 N·m with 1.5 A in both windings
        StepperModel sheet{.lambda = flux_from_holding_torque(0.4, 1.5)};
        CHECK(sheet.torque(ColVec{1.5, 1.5}, -1.0 / 8 / 50) == doctest::Approx(0.4));
    }

    TEST_CASE("a stepper swings about its position at the resonance the page gives") {
        auto free = kStepper;
        free.load_torque = 0.0;
        free.B = 0.0;
        free.L = 1e-7; // a current source: the swing induces nothing
        free.R = 50.0;
        const double f = std::sqrt(50 * free.holding_torque(2.0) / free.J) / (2 * kPi);
        const auto   lin = design::linearize(free, free.rest_point(0.0, 2.0));
        const auto   poles = mat::eigenvalues(lin.to_state_space().A);
        REQUIRE(poles.success);
        bool found = false;
        for (size_t k = 0; k < 4; ++k) {
            found = found || std::abs((poles.values[k].imag() / (2 * kPi)) - f) < 0.01 * f;
        }
        CHECK(found);
        // On the nonlinear model, the time between two crossings of the position
        const auto            u = free.rest_point(0.0, 2.0).u;
        std::array<double, 4> x{2.0, 0.0, 1e-4, 0.0};
        double                first = 0;
        double                last = 0;
        int                   crossings = 0;
        const double          h = 2e-9 * 200;
        for (int k = 0; k < 100000; ++k) {
            const double before = x[2];
            // The current is in step with the voltage within 2 ns: take it as it is
            x = test::rk4([&](double /*t*/, std::array<double, 4> z) {
                z[0] = u[0] / free.R;
                z[1] = u[1] / free.R;
                const auto dz = free(to_colvec(z), u);
                return std::array<double, 4>{0.0, 0.0, dz[2], dz[3]};
            }, 0.0, x, h);
            if (before > 0.0 && x[2] <= 0.0) {
                (crossings++ == 0 ? first : last) = k * h;
            }
        }
        REQUIRE(crossings > 3);
        CHECK((crossings - 1) / (last - first) == doctest::Approx(f).epsilon(2e-3));
    }

    TEST_CASE("the loads: a torque turns them as their inertias say, in turns, and the two masses ring at the textbook's frequencies") {
        constexpr RigidLoad   rigid{.J = 2e-4};
        constexpr TwoMassLoad two{.J_motor = 1e-4, .J_load = 3e-4, .stiffness = 50.0};
        // 0.1 N·m for 0.05 s on 2e-4 kg·m²: 25 rad/s, and 0.625 rad
        const auto sampled = discretize(rigid.to_state_space(), 0.05, DiscretizationMethod::ZOH);
        REQUIRE(sampled.success);
        CHECK(sampled.sys.B(1, 0) * 0.1 == doctest::Approx(25.0 / (2 * kPi)));
        CHECK(sampled.sys.B(0, 0) * 0.1 == doctest::Approx(0.625 / (2 * kPi)));

        const auto sys = two.to_state_space();
        const auto poles = mat::eigenvalues(sys.A);
        REQUIRE(poles.success);
        double ring = 0;
        for (size_t k = 0; k < 4; ++k) {
            ring = damp::max(ring, poles.values[k].imag());
        }
        CHECK(ring == doctest::Approx(std::sqrt(50.0 * ((1 / 1e-4) + (1 / 3e-4)))));
        auto       motor_speed = StateSpace{.A = sys.A, .B = sys.B, .C = Matrix{{0.0, 1.0, 0.0, 0.0}}};
        const auto zeros = transmission_zeros(motor_speed);
        REQUIRE(zeros.success);
        double quiet = 0;
        for (size_t k = 0; k < zeros.n_zeros; ++k) {
            quiet = damp::max(quiet, zeros.zeros[k].imag());
        }
        CHECK(quiet == doctest::Approx(std::sqrt(50.0 / 3e-4)));
        // The shaft's torque is inside: the whole turns as the two inertias together
        const ColVec<4> x{0.01, 2.0, 0.004, -1.0};
        const ColVec<4> dx = (sys.A * x) + (sys.B * ColVec{0.1});
        CHECK(2 * kPi * ((1e-4 * dx[1]) + (3e-4 * dx[3])) == doctest::Approx(0.1));
        // And the energy in it is the spring's and the inertias'
        const double w1 = 2 * kPi * x[1];
        const double w2 = 2 * kPi * x[3];
        const double stored = (1e-4 * w1 * 2 * kPi * dx[1]) + (3e-4 * w2 * 2 * kPi * dx[3]) + (50.0 * 2 * kPi * (x[0] - x[2]) * (w1 - w2));
        CHECK(stored == doctest::Approx(0.1 * w1));
        static_assert(rigid.as<float>().to_state_space().A(0, 1) == 1.0F);
        static_assert(two.as<float>().to_state_space().C(1, 2) == 1.0F);
    }

    TEST_CASE("the load torque's estimate on the rigid load spreads and lags as its noise densities promise") {
        static constexpr double    kTs = 1e-4;
        static constexpr RigidLoad kLoad{.J = 2e-4, .B = 1e-4};
        static constexpr double    kWalk = 0.1;
        static constexpr double    kR = 1e-9;
        const auto                 sys = kLoad.to_state_space();
        for (const double q : {1e-2, 1e2}) { // the torque's noise small and large beside the load's walk
            const auto design = design::kalman(sys, kTs, design::KalmanNoise{.Q = diag(0.0, q), .R = kR}, design::InputDisturbance{.walk = kWalk});
            REQUIRE(design.success);
            const auto measured = disturbance_error(sys, sys.B, KalmanFilter{design}, {.q = q, .walk = kWalk, .R = kR}, kTs);
            // The covariance is the one before a reading, which has one period's walk more
            CHECK(measured.spread == doctest::Approx(std::sqrt(KalmanFilter{design}.covariance()(2, 2) - (kWalk * kTs))).epsilon(0.05));
            CHECK(std::abs(measured.mean) < 0.1 * measured.spread);
            // In continuous time the poles are the roots of s^3 + a2 s^2 + a1 s + a0 with a(s) a(-s) = -s^6 - (q/r) s^2 + b^2 walk/r, where
            // r = R Ts and friction is left out, and the estimate lags by a1/a0
            const double r = kR * kTs;
            const double a0 = std::sqrt(kWalk / r) / (2 * kPi * kLoad.J);
            double       a1 = 2 * std::cbrt(a0 * a0) + std::sqrt(q / r);
            for (int n = 0; n < 50; ++n) { // Newton on a1^2 - 2 a0 a2 = q/r, with a2^2 = 2 a1
                a1 -= ((a1 * a1) - (2 * a0 * std::sqrt(2 * a1)) - (q / r)) / ((2 * a1) - (a0 * std::sqrt(2 / a1)));
            }
            CHECK(measured.lag == doctest::Approx((a1 / a0) - kTs).epsilon(0.01)); // a period less: the reading is at the tick
            CHECK(measured.settled == doctest::Approx(1.0).epsilon(1e-3));
        }
    }

    TEST_CASE("on two masses the load torque is a disturbance of the load's side, and one at the motor misreads it") {
        static constexpr double      kTs = 1e-4;
        static constexpr double      kWalk = 0.1;
        static constexpr double      kR = 1e-9;
        static constexpr TwoMassLoad kDrive{.J_motor = 1e-4, .J_load = 1e-4, .stiffness = 50.0, .B_shaft = 1e-3};
        static constexpr auto        kNoise = design::KalmanNoise{.Q = diag(0.0, 1e-2, 0.0, 1e-2), .R = diag(kR, kR)};
        static constexpr Matrix      kAtLoad{{0.0}, {0.0}, {0.0}, {1.0 / (2 * kPi * kDrive.J_load)}};
        static constexpr auto        kPlant = kDrive.to_state_space();
        static constexpr auto        kRight = design::kalman(kPlant, kTs, kNoise, design::CustomDisturbance{.Bd = kAtLoad, .walk = kWalk});
        static constexpr auto        kWrong = design::kalman(kPlant, kTs, kNoise, design::InputDisturbance{.walk = kWalk});
        static_assert(kRight.success && kWrong.success);
        const Noise noise{.q = 1e-2, .walk = kWalk, .R = kR};
        const auto  right = disturbance_error(kPlant, kAtLoad, KalmanFilter{kRight}, noise, kTs);
        CHECK(right.spread == doctest::Approx(std::sqrt(KalmanFilter{kRight}.covariance()(4, 4) - (kWalk * kTs))).epsilon(0.05));
        CHECK(right.settled == doctest::Approx(1.0).epsilon(1e-3));
        CHECK(right.lag < 2e-3);
        // The load twists the shaft, which a torque at the motor would not: both encoders see it
        CHECK(disturbance_error(kPlant, kAtLoad, KalmanFilter{kWrong}, noise, kTs).settled < 0.5);
        CHECK(disturbance_error(kPlant, kPlant.B, KalmanFilter{kWrong}, noise, kTs).settled == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE("take_position keeps a float filter's position to a count of 24 bits a turn, a million turns out as at home") {
        static constexpr double    kTs = 1e-3;
        static constexpr RigidLoad kLoad{.J = 2e-4, .B = 1e-4};
        static constexpr auto      kFilter = design::kalman(
            kLoad.to_state_space(), kTs, design::KalmanNoise{.Q = diag(0.0, 1e-2), .R = 1e-12}, design::InputDisturbance{.walk = 0.1}
        );
        const auto worst_error = [](auto filter, double start) {
            MultiTurn<float>  shaft = MultiTurn<double>{start}.as<float>();
            MultiTurn<double> truth{start};
            double            speed = 30.0;
            double            worst = 0.0;
            for (int k = 0; k < 20000; ++k) {
                const double torque = (0.05 * std::cos(20.0 * k * kTs)) + (kLoad.B * 2 * kPi * speed);
                const double slope = (torque - (kLoad.B * 2 * kPi * speed)) / (2 * kPi * kLoad.J);
                truth += TurnStep{(speed * kTs) + (slope * kTs * kTs / 2)};
                speed += slope * kTs;
                const auto encoder = TurnPhase<float>::from_count(truth.phase().count & 0xFFFFFF00U); // one turn, 24 bits
                filter.predict(ColVec{static_cast<float>(torque)});
                filter.update(ColVec{encoder - shaft.phase()});
                shaft += motor::take_position(filter);
                worst = std::max(worst, (k > 2000) ? std::abs(shaft.as<double>() - truth) : 0.0);
            }
            return worst;
        };
        for (const double start : {0.0, 1e6, -1e6}) {
            CHECK(worst_error(Law<kFilter, float>{}, start) < 1.5 * 0x1p-24);
            CHECK(worst_error(Law<kFilter, float>::Recursive{}, start) < 1.5 * 0x1p-24);
        }
        static_assert([] {
            KalmanFilter filter{kFilter};
            return filter.set_state(ColVec{0.25, 3.0, 0.0}) && motor::take_position(filter) == TurnStep{0.25} && filter.state()[0] == 0.0 && filter.state()[1] == 3.0;
        }());
    }

    TEST_CASE("take_position moves both sides of two masses, and the positions of a delayed reading") {
        static constexpr double kTs = 1e-3;
        // The same filter twice, one with its position taken, each on a shaft that starts at its own place: their other states agree
        const auto apart = []<size_t N>(auto taken, const size_t (&positions)[N], auto reading, size_t speed) {
            auto             still = taken;
            MultiTurn<float> shaft = MultiTurn<double>{1e6}.as<float>();
            double           worst = 0;
            for (int k = 0; k < 3000; ++k) {
                const double at = 3.0 * std::sin(5.0 * k * kTs);
                taken.predict(ColVec{0.01F});
                still.predict(ColVec{0.01F});
                taken.update(reading([&](double x) { return static_cast<float>((MultiTurn<double>{1e6} + TurnStep{x}) - shaft.template as<double>()); }, at));
                still.update(reading([](double x) { return static_cast<float>(x); }, at));
                shaft += motor::take_position(taken, positions);
                worst = std::max(worst, static_cast<double>(std::abs(taken.state()[speed] - still.state()[speed])));
            }
            CHECK(std::abs(static_cast<double>(taken.state()[0])) < 1e-9);
            return worst;
        };
        static constexpr TwoMassLoad kDrive{.J_motor = 1e-4, .J_load = 3e-4, .stiffness = 50.0, .B_shaft = 1e-3};
        static constexpr auto        kBoth = design::kalman(kDrive.to_state_space(), kTs, design::KalmanNoise{.Q = diag(0.0, 1.0, 0.0, 1.0), .R = diag(1e-7, 1e-7)});
        static_assert(kBoth.success);
        const auto both = [](auto read, double at) { return ColVec{read(at), read(at + 1e-3)}; };
        CHECK(apart(KalmanFilter{damp::as<float>(kBoth)}, {0, 2}, both, 3) < 1e-2);

        static constexpr auto kLate = design::kalman(
            RigidLoad{.J = 2e-4, .B = 1e-4}.to_state_space(), kTs, design::KalmanNoise{.Q = diag(0.0, 1.0), .R = 1e-7}, design::OutputDelay<2>{2 * kTs}
        );
        static_assert(kLate.success);
        const auto one = [](auto read, double at) { return ColVec{read(at)}; };
        CHECK(apart(KalmanFilter{damp::as<float>(kLate)}, {0, 2, 3}, one, 1) < 1e-2); // x[2] and x[3] are the positions one and two periods ago
        CHECK(apart(KalmanFilter{damp::as<float>(kLate)}, {0}, one, 1) > 0.1);
    }

    TEST_CASE("state feedback and MPC take every model at compile time, and their float laws hold its rest point") {
        regulates<SurfaceCase>();
        regulates<InteriorCase>();
        regulates<InductionCase>();
        regulates<DcCase>();
        regulates<SepexCase>();
        regulates<StepperCase>();
    }

    TEST_CASE("design::pid takes a DC motor's speed, and its current") {
        constexpr double kTs = 1e-4;
        constexpr auto   op = kDc.rest_point(20.0);
        constexpr auto   current = design::linearize(kDc, [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x[0]}; }, op);
        constexpr auto   loop = design::pid(current, kTs, design::LoopShape{.crossover = 2000.0, .mode = PIDMode::PI});
        static_assert(loop.success);
        PIController          pi{loop.as<float>()};
        std::array<double, 2> x = to_array(op.x);
        for (int k = 0; k < 200; ++k) {
            const double v = pi.step(2.0F, static_cast<float>(x[0]));
            x = test::rk4([&](double /*t*/, const std::array<double, 2>& z) { return to_array(kDc(to_colvec(z), ColVec{v})); }, 0.0, x, kTs);
        }
        CHECK(x[0] == doctest::Approx(2.0).epsilon(0.02));
    }
}
