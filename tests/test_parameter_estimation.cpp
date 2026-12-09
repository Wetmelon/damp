// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/parameter_estimation.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "nonfinite.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {

// Deterministic PRBS-like excitation (reproducible tests). The hold length
// matters: identification needs energy at the plant's own timescale, so each
// level is held for `hold` samples — the same reason the PRBS generator has a
// clock divider. A fast alternating input is filtered away by a slow plant and
// leaves the pole nearly unobservable.
constexpr damp::array<double, 12> pattern{
    1.0,
    -1.0,
    1.0,
    1.0,
    -1.0,
    -1.0,
    1.0,
    -1.0,
    -1.0,
    1.0,
    1.0,
    -1.0,
};
constexpr double excitation(size_t k, size_t hold) {
    return pattern[(k / hold) % pattern.size()];
}

} // namespace

TEST_CASE("first-order gain and time constant are recovered from noiseless data") {
    // Plant: tau*y' + y = K*u with K = 2, tau = 0.5 s, sampled at 10 ms.
    constexpr double Ts = 0.01;
    constexpr double K = 2.0;
    constexpr double tau = 0.5;
    const double     a = damp::exp(-Ts / tau);
    const double     b = K * (1.0 - a);

    FirstOrderPlantEstimator estimator{design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, Ts)}; // weak prior: don't bias the near-unit pole

    double y = 0.0;
    double u_prev = 0.0;
    double confidence_early = 0.0;
    for (size_t k = 0; k < 1200; ++k) {
        y = (a * y) + (b * u_prev);
        const double u = excitation(k, 25); // hold ~tau/2: energy where the pole lives
        estimator.update(y, u);
        u_prev = u;
        if (k == 10) {
            confidence_early = estimator.confidence();
        }
    }

    REQUIRE(estimator.valid());
    CHECK(estimator.steady_state_gain() == doctest::Approx(K).epsilon(0.01));
    CHECK(estimator.time_constant() == doctest::Approx(tau).epsilon(0.01));
    CHECK(estimator.parameters()(0) == doctest::Approx(estimator.steady_state_gain()));
    CHECK(estimator.parameters()(1) == doctest::Approx(estimator.time_constant()));
    CHECK(estimator.confidence() > confidence_early); // excitation shrinks the covariance
}

TEST_CASE("recovery holds within 10% under measurement noise") {
    constexpr double Ts = 0.01;
    constexpr double K = 2.0;
    constexpr double tau = 0.5;
    const double     a = damp::exp(-Ts / tau);
    const double     b = K * (1.0 - a);

    FirstOrderPlantEstimator estimator{design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, Ts)};

    double y = 0.0;
    double u_prev = 0.0;
    for (size_t k = 0; k < 3000; ++k) {
        y = (a * y) + (b * u_prev);
        const double u = excitation(k, 25);
        const double y_meas = y + (0.02 * pattern[(k + 5) % pattern.size()]); // deterministic "sensor noise"
        estimator.update(y_meas, u);
        u_prev = u;
    }

    REQUIRE(estimator.valid());
    CHECK(estimator.steady_state_gain() == doctest::Approx(K).epsilon(0.10));
    CHECK(estimator.time_constant() == doctest::Approx(tau).epsilon(0.10));
}

TEST_CASE("without excitation the estimator honestly refuses to vouch") {
    FirstOrderPlantEstimator estimator{design::first_order_plant_estimator({.memory = 10.0}, 0.01)};

    CHECK(!estimator.valid()); // no data at all
    CHECK(estimator.confidence() == doctest::Approx(0.0));
    // Physical readouts are gated: zeros when !valid (no /0 or log of garbage)
    CHECK(estimator.steady_state_gain() == doctest::Approx(0.0));
    CHECK(estimator.time_constant() == doctest::Approx(0.0));

    for (size_t k = 0; k < 200; ++k) {
        estimator.update(0.0, 0.0); // flat-lined plant: zero information
    }
    CHECK(!estimator.valid());
    CHECK(estimator.confidence() < 0.5);
    CHECK(estimator.steady_state_gain() == doctest::Approx(0.0));
}

TEST_CASE("first-order FO plant maps to mechanical J, b on a servo axis") {
    // Same FirstOrderPlantEstimator: J*omega' + b*omega = tau
    //   K = 1/b,  tau_mech = J/b  →  b = 1/K,  J = tau_mech/K  (example recipe).
    constexpr double Ts = 0.01;
    constexpr double J = 0.01;
    constexpr double b_damp = 0.05;
    const double     a = damp::exp(-b_damp * Ts / J); // tau_mech = J/b = 0.2 s
    const double     b_d = (1.0 / b_damp) * (1.0 - a);

    FirstOrderPlantEstimator estimator{design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, Ts)};

    double omega = 0.0;
    double torque_prev = 0.0;
    for (size_t k = 0; k < 1200; ++k) {
        omega = (a * omega) + (b_d * torque_prev);
        const double torque = 0.5 * excitation(k, 10);
        estimator.update(omega, torque);
        torque_prev = torque;
    }

    REQUIRE(estimator.valid());
    REQUIRE(estimator.steady_state_gain() > 0.0);
    const double b_est = 1.0 / estimator.steady_state_gain();
    const double J_est = estimator.time_constant() / estimator.steady_state_gain();
    CHECK(J_est == doctest::Approx(J).epsilon(0.01));
    CHECK(b_est == doctest::Approx(b_damp).epsilon(0.01));
}

TEST_CASE("drift monitor fires on a plant change and stays quiet otherwise") {
    // The weights of the old per-sample tuning, 0.1 and 0.01, as time constants at Ts = 1 ms.
    constexpr double kTs = 1e-3;
    constexpr auto   kDrift = design::parameter_drift_monitor({.fast_time = 0.0095, .slow_time = 0.0995, .threshold = 3.0}, kTs);
    static_assert(kDrift.success);
    CHECK(kDrift.fast_weight == doctest::Approx(1.0 - std::exp(-kTs / 0.0095)));
    CHECK(kDrift.slow_weight == doctest::Approx(1.0 - std::exp(-kTs / 0.0995)));
    CHECK(kDrift.warmup == 199); // two slow time constants
    ParameterDriftMonitor monitor{kDrift};
    static_assert(std::is_same_v<decltype(monitor), ParameterDriftMonitor<double>>);

    // Baseline: small residuals — no drift while the model explains the data.
    bool fired_during_baseline = false;
    for (size_t k = 0; k < 400; ++k) {
        monitor.update(0.01 * pattern[k % pattern.size()]);
        fired_during_baseline = monitor.drift_detected() || fired_during_baseline;
    }
    CHECK(!fired_during_baseline);
    CHECK(monitor.last_status() == UpdateStatus::ok);
    CHECK(monitor.drift_score() == doctest::Approx(1.0).epsilon(0.2));

    // The plant moves: residuals jump by an order of magnitude.
    bool fired_after_change = false;
    for (size_t k = 0; k < 100; ++k) {
        monitor.update(0.15 * pattern[k % pattern.size()]);
        fired_after_change = monitor.drift_detected() || fired_after_change;
    }
    CHECK(fired_after_change);

    // A residual that is not finite is refused, the averages left as they were.
    const double score = monitor.drift_score();
    monitor.update(damp::test::runtime_nan<double>());
    CHECK(monitor.last_status() == UpdateStatus::refused);
    CHECK(monitor.drift_score() == score);

    monitor.reset();
    CHECK(!monitor.drift_detected());
    CHECK(monitor.last_status() == UpdateStatus::ok);

    // set_gains retunes at the design's Ts: the monitor the design gives there, all or none.
    CHECK(monitor.sample_time() == kTs);
    constexpr auto kRetuned = design::parameter_drift_monitor({.fast_time = 0.02, .slow_time = 0.2, .threshold = 4.0}, kTs);
    REQUIRE(monitor.set_gains(kRetuned.gains));
    CHECK(monitor.gains().threshold == 4.0);
    ParameterDriftMonitor designed{kRetuned};
    bool                  fired = false;
    for (size_t k = 0; k < 600; ++k) {
        const double r = ((k < 450) ? 0.01 : 0.2) * pattern[k % pattern.size()];
        monitor.update(r);
        designed.update(r);
        REQUIRE(monitor.drift_score() == designed.drift_score());
        REQUIRE(monitor.drift_detected() == designed.drift_detected());
        fired = monitor.drift_detected() || fired;
    }
    CHECK(fired);
    CHECK_FALSE(monitor.set_gains({.fast_time = 0.2, .slow_time = 0.02})); // swapped: what the design refuses
    CHECK_FALSE(monitor.set_gains({.fast_time = damp::test::runtime_nan<double>(), .slow_time = 0.2}));
    CHECK_FALSE(monitor.set_gains({.fast_time = 0.02, .slow_time = 0.2, .threshold = 0.0}));
    CHECK(monitor.gains().fast_time == 0.02); // nothing changed
    CHECK(monitor.gains().threshold == 4.0);
}

TEST_CASE("design::parameter_drift_monitor refuses a tuning that cannot run, and its runtime is then inert") {
    constexpr double kTs = 1e-3;
    CHECK(design::parameter_drift_monitor({.fast_time = 0.01, .slow_time = 0.1}, 0.0).status == design::DesignStatus::invalid_sample_time);
    CHECK(design::parameter_drift_monitor({.fast_time = 0.0, .slow_time = 0.1}, kTs).status == design::DesignStatus::invalid_parameter);
    CHECK(design::parameter_drift_monitor({.fast_time = 0.1, .slow_time = 0.01}, kTs).status == design::DesignStatus::invalid_parameter); // swapped: could never fire
    CHECK(design::parameter_drift_monitor({.fast_time = 0.1, .slow_time = 0.1}, kTs).status == design::DesignStatus::invalid_parameter);
    CHECK(design::parameter_drift_monitor({.fast_time = 0.01, .slow_time = 0.1, .threshold = 0.0}, kTs).status == design::DesignStatus::invalid_parameter);

    const auto            swapped = design::parameter_drift_monitor({.fast_time = 0.1, .slow_time = 0.01}, kTs);
    ParameterDriftMonitor inert{swapped};
    CHECK_FALSE(inert.valid());
    bool fired = false;
    for (size_t k = 0; k < 2000; ++k) {
        inert.update((k < 1000) ? 0.01 : 1.0);
        fired = inert.drift_detected() || fired;
    }
    CHECK_FALSE(fired);
    CHECK(inert.last_status() == UpdateStatus::refused);
    CHECK_FALSE(inert.set_gains({.fast_time = 0.01, .slow_time = 0.1})); // no design to retune

    // A slow time constant far past the range of samples caps the warm-up instead of overflowing it.
    const auto slow = design::parameter_drift_monitor({.fast_time = 0.5f, .slow_time = 1e30f}, 1.0f);
    REQUIRE(slow.success);
    CHECK(slow.warmup == std::numeric_limits<size_t>::max() / 2);
    ParameterDriftMonitor<float> deployed{slow};
    deployed.update(1.0f);
    CHECK_FALSE(deployed.drift_detected());
    // A count that overflowed, or is no number, is the cap too: decided on the bits, not on a comparison alone.
    CHECK(damp::detail::capped_samples(damp::test::runtime_inf<float>()) == std::numeric_limits<size_t>::max() / 2);
    CHECK(damp::detail::capped_samples(damp::test::runtime_nan<float>()) == std::numeric_limits<size_t>::max() / 2);

    // Another scalar converts at construction.
    static constinit ParameterDriftMonitor<float> on_target{design::parameter_drift_monitor({.fast_time = 0.01, .slow_time = 0.1}, kTs)};
    CHECK(on_target.valid());
    CHECK(on_target.gains().threshold == 3.0f);
}

TEST_CASE("adaptation gate blocks invalid, unconfident, and wild updates") {
    AdaptationGate<2, double> gate{0.5, ColVec{0.5, 0.1}};

    const ColVec nominal{2.0, 0.5};

    CHECK(!gate.evaluate(false, 0.9, nominal).allow_update); // estimator does not vouch
    CHECK(!gate.evaluate(true, 0.3, nominal).allow_update);  // confidence below the floor
    CHECK(!gate.has_accepted());

    const auto first = gate.evaluate(true, 0.9, nominal); // first acceptance sets the baseline
    CHECK(first.allow_update);
    CHECK(gate.accepted_parameters()(0) == doctest::Approx(2.0));

    CHECK(!gate.evaluate(true, 0.9, ColVec{3.0, 0.5}).allow_update); // parameter 0 jumps by 1.0 > 0.5
    CHECK(gate.accepted_parameters()(0) == doctest::Approx(2.0));    // baseline unchanged on a block

    const auto small_step = gate.evaluate(true, 0.9, ColVec{2.3, 0.45});
    CHECK(small_step.allow_update);
    CHECK(gate.accepted_parameters()(0) == doctest::Approx(2.3));
}

TEST_CASE("grey-box estimation is constexpr") {
    constexpr double recovered_gain = [] {
        constexpr double Ts = 0.01;
        constexpr double a = 0.98;       // tau ~ 0.495 s
        constexpr double b = 2.0 * 0.02; // K = 2

        FirstOrderPlantEstimator<double> estimator{design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, Ts)};

        double y = 0.0;
        double u_prev = 0.0;
        for (size_t k = 0; k < 600; ++k) {
            y = (a * y) + (b * u_prev);
            const double u = excitation(k, 25);
            estimator.update(y, u);
            u_prev = u;
        }
        return estimator.steady_state_gain();
    }();
    static_assert(recovered_gain > 1.9 && recovered_gain < 2.1);
}

TEST_CASE("design::first_order_plant_estimator is design::rls's pieces, and its runtime says what an update did") {
    constexpr double Ts = 0.01;
    CHECK(design::first_order_plant_estimator({.memory = 10.0}, 0.0).status == design::DesignStatus::invalid_sample_time);
    CHECK(design::first_order_plant_estimator({.memory = -1.0}, Ts).status == design::DesignStatus::invalid_parameter);
    CHECK(design::first_order_plant_estimator({.memory = 10.0, .p0 = 0.0}, Ts).status == design::DesignStatus::invalid_parameter);
    CHECK(design::first_order_plant_estimator({.memory = 10.0, .confidence_scale = 0.0}, Ts).status == design::DesignStatus::invalid_parameter);
    CHECK(design::first_order_plant_estimator({.memory = 10.0}, Ts, design::ParameterLimits{.lower = {1.0, 0.0}, .upper = {0.0, 0.0}}).status == design::DesignStatus::invalid_parameter);

    // Its RLS is design::rls's on θ = (a, b), the memory in seconds.
    constexpr auto kEst = design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, Ts, design::ParameterLimits{.lower = {0.0, -100.0}, .upper = {1.0, 100.0}});
    static_assert(kEst.success);
    CHECK(kEst.rls.lambda == doctest::Approx(damp::exp(-Ts / 10.0)));
    static constinit FirstOrderPlantEstimator<float> est{kEst};
    CHECK(est.limits().parameters.upper(0) == 1.0f);
    CHECK(est.gains().memory == 10.0f);

    // A sample that is not finite is refused, and drops the pair it would have started.
    const float nan = damp::test::runtime_nan<float>();
    est.update(0.0f, 1.0f);
    CHECK(est.last_status() == UpdateStatus::ok);
    est.update(nan, 1.0f);
    CHECK(est.last_status() == UpdateStatus::refused);
    est.update(0.0f, 1.0f); // a good sample between, so the next refusal must write the status
    REQUIRE(est.last_status() == UpdateStatus::ok);
    est.update(0.0f, nan);
    CHECK(est.last_status() == UpdateStatus::refused);
    est.update(0.5f, 1.0f); // the first of a new pair: stored, no regression yet
    CHECK(est.last_status() == UpdateStatus::ok);
    est.update(0.6f, 1.0f);
    CHECK(est.last_status() == UpdateStatus::ok);

    // gains() and set_gains() are its RLS's, all or none.
    CHECK(est.set_gains({.memory = 2.0f, .p0 = 1e4f}));
    CHECK(est.gains().memory == 2.0f);
    CHECK_FALSE(est.set_gains({.memory = -2.0f, .p0 = 1e4f}));
    CHECK(est.gains().memory == 2.0f);

    // A failed design is inert.
    FirstOrderPlantEstimator<double> inert{design::first_order_plant_estimator({.memory = -1.0}, Ts)};
    inert.update(1.0, 1.0);
    CHECK(inert.last_status() == UpdateStatus::refused);
    CHECK_FALSE(inert.valid());
}
