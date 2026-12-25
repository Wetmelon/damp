// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/filters/delay.hpp"
#include "damp/identification/fopdt_fit.hpp"
#include "damp/identification/parameter_estimation.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"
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

    // The estimate as the model design::pid tunes on: no dead time, so SIMC takes a τc.
    const auto model = estimator.model();
    CHECK(model.K == estimator.steady_state_gain());
    CHECK(model.L == 0.0);
    CHECK(model.tau == estimator.time_constant());
    CHECK(design::pid(model, Ts, design::SIMC{.tau_c = 0.2}).success);
    CHECK(FirstOrderPlantEstimator<double>{}.model().K == 0.0); // not valid: K = 0, which design::pid refuses
    CHECK(design::pid(FirstOrderPlantEstimator<double>{}.model(), Ts, design::SIMC{.tau_c = 0.2}).status == design::DesignStatus::invalid_parameter);
}

TEST_CASE_TEMPLATE("a known dead time: the input delayed by it, and the same InputDelay in the design", T, double, float) {
    // Plant: tau*y' + y = K*u(t - L) with K = 2, tau = 0.5 s, L = 0.1 s, sampled at 10 ms.
    constexpr double Ts = 0.01;
    constexpr double K = 2.0;
    constexpr double tau = 0.5;
    constexpr double L = 0.1;
    const T          a = static_cast<T>(damp::exp(-Ts / tau));
    const T          b = static_cast<T>(K) * (T{1} - a);

    FirstOrderPlantEstimator<T> estimator{design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, Ts)};
    FirstOrderPlantEstimator<T> undelayed{design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, Ts)};
    Delay<11, T>                line{10}; // the estimator's: L in samples
    Delay<11, T>                pipe{10}; // the plant's own

    T y{0};
    T v_prev{0};
    for (size_t k = 0; k < 3000; ++k) {
        y = (a * y) + (b * v_prev);
        const T u = static_cast<T>(excitation(k, 25));
        estimator.update(y, line.step(u));
        undelayed.update(y, u);
        v_prev = pipe.step(u);
    }
    REQUIRE(estimator.valid());
    CHECK(static_cast<double>(estimator.steady_state_gain()) == doctest::Approx(K).epsilon(0.01));
    CHECK(static_cast<double>(estimator.time_constant()) == doctest::Approx(tau).epsilon(0.01));
    CHECK(damp::abs(static_cast<double>(undelayed.time_constant()) - tau) > 0.1 * tau); // the dead time left out biases the fit

    // The design on the estimate is the design on the plant's FOPDT, checked against the same margins
    const auto tuned = design::pid(estimator.model(), static_cast<T>(Ts), design::AMIGO{}, design::InputDelay<10>{L}, design::Require{.phase_margin = 45.0, .Ms = 1.6});
    const auto exact = design::pid(design::FOPDT{.K = K, .L = L, .tau = tau}, Ts, design::AMIGO{});
    REQUIRE(tuned.success);
    CHECK(static_cast<double>(tuned.gains.Kp) == doctest::Approx(exact.gains.Kp).epsilon(0.02));
    CHECK(static_cast<double>(tuned.gains.Ki) == doctest::Approx(exact.gains.Ki).epsilon(0.02));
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
    AdaptationGate gate{AdaptationGateSpec{.max_step = {0.5, 0.1}, .min_confidence = 0.5}};
    static_assert(std::is_same_v<decltype(gate), AdaptationGate<2, double>>); // the count and the scalar from max_step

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

namespace {

/** @brief @p gate on the set @p p, which its estimator vouches for with the confidence @p confidence. */
template<size_t NP, typename T>
constexpr bool allows(AdaptationGate<NP, T>& gate, const damp::type_identity_t<ColVec<NP, T>>& p, damp::type_identity_t<T> confidence = T{1}) {
    return gate.evaluate(true, confidence, p).allow_update;
}

} // namespace

TEST_CASE("an AdaptationGateSpec's count and scalar come from its lists, and its settings convert") {
    constexpr AdaptationGateSpec kWhen{.max_step = {8.0, 40.0}, .size = {2.0, 40.0}, .min_confidence = 0.4, .settled_count = 100, .worthwhile_share = 0.1};
    static_assert(std::is_same_v<decltype(kWhen), const AdaptationGateSpec<2, double>>);
    static_assert(std::is_same_v<decltype(AdaptationGateSpec{.max_step = {0.5F, 0.1F, 1.0F}}), AdaptationGateSpec<3, float>>);
    static_assert(std::is_same_v<decltype(AdaptationGateSpec{.max_step = {0.5F, 0.1F}, .size = {1.0F, 1.0F}, .worthwhile_share = 0.1}), AdaptationGateSpec<2, float>>);
    static_assert(std::is_same_v<decltype(AdaptationGateSpec{.size = {1.0}, .settled_count = 10}), AdaptationGateSpec<1, double>>);
    static_assert(std::is_same_v<decltype(AdaptationGateSpec{.size = {1.0F, 2.0F}, .min_confidence = 0.4}), AdaptationGateSpec<2, float>>);
    static_assert(std::is_same_v<decltype(AdaptationGateSpec{.max_step = ColVec{0.5F, 0.1F}, .size = {1.0F, 2.0F}, .settled_count = 5}), AdaptationGateSpec<2, float>>);
    static_assert(std::is_same_v<decltype(AdaptationGateSpec{.max_step = {8, 40}, .size = ColVec{2, 40}}), AdaptationGateSpec<2, double>>);
    static_assert(kWhen.settled_share == 0.05 && kWhen.as<float>().max_step == ColVec{8.0F, 40.0F} && kWhen.as<float>().settled_count == 100);
    static_assert(AdaptationGateSpec<2>{}.as<float>().max_step[1] == std::numeric_limits<float>::max()); // no bound in another scalar either

    constexpr AdaptationGate<2, float> kGate{kWhen, ColVec{2.0, 5.0}};
    static_assert(kGate.has_accepted() && kGate.accepted_parameters() == ColVec{2.0F, 5.0F});
    static_assert(!AdaptationGate<2, float>{kWhen}.has_accepted());
    static_assert(AdaptationGate<2, float>{kWhen.as<float>(), ColVec{2.0, 5.0}}.accepted_parameters() == ColVec{2.0F, 5.0F});
}

TEST_CASE_TEMPLATE("an adaptation gate waits for a set that has settled (#817)", T, float, double) {
    AdaptationGate<2, T> gate{{.min_confidence = static_cast<T>(0.5), .settled_count = 5, .settled_share = static_cast<T>(0.05)}};
    for (const double mass : {2.0, 3.0, 4.0, 5.0, 5.5, 5.8}) { // on its way: each is over 5 % off the one before
        CHECK_FALSE(allows(gate, {static_cast<T>(mass), T{1}}));
    }
    for (const double mass : {5.9, 6.0, 6.05}) {
        CHECK_FALSE(allows(gate, {static_cast<T>(mass), T{1}}));
    }
    CHECK(allows(gate, {T{6}, T{1}})); // the fifth in a row within 5 % of 5.8
    CHECK(allows(gate, {T{6}, T{1}})); // and it stays settled

    CHECK_FALSE(allows(gate, {T{6}, static_cast<T>(1.1)})); // one parameter that leaves starts the count again
    CHECK_FALSE(allows(gate, {T{6}, static_cast<T>(1.1)}));
    CHECK_FALSE(allows(gate, {T{6}, static_cast<T>(1.1)}, static_cast<T>(0.1))); // too little confidence to act on: it counts
    CHECK_FALSE(allows(gate, {T{6}, static_cast<T>(1.1)}));
    CHECK(allows(gate, {T{6}, static_cast<T>(1.1)}));

    // A drift leaves the band of the set that the count started on, however small its steps are.
    T   mass{6};
    int allowed = 0;
    gate.reset();
    for (int k = 0; k < 100; ++k) {
        mass *= static_cast<T>(1.02);
        allowed += allows(gate, {mass, T{1}}) ? 1 : 0;
    }
    CHECK(allowed == 0);

    // A set that is not finite, or that the estimator does not vouch for, is no part of a settled run.
    const ColVec<2, T> good{T{6}, T{1}};
    for (int broken = 0; broken < 3; ++broken) {
        gate.reset();
        for (int k = 0; k < 4; ++k) {
            CHECK_FALSE(allows(gate, good));
        }
        const T bad = damp::test::runtime_nan<T>();
        CHECK_FALSE(gate.evaluate(broken != 0, (broken == 1) ? bad : T{1}, (broken == 2) ? ColVec<2, T>{T{6}, bad} : good).allow_update);
        for (int k = 0; k < 4; ++k) {
            CHECK_FALSE(allows(gate, good));
        }
        CHECK(allows(gate, good));
    }
}

TEST_CASE_TEMPLATE("an adaptation gate asks for a set that is worth it, a share of each parameter's size off the one in force (#817)", T, float, double) {
    const AdaptationGateSpec<2, T> spec{.size = {T{2}, T{40}}, .worthwhile_share = static_cast<T>(0.1)};
    const ColVec<2, T>             nominal{T{2}, T{5}};
    AdaptationGate                 gate{spec, nominal};
    CHECK_FALSE(allows(gate, nominal));                      // the set in force
    CHECK_FALSE(allows(gate, {static_cast<T>(2.15), T{5}})); // 7.5 %
    CHECK_FALSE(allows(gate, {T{2}, T{8}}));                 // 60 % of the friction, and 7.5 % of its size
    CHECK(gate.accepted_parameters() == nominal);
    CHECK(allows(gate, {T{6}, T{8}}));                      // one parameter is enough
    CHECK_FALSE(allows(gate, {static_cast<T>(6.5), T{8}})); // of the 6 in force, not of the size
    CHECK(allows(gate, {T{6}, static_cast<T>(12.5)}));
    CHECK(gate.accepted_parameters() == ColVec<2, T>{T{6}, static_cast<T>(12.5)});

    CHECK_FALSE(gate.reset(ColVec<2, T>{T{2}, damp::test::runtime_nan<T>()}));
    CHECK(gate.accepted_parameters() == ColVec<2, T>{T{6}, static_cast<T>(12.5)});
    CHECK(gate.reset(nominal)); // the law was designed on it again
    CHECK(gate.accepted_parameters() == nominal);
    CHECK_FALSE(allows(gate, nominal));
    gate.reset(); // nothing in force: the first set is compared with none
    CHECK_FALSE(gate.has_accepted());
    CHECK(allows(gate, nominal));
    CHECK_FALSE(allows(gate, nominal));

    // Without a size a share is of the parameter alone, and of one at 0 it is nothing.
    AdaptationGate bare{AdaptationGateSpec<1, T>{.worthwhile_share = static_cast<T>(0.1)}, ColVec<1, T>{T{0}}};
    CHECK_FALSE(allows(bare, ColVec<1, T>{T{0}}));
    CHECK(allows(bare, ColVec<1, T>{static_cast<T>(1e-6)}));

    // A set in force at the start is one that the largest step is measured from.
    AdaptationGate<2, T> stepped{{.max_step = {T{1}, T{1}}}, nominal};
    CHECK_FALSE(allows(stepped, {T{4}, T{5}}));
    CHECK(allows(stepped, {static_cast<T>(2.5), T{5}}));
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
    CHECK(est.parameter_limits().upper[0] == 1.0f);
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

namespace {

/** @brief A step test on K·e^{−Ls}/(τs + 1) sampled with a ZOH at Ts, the input stepped from u0 to u1 at sample `at`, about y0 = level, with a ± noise. */
template<typename T, size_t N>
struct StepRecord {
    damp::array<T, N> t{};
    damp::array<T, N> u{};
    damp::array<T, N> y{};
};

template<typename T, size_t N>
constexpr StepRecord<T, N> step_record(double K, double L, double tau, double Ts, size_t at, double noise = 0.0, double level = 5.0) {
    StepRecord<T, N> r{};
    const double     a = damp::exp(-Ts / tau);
    const auto       delay = static_cast<size_t>((L / Ts) + 0.5);
    const double     u0 = 1.0;
    const double     u1 = 3.0;
    double           x = 0.0; // the deviation of y from y0 = level
    std::uint32_t    seed = 12345U;
    for (size_t k = 0; k < N; ++k) {
        seed = (seed * 1664525U) + 1013904223U;
        const double n = noise * ((static_cast<double>(seed >> 8) / static_cast<double>(1U << 24)) - 0.5) * 2.0;
        r.t[k] = static_cast<T>(static_cast<double>(k) * Ts);
        r.u[k] = static_cast<T>((k >= at) ? u1 : u0);
        r.y[k] = static_cast<T>(level + x + n);
        const double u_late = (k >= at + delay) ? (u1 - u0) : 0.0;
        x = (a * x) + ((1.0 - a) * K * u_late);
    }
    return r;
}

} // namespace

TEST_SUITE("FOPDT fit") {
    TEST_CASE_TEMPLATE("design::fit_fopdt recovers a sampled FOPDT, and its result feeds design::pid", T, float, double) {
        constexpr double kTs = 0.01;
        const auto       rec = step_record<T, 1200>(2.0, 0.5, 1.5, kTs, 100);
        const auto       fit = design::fit_fopdt(rec.t, rec.u, rec.y);
        REQUIRE(fit.success);
        CHECK(fit.model.K == doctest::Approx(2.0).epsilon(5e-3));
        CHECK(fit.model.tau == doctest::Approx(1.5).epsilon(0.02));
        CHECK(fit.model.L == doctest::Approx(0.5).epsilon(0.05));
        CHECK(fit.point.u(0) == T{1});
        CHECK(fit.point.y(0) == T{5});
        CHECK(fit.rms_residual < static_cast<T>(0.02)); // of a step of 4

        // The law runs about the point the test started from: at it, a PI commands the input there.
        const auto res = design::pid(fit.model, static_cast<T>(kTs), design::SIMC{}, fit.point);
        REQUIRE(res.success);
        PIController law{res};
        CHECK(law.step(T{5}, T{5}) == doctest::Approx(1.0));

        const auto as_float = damp::as<float>(fit);
        CHECK(as_float.success);
        CHECK(as_float.model.tau == static_cast<float>(fit.model.tau));
    }

    TEST_CASE("design::fit_fopdt averages the noise of a step test out") {
        const auto rec = step_record<double, 1200>(2.0, 0.5, 1.5, 0.01, 100, 0.05); // ±0.05 on a step of 4
        const auto fit = design::fit_fopdt(rec.t, rec.u, rec.y);
        REQUIRE(fit.success);
        CHECK(fit.model.K == doctest::Approx(2.0).epsilon(0.01));
        CHECK(fit.model.tau == doctest::Approx(1.5).epsilon(0.05));
        CHECK(fit.model.L == doctest::Approx(0.5).epsilon(0.1));
    }

    TEST_CASE_TEMPLATE("design::fit_fopdt fits a small step on a far level as the same record shifted to start at 0", T, float, double) {
        constexpr double kTs = 0.01;
        constexpr double kLevel = 4096.0;
        const auto       rec = step_record<T, 1200>(0.025, 0.5, 1.5, kTs, 100, 0.0, kLevel); // a move of 0.05 on 4096
        auto             shifted = rec;
        for (auto& y : shifted.y) {
            y = y - static_cast<T>(kLevel); // exact: the same samples, about 0
        }
        const auto fit = design::fit_fopdt(rec.t, rec.u, rec.y);
        const auto ref = design::fit_fopdt(shifted.t, shifted.u, shifted.y);
        REQUIRE(fit.success);
        REQUIRE(ref.success);
        CHECK(damp::test::within_ulps(fit.model.K, ref.model.K, T{16}));
        CHECK(damp::test::within_ulps(fit.model.L, ref.model.L, T{16}));
        CHECK(damp::test::within_ulps(fit.model.tau, ref.model.tau, T{16}));
        CHECK(damp::test::within_ulps(fit.rms_residual, ref.rms_residual, T{16}, static_cast<T>(1e-3)));
        CHECK(fit.point.y(0) == static_cast<T>(kLevel));
        CHECK(fit.model.K == doctest::Approx(0.025).epsilon(0.02)); // the samples' rounding at 4096, in float
        CHECK(fit.model.tau == doctest::Approx(1.5).epsilon(0.05));
        CHECK(fit.model.L == doctest::Approx(0.5).epsilon(0.1));
    }

    TEST_CASE_TEMPLATE("design::fit_fopdt refuses a gain that overflows, a move over a step too small for it", T, float, double) {
        auto    rec = step_record<T, 1200>(200.0, 0.5, 1.5, 0.01, 100); // a move of 400
        const T tiny = T{2} * damp::numeric_limits<T>::min();
        for (size_t k = 0; k < rec.u.size(); ++k) {
            rec.u[k] = (k >= 100) ? tiny : T{0}; // 400 over 2 · min overflows T
        }
        const auto fit = design::fit_fopdt(rec.t, rec.u, rec.y);
        CHECK_FALSE(fit.success);
        CHECK(fit.status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("design::fit_fopdt is constexpr") {
        constexpr auto fit = [] {
            const auto rec = step_record<double, 200>(-0.5, 0.1, 0.2, 0.01, 20);
            return design::fit_fopdt(rec.t, rec.u, rec.y);
        }();
        static_assert(fit.success && fit.model.K < -0.49 && fit.model.K > -0.51); // a reverse-acting plant
        CHECK(fit.model.tau == doctest::Approx(0.2).epsilon(0.03));
    }

    TEST_CASE("design::fit_fopdt refuses a record that is not one step, or ends before the output settles") {
        constexpr auto good = step_record<double, 1200>(2.0, 0.5, 1.5, 0.01, 100);
        const auto     status = [](const auto& r) { return design::fit_fopdt(r.t, r.u, r.y).status; };
        constexpr auto kRefused = design::DesignStatus::invalid_parameter;
        REQUIRE(status(good) == design::DesignStatus::ok);

        auto flat = good;
        flat.u.fill(1.0);
        CHECK(status(flat) == kRefused); // no step
        auto pulse = good;
        pulse.u[1199] = 1.0;
        CHECK(status(pulse) == kRefused); // the input comes back: no step from first to last
        auto twice = good;
        for (size_t k = 600; k < 1200; ++k) {
            twice.u[k] = 4.0;
        }
        CHECK(status(twice) == kRefused); // a second step
        auto late = good;
        late.u[0] = 3.0;
        CHECK(status(late) == kRefused); // starts at the new level, then drops
        auto still = good;
        still.y.fill(5.0);
        CHECK(status(still) == kRefused); // the output does not move
        auto nan = good;
        nan.y[500] = damp::test::runtime_nan<double>();
        CHECK(status(nan) == kRefused);
        auto back = good;
        back.t[300] = back.t[299];
        CHECK(status(back) == kRefused); // times that do not increase

        const auto shorter = step_record<double, 400>(2.0, 0.5, 1.5, 0.01, 100); // 3 s after the step, before L + 4τ = 6.5 s
        CHECK(status(shorter) == kRefused);
    }

    TEST_CASE("ParameterDriftMonitor and AdaptationGate tick in a constant expression") {
        static_assert([] {
            ParameterDriftMonitor monitor{design::parameter_drift_monitor({.fast_time = 0.002, .slow_time = 0.01, .threshold = 3.0}, 1e-3)};
            for (int k = 0; k < 30; ++k) {
                monitor.update((k % 2 == 0) ? 0.01 : -0.01);
            }
            const bool quiet = !monitor.drift_detected();
            monitor.update(1.0);
            monitor.update(-1.0);
            return quiet && monitor.drift_detected();
        }());
        static_assert([] {
            AdaptationGate gate{AdaptationGateSpec{.max_step = {0.5, 0.1}, .min_confidence = 0.5, .settled_count = 2, .worthwhile_share = 0.1}, ColVec{1.8, 0.5}};
            return !gate.evaluate(true, 0.3, ColVec{2.0, 0.5}).allow_update && gate.evaluate(true, 0.9, ColVec{2.0, 0.5}).allow_update
                && !gate.evaluate(true, 0.9, ColVec{2.0, 0.5}).allow_update;
        }());
    }
}
