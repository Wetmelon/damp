// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_close_loop.cpp
 * @brief The laws' and filters' to_state_space() and design::close_loop against the runtimes ticked on
 *        the plant, and outer designs on a ClosedLoopModel (#431)
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <type_traits>
#include <utility>

#include "damp/control.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

/** @brief A DC motor: v to [i; ω], and with a third state to the angle θ too. */
template<typename T, size_t NX = 2>
constexpr StateSpace<NX, 1, NX, T> motor() {
    StateSpace<NX, 1, NX, double> p{.C = Matrix<NX, NX>::identity()};
    p.A(0, 0) = -500.0; // R/L
    p.A(0, 1) = -50.0;  // Ke/L
    p.A(1, 0) = 100.0;  // Kt/J
    p.A(1, 1) = -2.0;   // b/J
    p.B(0, 0) = 1000.0; // 1/L
    if constexpr (NX == 3) {
        p.A(2, 1) = 1.0;
    }
    return damp::as<T>(p);
}

template<typename T>
constexpr T kTs = static_cast<T>(1e-4);

template<typename T>
constexpr double kTol = std::is_same_v<T, float> ? 2e-3 : 1e-9;

/** @brief The motor's current PI, its zero on the winding's pole: i follows its reference at 3000 rad/s. */
template<typename T>
constexpr auto current_pi() {
    return design::pid(design::Parallel<T>{.Kp = T{3}, .Ki = T{1500}}, kTs<T>);
}

/** @brief A reference that moves every outer tick, channel by channel. */
template<typename T>
T reference(size_t k, size_t channel) {
    return static_cast<T>(std::sin((0.7 * static_cast<double>(k)) + static_cast<double>(channel)) + 0.5);
}

/**
 * @brief The plant under @p tick, its r held over the model's ratio of inner ticks, against the model:
 *        the largest output error relative to the largest output. The references not fed stay 0.
 */
template<size_t NR, typename T, size_t NX, size_t NU, size_t NY, typename Model, typename Tick>
double worst_error(const StateSpace<NX, NU, NY, T>& plant, const Model& model, Tick tick) {
    const auto& m = model.to_state_space();
    const auto  sys = *discretize(plant, model.inner.to_state_space().Ts);

    ColVec<NX, T>                                         x{};
    ColVec<std::remove_cvref_t<decltype(m.A)>::rows(), T> xm{};
    double                                                worst = 0.0;
    double                                                size = 0.0;
    for (size_t k = 0; k < 60; ++k) {
        const ColVec<NY, T> y = sys.C * x;
        const auto          ym = m.C * xm;
        for (size_t i = 0; i < model.outputs.size(); ++i) {
            worst = std::max(worst, std::abs(static_cast<double>(y[model.outputs[i]] - ym(i, 0))));
            size = std::max(size, std::abs(static_cast<double>(y[model.outputs[i]])));
        }
        ColVec<NR, T>                                         r{};
        ColVec<std::remove_cvref_t<decltype(m.B)>::cols(), T> rm{};
        for (size_t j = 0; j < model.references.size(); ++j) {
            rm[j] = reference<T>(k, j);
            r[model.references[j]] = rm[j];
        }
        for (size_t n = 0; n < model.inner_ticks; ++n) {
            const ColVec<NU, T> u = tick(r, ColVec<NY, T>(sys.C * x), x);
            x = (sys.A * x) + (sys.B * u);
        }
        xm = (m.A * xm) + (m.B * rm);
    }
    REQUIRE(size > 1e-6);
    return worst / size;
}

/** @brief A single-loop law's tick on its output @p output. */
template<typename T, typename Law>
auto on_output(Law law, size_t output = 0) {
    return [law, output](const auto& r, const auto& y, const auto& /*x*/) mutable { return ColVec<1, T>{law.step(r[0], y[output])}; };
}

/** @brief A single-loop law's close_loop on a one-output plant against its runtime, at 1 and 4 inner periods. */
template<typename T, size_t NX, typename Inner, typename Runtime>
void check_siso(const StateSpace<NX, 1, 1, T>& plant, const Inner& inner, Runtime law) {
    static_cast<void>(law.step(T{0}, T{0})); // a PID's first tick takes no derivative: the model is of the ones after it
    const auto same = design::close_loop(plant, inner);
    const auto slow = design::close_loop(plant, inner, design::InnerTicks{4});
    REQUIRE(same.status == design::DesignStatus::ok);
    REQUIRE(slow.status == design::DesignStatus::ok);
    CHECK(static_cast<double>(slow.to_state_space().Ts) == doctest::Approx(4.0 * static_cast<double>(inner.Ts)));
    CHECK(worst_error<1>(plant, same, on_output<T>(law)) < kTol<T>);
    CHECK(worst_error<1>(plant, slow, on_output<T>(law)) < kTol<T>);
}

/** @brief The phase margin [deg] and the size of the sampled loop C·P at ω, from the two blocks. */
template<typename T, size_t NX, size_t NC>
std::pair<double, double> loop_at(const StateSpace<NX, 1, 1, T>& plant, const StateSpace<NC, 2, 1, T>& law, double w) {
    const auto            p = damp::as<double>(plant);
    const auto            c = damp::as<double>(law);
    const complex<double> z{std::cos(w * p.Ts), std::sin(w * p.Ts)};
    const auto            L = (*eval_frf(p, z))(0, 0) * (*eval_frf(c, z))(0, 1); // y enters as −C: this is −C·P
    return {std::atan2(L.imag(), L.real()) * 180.0 / std::numbers::pi, damp::abs(L)};
}

} // namespace

TEST_SUITE("close_loop") {
    TEST_CASE_TEMPLATE("the closed model of each single-loop law is its runtime ticked on the plant, the outer command held", T, double, float) {
        const auto lag = damp::as<T>(StateSpace{.A = Matrix{{-200.0}}, .B = Matrix{{400.0}}, .C = Matrix{{1.0}}});
        const T    Ts = static_cast<T>(1e-3);

        SUBCASE("PID, PI and PD, weighted, filtered and not") {
            const T    Kd = static_cast<T>(2e-4);
            const auto filtered = design::pid(design::Parallel<T>{.Kp = T{1}, .Ki = T{150}, .Kd = Kd}, Ts, design::DerivativeFilter{.Tf = 2e-3}, design::SetpointWeights{.b = 0.7, .c = 0.2});
            const auto raw = design::pid(design::Parallel<T>{.Kp = T{1}, .Ki = T{150}, .Kd = Kd}, Ts);
            const auto pi = design::pid(design::Parallel<T>{.Kp = T{1}, .Ki = T{150}}, Ts);
            const auto pd = design::pid(design::Parallel<T>{.Kp = T{1}, .Kd = Kd}, Ts, design::DerivativeFilter{.Tf = 2e-3});
            check_siso(lag, filtered, PIDController{filtered});
            check_siso(lag, raw, PIDController{raw});
            check_siso(lag, pi, PIDController{pi});
            check_siso(lag, pd, PIDController{pd});
        }
        SUBCASE("lead-lag") {
            const auto res = design::lead_lag(design::LeadLagGains<T>{.K = T{2}, .z = T{50}, .p = T{200}}, Ts);
            check_siso(lag, res, LeadLagController{res});
        }
        SUBCASE("PR") {
            const auto res = design::pr(design::PRSpec<T>{.Kp = T{1}, .Ki = T{100}, .frequency = T{50}, .bandwidth = T{5}}, Ts, design::Harmonics{1, 3});
            check_siso(lag, res, PRController{res});
        }
        SUBCASE("ADRC, first and second order") {
            const auto first = design::adrc<1>(design::ADRCGains<T>{.bandwidth = T{100}, .observer_bandwidth = T{400}, .b0 = T{400}}, Ts);
            check_siso(lag, first, ADRC{first});
            const auto inertia = damp::as<T>(StateSpace{.A = Matrix{{0.0, 1.0}, {0.0, -5.0}}, .B = Matrix{{0.0}, {300.0}}, .C = Matrix{{1.0, 0.0}}});
            const auto second = design::adrc<2>(design::ADRCGains<T>{.bandwidth = T{40}, .observer_bandwidth = T{200}, .b0 = T{300}}, Ts);
            check_siso(inertia, second, ADRC{second});
        }
        SUBCASE("Smith predictor, its delay 2.4 periods") {
            const design::FOPDT<T> model{.K = T{2}, .tau = static_cast<T>(5e-3)};
            const auto             res = design::smith_predictor(model, Ts, design::InputDelay<4>{2.4e-3}, design::SIMC{.tau_c = 4e-3});
            REQUIRE(res.success);
            const auto delayed = *discretize(lag, Ts, design::InputDelay<4>{2.4e-3});
            const auto closed = design::close_loop(lag, res, design::InputDelay<4>{2.4e-3});
            REQUIRE(closed.status == design::DesignStatus::ok);
            SmithPredictor                             law{res};
            ColVec<5, T>                               x{};
            ColVec<decltype(closed.loop.A)::rows(), T> xm{};
            double                                     worst = 0.0;
            for (size_t k = 0; k < 60; ++k) {
                const ColVec<1, T> r{reference<T>(k, 0)};
                const T            y = ColVec<1, T>(delayed.C * x)[0];
                worst = std::max(worst, std::abs(static_cast<double>(y - ColVec<1, T>(closed.loop.C * xm)[0])));
                x = (delayed.A * x) + (delayed.B * law.step(r[0], y));
                xm = (closed.loop.A * xm) + (closed.loop.B * r);
            }
            CHECK(worst < kTol<T>);
        }
    }

    TEST_CASE_TEMPLATE("the closed model of each state-space law is its runtime ticked on the plant", T, double, float) {
        const auto plant = motor<T>();
        const T    Ts = static_cast<T>(1e-3);
        const auto I2 = Matrix<2, 2, T>::identity();

        const design::LQRCost     cost{.Q = I2, .R = damp::as<T>(Matrix{{0.5}})};
        const design::KalmanNoise noise{.Q = Matrix<2, 2, T>(T{10} * I2), .R = Matrix<2, 2, T>(static_cast<T>(1e-3) * I2)};
        const design::MPCCost     mpc_cost{.Qy = I2, .Rdu = damp::as<T>(Matrix{{1.0}})};

        const auto check = [&](const auto& res, const auto& law) {
            REQUIRE(res.status == design::DesignStatus::ok);
            const auto model = design::close_loop(plant, res, design::InnerTicks{3});
            REQUIRE(model.status == design::DesignStatus::ok);
            const auto tick = [law = law](const auto& r, const auto& y, const auto& /*x: y here*/) mutable { const ColVec<1, T> u = law.step(r, y); return u; };
            CHECK(worst_error<1>(plant, model, tick) < 3.0 * kTol<T>);
        };
        SUBCASE("LQI") {
            const auto res = design::state_feedback(plant, Ts, cost, design::IntegralAction{.Q = T{100}, .outputs = {1}});
            check(res, LQI{res});
        }
        SUBCASE("LQR with TrackedOutputs") {
            const auto res = design::state_feedback(plant, Ts, cost, design::TrackedOutputs{1});
            check(res, LQR{res});
        }
        SUBCASE("LQGI") {
            const auto res = design::state_feedback(plant, Ts, cost, noise, design::IntegralAction{.Q = T{100}, .outputs = {1}});
            check(res, LQGI{res});
        }
        SUBCASE("LQG with TrackedOutputs") {
            const auto res = design::state_feedback(plant, Ts, cost, noise, design::TrackedOutputs{1});
            check(res, LQG{res});
        }
        SUBCASE("LQG with a disturbance model") {
            const auto res = design::state_feedback(plant, Ts, cost, noise, design::InputDisturbance{.outputs = {1}, .walk = T{10}});
            check(res, LQG{res});
        }
        SUBCASE("MPC on the state") {
            const auto res = design::mpc<8, 3>(plant, Ts, mpc_cost, design::TrackedOutputs{1});
            check(res, MPC{res});
        }
        SUBCASE("MPC with a filter and a disturbance model") {
            const auto res = design::mpc<8, 3>(plant, Ts, mpc_cost, noise, design::InputDisturbance{.outputs = {1}, .walk = T{10}});
            check(res, MPC{res});
        }
    }

    TEST_CASE("a filter's block is the filter's tick") {
        const auto I2 = Matrix<2, 2>::identity();
        const auto res = design::kalman(motor<double>(), 1e-3, design::KalmanNoise{.Q = 10.0 * I2, .R = 1e-3 * I2});
        REQUIRE(res.success);
        const auto        ss = res.to_state_space();
        FixedGainObserver filter{res};
        ColVec<2>         q{};
        ColVec<1>         u{};
        for (size_t k = 0; k < 20; ++k) {
            const ColVec<2> y{reference<double>(k, 0), reference<double>(k, 1)};
            filter.predict(u);
            filter.update(y);
            u = ColVec{reference<double>(k, 2)};
            const ColVec<3> in{u[0], y[0], y[1]};
            const ColVec<2> xhat = (ss.C * q) + (ss.D * in);
            CHECK(xhat[0] == doctest::Approx(filter.state()[0]));
            CHECK(xhat[1] == doctest::Approx(filter.state()[1]));
            q = (ss.A * q) + (ss.B * in);
        }
    }

    TEST_CASE("a digital filter's block is its difference equation") {
        const auto run = [](const auto& ss, auto runtime) {
            ColVec<std::remove_cvref_t<decltype(ss.A)>::rows()> xs{};
            for (size_t k = 0; k < 30; ++k) {
                const ColVec<1> u{reference<double>(k, 0)};
                const ColVec<1> y = (ss.C * xs) + (ss.D * u);
                CHECK(y[0] == doctest::Approx(runtime(u[0])).epsilon(1e-9));
                xs = (ss.A * xs) + (ss.B * u);
            }
        };
        const auto lp = design::lowpass<3>({.cutoff = 50.0}, 1e-3);
        const auto sos = design::highpass<4>({.cutoff = 50.0}, 1e-3);
        const auto fir = design::fir<8>({.taps = 5, .cutoff = 100.0}, 1e-3);
        const auto svf = design::state_variable_filter({.corner = 16.0}, 1e-3);
        REQUIRE(lp.success);
        REQUIRE(sos.success);
        REQUIRE(fir.success);
        REQUIRE(svf.success);
        run(lp.to_state_space(), [f = LowPass{lp}](double u) mutable { return f.step(u); });
        run(sos.to_state_space(), [f = BiquadCascade{sos}](double u) mutable { return f.step(u); });
        run(fir.to_state_space(), [f = FirFilter{fir}](double u) mutable { return f.step(u); });
        run(*select(svf.to_state_space(), 0, 0), [f = StateVariableFilter<1, double>{svf}](double u) mutable { return f.step(ColVec{u})[0].x; });
    }

    TEST_CASE("a filter's block is at its design's Ts, in either scalar") {
        const double Ts = 1e-3;
        const auto   check = [Ts](const auto& res) {
            REQUIRE(res.success);
            CHECK(res.to_state_space().Ts == Ts);
            CHECK(damp::as<float>(res).to_state_space().Ts == static_cast<float>(Ts));
        };
        check(design::highpass_1st({.cutoff = 5.0}, Ts));
        check(design::notch({.center = 50.0, .Q = 5.0}, Ts));
        check(design::highpass<4>({.cutoff = 50.0}, Ts));
        check(design::second_order_sections(*fractional_delay<3>(2.6e-3, Ts), Ts));
        check(design::lowpass<3>({.cutoff = 50.0}, Ts));
        check(design::fir<8>({.taps = 5, .cutoff = 100.0}, Ts));
        CHECK(design::highpass<4>({.cutoff = 50.0}, 0.0).to_state_space().A(0, 0) == 0.0); // a failed design's block is zeros
    }

    TEST_CASE_TEMPLATE("DrivenReferences and OuterOutputs select the channels, and a wrong index is refused", T, double, float) {
        // Two coupled lags under an LQI on both outputs: two references.
        const auto plant = damp::as<T>(StateSpace{.A = Matrix{{-20.0, 5.0}, {0.0, -10.0}}, .B = Matrix{{20.0, 0.0}, {3.0, 10.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}});
        const auto I2 = Matrix<2, 2, T>::identity();
        const auto res = design::state_feedback(plant, static_cast<T>(0.01), design::LQRCost{.Q = I2, .R = I2}, design::IntegralAction{.Q = Matrix<2, 2, T>(T{50} * I2)});
        REQUIRE(res.success);
        const auto tick = [law = LQI{res}](const auto& r, const auto& /*y*/, const auto& x) mutable { return law.step(r, x); };

        CHECK(worst_error<2>(plant, design::close_loop(plant, res), tick) < kTol<T>);

        const auto picked = design::close_loop(plant, res, design::DrivenReferences{1}, design::OuterOutputs{0}, design::InnerTicks{5});
        REQUIRE(picked.status == design::DesignStatus::ok);
        static_assert(decltype(picked.loop.B)::cols() == 1 && decltype(picked.loop.C)::rows() == 1);
        CHECK(worst_error<2>(plant, picked, tick) < kTol<T>);

        const auto swapped = design::close_loop(plant, res, design::DrivenReferences{1, 0}, design::OuterOutputs{.outputs = {1, 0}});
        REQUIRE(swapped.success);
        CHECK(worst_error<2>(plant, swapped, tick) < kTol<T>);

        CHECK(design::close_loop(plant, res, design::DrivenReferences{2}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::close_loop(plant, res, design::DrivenReferences{1, 1}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::close_loop(plant, res, design::OuterOutputs{2}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::close_loop(motor<T>(), current_pi<T>(), design::InnerOutputs{2}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::close_loop(plant, res, design::InnerTicks{0}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("an outer PID designed on the closed inner loop has its crossover and margin, and holds its reference on the real cascade", T, double, float) {
        constexpr auto kPlant = motor<T>();
        constexpr auto kInner = design::close_loop(kPlant, current_pi<T>(), design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
        static_assert(kInner.success);
        static_assert(design::PlantModel<std::remove_cv_t<decltype(kInner)>>);
        constexpr double kFit = std::is_same_v<T, float> ? 1e-2 : 1e-9;

        for (const PIDMode mode : {PIDMode::PI, PIDMode::PID}) {
            const auto outer = design::pid(kInner, design::LoopShape{.crossover = 300.0, .phase_margin = 60.0, .mode = mode}, design::DerivativeFilter{.Tf = 5e-4});
            REQUIRE(outer.status == design::DesignStatus::ok);
            CHECK(static_cast<double>(outer.Ts) == doctest::Approx(1e-3));
            const auto [margin, size] = loop_at(kInner.to_state_space(), outer.to_state_space(), 300.0);
            CHECK(size == doctest::Approx(1.0).epsilon(kFit));
            CHECK(margin == doctest::Approx(60.0).epsilon(kFit));

            // The cascade on the plant against the model, then ω at its reference.
            const auto    sys = *discretize(kPlant, kTs<T>);
            const auto&   m = kInner.to_state_space();
            PIDController speed{outer};
            PIDController current{current_pi<T>()};
            PIDController on_model{outer};
            ColVec<2, T>  x{};
            ColVec<4, T>  xm{};
            double        worst = 0.0;
            double        peak = 0.0;
            for (size_t k = 0; k < 400; ++k) {
                const T i_ref = speed.step(T{1}, x[1]);
                const T on = on_model.step(T{1}, ColVec<1, T>(m.C * xm)[0]);
                for (size_t n = 0; n < 10; ++n) {
                    x = (sys.A * x) + (sys.B * current.step(i_ref, x[0]));
                }
                xm = (m.A * xm) + (m.B * on);
                worst = std::max(worst, std::abs(static_cast<double>(x[1] - ColVec<1, T>(m.C * xm)[0])));
                peak = std::max(peak, static_cast<double>(x[1]));
            }
            CHECK(worst < 2.0 * kTol<T>);
            CHECK(static_cast<double>(x[1]) == doctest::Approx(1.0).epsilon(1e-2));
            CHECK(peak < 1.4);
        }
    }

    TEST_CASE("setpoint weights, a reverse-acting loop, Poles and the refusals of the discrete form") {
        const auto inner = design::close_loop(motor<double>(), current_pi<double>(), design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
        const auto one = design::pid(inner, design::LoopShape{.crossover = 100.0, .mode = PIDMode::PI});
        const auto weighted = design::pid(inner, design::LoopShape{.crossover = 100.0, .mode = PIDMode::PI}, design::SetpointWeights{.b = 0.3});
        REQUIRE(one.success);
        REQUIRE(weighted.success);
        CHECK(weighted.gains.Kp > one.gains.Kp); // the crossover raised for the reference's bandwidth

        auto reverse = inner.to_state_space();
        reverse.C = -1.0 * reverse.C;
        const auto flipped = design::pid(reverse, design::LoopShape{.crossover = 100.0, .mode = PIDMode::PI});
        REQUIRE(flipped.success);
        CHECK(flipped.gains.Kp == doctest::Approx(-one.gains.Kp));

        // At a fast period the sampled fit is the continuous one.
        const StateSpace lag{.A = Matrix{{-10.0}}, .B = Matrix{{20.0}}, .C = Matrix{{1.0}}};
        const auto       c = design::pid(lag, 1e-6, design::LoopShape{.crossover = 50.0, .phase_margin = 120.0}, design::DerivativeFilter{.Tf = 1e-3});
        const auto       d = design::pid(*discretize(lag, 1e-6), design::LoopShape{.crossover = 50.0, .phase_margin = 120.0}, design::DerivativeFilter{.Tf = 1e-3});
        REQUIRE(c.success);
        REQUIRE(d.success);
        CHECK(d.gains.Kp == doctest::Approx(c.gains.Kp).epsilon(1e-3));
        CHECK(d.gains.Ki == doctest::Approx(c.gains.Ki).epsilon(1e-3));
        CHECK(d.gains.Kd == doctest::Approx(c.gains.Kd).epsilon(1e-3));

        // Poles on the sampled plant are Poles on the continuous one at its Ts.
        const auto pc = design::pid(lag, 1e-3, design::Poles{-60.0, -80.0});
        const auto pd = design::pid(*discretize(lag, 1e-3), design::Poles{-60.0, -80.0});
        REQUIRE(pd.success);
        CHECK(pd.gains.Kp == doctest::Approx(pc.gains.Kp));
        CHECK(pd.gains.Ki == doctest::Approx(pc.gains.Ki));

        CHECK(design::pid(lag, design::LoopShape{.crossover = 50.0}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::pid(*discretize(lag, 1e-2), design::LoopShape{.crossover = 400.0}).status == design::DesignStatus::invalid_parameter); // past Nyquist, 314 rad/s
        const auto refused = design::close_loop(motor<double>(), current_pi<double>(), design::InnerOutputs{7}, design::OuterOutputs{1});
        CHECK(design::pid(refused, design::LoopShape{.crossover = 50.0}).status == design::DesignStatus::bad_index_lists); // the model's own status
    }

    TEST_CASE_TEMPLATE("an outer PID leaves a mode its reading does not show, unless it grows", T, double, float) {
        const auto speed_model = [](const auto& plant) {
            return design::close_loop(plant, current_pi<T>(), design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
        };
        const auto same = [](const auto& a, const auto& b) {
            constexpr double tol = std::is_same_v<T, float> ? 1e-2 : 1e-6;
            CHECK(static_cast<double>(a.gains.Kp) == doctest::Approx(static_cast<double>(b.gains.Kp)).epsilon(tol));
            CHECK(static_cast<double>(a.gains.Ki) == doctest::Approx(static_cast<double>(b.gains.Ki)).epsilon(tol));
        };
        const auto alone = speed_model(motor<T>());
        for (const T growth : {T{0}, static_cast<T>(-0.5), static_cast<T>(0.5)}) { // the angle integrates, leaks, or grows
            CAPTURE(growth);
            auto servo = motor<T, 3>();
            servo.A(2, 2) = growth;
            const auto inner = speed_model(servo);
            REQUIRE(inner.status == design::DesignStatus::ok); // left to the outer law, which may read it
            // The same plant with every state a mix of the three.
            const T                      c = static_cast<T>(0.8);
            const T                      s = static_cast<T>(0.6);
            const Matrix<3, 3, T>        mix = Matrix<3, 3, T>{{c, T{0}, -s}, {T{0}, T{1}, T{0}}, {s, T{0}, c}} * Matrix<3, 3, T>{{T{1}, T{0}, T{0}}, {T{0}, c, -s}, {T{0}, s, c}};
            const StateSpace<3, 1, 1, T> shaft{.A = servo.A, .B = servo.B, .C = {{T{0}, T{1}, T{0}}}};
            const StateSpace<3, 1, 1, T> mixed{.A = mix * shaft.A * mix.transpose(), .B = mix * shaft.B, .C = shaft.C * mix.transpose()};
            for (const double wc : {20.0, 200.0, 400.0}) {
                CAPTURE(wc);
                const auto rule = design::LoopShape{.crossover = wc, .mode = PIDMode::PI};
                const auto outer = design::pid(inner, rule);
                const auto two = design::pid(alone, rule);
                REQUIRE(two.status == design::DesignStatus::ok);
                CHECK(outer.status == ((growth > T{0}) ? design::DesignStatus::not_stabilizable : design::DesignStatus::ok));
                if (growth <= T{0}) {
                    same(outer, two);
                }
            }
            // The continuous form, from the voltage to the speed.
            const StateSpace<2, 1, 1, T> two_state{.A = motor<T>().A, .B = motor<T>().B, .C = {{T{0}, T{1}}}};
            const auto                   rule = design::LoopShape{.crossover = 100.0, .mode = PIDMode::PI};
            const auto                   two = design::pid(two_state, static_cast<T>(1e-3F), rule);
            REQUIRE(two.status == design::DesignStatus::ok);
            for (const auto& plant : {shaft, mixed}) {
                const auto outer = design::pid(plant, static_cast<T>(1e-3F), rule);
                CHECK(outer.status == ((growth > T{0}) ? design::DesignStatus::not_stabilizable : design::DesignStatus::ok));
                if (growth <= T{0}) {
                    same(outer, two);
                }
            }
        }
        // A mode the reading shows is the law's to hold, and so is a loop unstable on what it reads.
        const auto unstable = damp::as<T>(StateSpace{.A = Matrix{{0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}, {0.0}}, .C = Matrix{{1.0, 0.0, 0.0}}});
        CHECK(design::pid(unstable, static_cast<T>(1e-3F), design::LoopShape{.crossover = 10.0, .mode = PIDMode::P}).status != design::DesignStatus::ok);
        CHECK(design::pid(*discretize(unstable, static_cast<T>(1e-3F)), design::LoopShape{.crossover = 10.0, .mode = PIDMode::P}).status != design::DesignStatus::ok);
        CHECK(design::pid(unstable, static_cast<T>(1e-3F), design::LoopShape{.crossover = 10.0, .mode = PIDMode::PD}).status == design::DesignStatus::ok);
        CHECK(design::pid(*discretize(unstable, static_cast<T>(1e-3F)), design::LoopShape{.crossover = 10.0, .mode = PIDMode::PD}).status == design::DesignStatus::ok);
    }

    TEST_CASE("a slow loop at a short period is not refused in float, where one period barely moves the angle") {
        const StateSpace<2, 1, 1, float> inertia{.A = {{0.0F, 1.0F}, {0.0F, 0.0F}}, .B = {{0.0F}, {1.0F}}, .C = {{1.0F, 0.0F}}};
        const auto                       pd = design::pid(design::Parallel<float>{.Kp = 100.0F, .Kd = 20.0F}, 1e-5F, design::DerivativeFilter{.Tf = 1e-2F}); // 10 rad/s
        CHECK(design::close_loop(inertia, pd).status == design::DesignStatus::ok);
    }

    TEST_CASE_TEMPLATE("an outer LQGI and MPC take the model, and hold the speed on the real cascade", T, double, float) {
        const auto plant = motor<T>();
        const auto inner = design::close_loop(plant, current_pi<T>(), design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
        REQUIRE(inner.success);
        const auto                I4 = Matrix<4, 4, T>::identity();
        const design::KalmanNoise noise{.Q = Matrix<4, 4, T>(static_cast<T>(1e-2) * I4), .R = static_cast<T>(1e-4)};
        const auto                run = [&](auto outer) {
            const auto    sys = *discretize(plant, kTs<T>);
            PIDController current{current_pi<T>()};
            ColVec<2, T>  x{};
            for (size_t k = 0; k < 1500; ++k) {
                const T i_ref = static_cast<T>(outer.step(ColVec<1, T>{T{1}}, ColVec<1, T>{x[1]}));
                for (size_t n = 0; n < 10; ++n) {
                    x = (sys.A * x) + (sys.B * current.step(i_ref, x[0]));
                }
            }
            return static_cast<double>(x[1]);
        };
        Matrix<4, 4, T> Q{};
        Q(1, 1) = T{1};
        const auto lqgi = design::state_feedback(inner, design::LQRCost{.Q = Q, .R = T{1}}, noise, design::IntegralAction{.Q = T{100}});
        REQUIRE(lqgi.status == design::DesignStatus::ok);
        CHECK(run(LQGI{lqgi}) == doctest::Approx(1.0).epsilon(1e-2));

        const auto mpc = design::mpc<10, 3>(inner, design::MPCCost{.Qy = T{1}, .Rdu = T{1}}, noise, design::InputDisturbance{.walk = static_cast<T>(1e-2)});
        REQUIRE(mpc.status == design::DesignStatus::ok);
        CHECK(run(MPC{mpc}) == doctest::Approx(1.0).epsilon(1e-2));

        // A closed loop is the plant of the next one.
        const auto speed = design::pid(inner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
        CHECK(design::close_loop(inner, speed).status == design::DesignStatus::ok);
    }

    TEST_CASE_TEMPLATE("an inner loop that is not stable is refused, a mode it does not read is left to the outer law", T, double, float) {
        const auto plant = motor<T>();
        const auto p_law = [](T Kp) { return design::pid(design::Parallel<T>{.Kp = Kp}, kTs<T>); };
        CHECK(design::close_loop(plant, p_law(T{50}), design::InnerOutputs{0}).status == design::DesignStatus::not_stabilizable);
        CHECK(design::close_loop(plant, p_law(T{-5}), design::InnerOutputs{0}).status == design::DesignStatus::not_stabilizable);

        // The angle integrates outside the current loop.
        const auto servo = motor<T, 3>();
        const auto outer = design::close_loop(servo, current_pi<T>(), design::InnerOutputs{0}, design::OuterOutputs{2}, design::InnerTicks{10});
        REQUIRE(outer.status == design::DesignStatus::ok);
        CHECK(worst_error<1>(servo, outer, on_output<T>(PIDController{current_pi<T>()})) < 5.0 * kTol<T>);
        CHECK(design::pid(outer, design::LoopShape{.crossover = 50.0, .mode = PIDMode::PD}).status == design::DesignStatus::ok);
        // A law that reads it has to hold it.
        CHECK(design::close_loop(servo, p_law(T{-1}), design::InnerOutputs{2}).status == design::DesignStatus::not_stabilizable);

        // A failed inner design, another period, a feedthrough.
        CHECK(design::close_loop(plant, design::pid(design::Parallel<T>{.Kp = T{1}}, T{0}), design::InnerOutputs{0}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::close_loop(*discretize(plant, static_cast<T>(2e-4)), current_pi<T>(), design::InnerOutputs{0}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::close_loop(*discretize(plant, kTs<T>), current_pi<T>(), design::InnerOutputs{0}).status == design::DesignStatus::ok);
        auto through = plant;
        through.D(0, 0) = T{1};
        CHECK(design::close_loop(through, current_pi<T>(), design::InnerOutputs{0}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("the plant's delay is in the model of a law designed with it") {
        const auto plant = motor<double>();
        const auto cost = design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.5};
        const auto res = design::state_feedback(plant, 1e-3, cost, design::IntegralAction{.Q = 100.0, .outputs = {1}}, design::InputDelay<2>{1.5e-3});
        REQUIRE(res.success);
        const auto model = design::close_loop(plant, res, design::InputDelay<2>{1.5e-3});
        REQUIRE(model.status == design::DesignStatus::ok);

        const auto delayed = *discretize(plant, 1e-3, design::InputDelay<2>{1.5e-3});
        LQI        law{res};
        ColVec<4>  x{};
        ColVec<5>  xm{};
        for (size_t k = 0; k < 60; ++k) {
            const ColVec<1> r{reference<double>(k, 0)};
            CHECK(x[1] == doctest::Approx((model.loop.C * xm)[1]).epsilon(1e-9));
            x = (delayed.A * x) + (delayed.B * ColVec<1>{law.step(r, ColVec<2>{x[0], x[1]})});
            xm = (model.loop.A * xm) + (model.loop.B * r);
        }
    }

    TEST_CASE("about an operating point the model carries the point, and an outer law on it is absolute") {
        // ẋ = −x + x³/4 + u rests at x = 1, u = 3/4; its sensor reads 2x.
        const auto f = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec<1>{-x[0] + (0.25 * x[0] * x[0] * x[0]) + u[0]}; };
        const auto h = [](const ColVec<1>& x, const ColVec<1>& /*u*/) { return ColVec<1>{2.0 * x[0]}; };
        const auto plant = design::linearize(f, h, design::OperatingPoint{.x = ColVec{1.0}, .u = ColVec{0.75}});
        REQUIRE(plant.success);
        const auto lqi = design::state_feedback(plant, 0.01, design::LQRCost{.Q = 1.0, .R = 0.1}, design::IntegralAction{.Q = 50.0});
        REQUIRE(lqi.success);
        const auto model = design::close_loop(plant, lqi);
        REQUIRE(model.status == design::DesignStatus::ok);
        static_assert(decltype(model)::about_point);
        CHECK(model.operating_point.x[0] == doctest::Approx(1.0));
        CHECK(model.operating_point.u[0] == doctest::Approx(2.0)); // r, in y's units
        CHECK(model.operating_point.y[0] == doctest::Approx(2.0));

        // A PI knows no point: it rests with I = u_op, at r = y_op. A P rests with 1·(r − 2) = 0.75.
        const auto on_pi = design::close_loop(plant, design::pid(design::Parallel{.Kp = 1.0, .Ki = 5.0}, 0.01));
        REQUIRE(on_pi.status == design::DesignStatus::ok);
        CHECK(on_pi.operating_point.u[0] == doctest::Approx(2.0));
        CHECK(on_pi.operating_point.x[1] == doctest::Approx(0.75));
        CHECK(design::close_loop(plant, design::pid(design::Parallel{.Kp = 1.0}, 0.01)).operating_point.u[0] == doctest::Approx(2.75));

        // design::pid takes the linearization as its StateSpace, with Ts.
        const auto tuned = design::pid(plant, 0.01, design::LoopShape{.crossover = 5.0, .mode = PIDMode::PI});
        REQUIRE(tuned.success);
        CHECK(tuned.gains.Kp == design::pid(plant.to_state_space(), 0.01, design::LoopShape{.crossover = 5.0, .mode = PIDMode::PI}).gains.Kp);
        const auto moving = design::linearize(f, h, design::OperatingPoint{.x = ColVec{1.0}, .u = ColVec{0.0}});
        CHECK(design::pid(moving, 0.01, design::LoopShape{.crossover = 5.0, .mode = PIDMode::PI}).status == design::DesignStatus::not_at_rest);
        CHECK(design::close_loop(moving, design::pid(design::Parallel{.Kp = 1.0}, 0.01)).status == design::DesignStatus::not_at_rest);

        // An outer LQG at the point commands the point.
        const auto I3 = Matrix<3, 3>::identity();
        const auto outer = design::state_feedback(on_pi, design::LQRCost{.Q = I3, .R = 1.0}, design::KalmanNoise{.Q = I3, .R = 1.0}, design::TrackedOutputs{});
        REQUIRE(outer.status == design::DesignStatus::ok);
        LQG law{outer};
        CHECK(law.step(ColVec{2.0}, ColVec{2.0}) == doctest::Approx(2.0));
    }

    TEST_CASE_TEMPLATE("a PID or a Smith predictor designed about a point carries it, and the model is its absolute tick on the plant", T, double, float) {
        // ẋ = −x + x³/4 + u rests at x = 1, u = 3/4; its sensor reads 2x: about the point, 8/(4s + 1), here behind three periods.
        const auto f = [](const ColVec<1, T>& x, const ColVec<1, T>& u) { return ColVec<1, T>{-x[0] + (static_cast<T>(0.25) * x[0] * x[0] * x[0]) + u[0]}; };
        const auto h = [](const ColVec<1, T>& x, const ColVec<1, T>& /*u*/) { return ColVec<1, T>{T{2} * x[0]}; };
        const auto plant = design::linearize(f, h, design::OperatingPoint{.x = ColVec<1, T>{T{1}}, .u = ColVec<1, T>{static_cast<T>(0.75)}});
        REQUIRE(plant.success);
        const T                      Ts = static_cast<T>(0.05);
        const auto                   delay = design::InputDelay<4, T>{static_cast<T>(0.15)};
        const design::OperatingPoint point{.x = {}, .u = {static_cast<T>(0.75)}, .y = {T{2}}};
        const design::FOPDT<T>       fopdt{.K = T{8}, .tau = T{4}};
        const auto                   smith = design::smith_predictor(fopdt, Ts, delay, design::SIMC{.tau_c = T{1}}, point);
        const auto                   hand = design::smith_predictor(fopdt, Ts, delay, design::SIMC{.tau_c = T{1}});
        REQUIRE(smith.success);

        const auto model = design::close_loop(plant, smith, delay);
        const auto deviations = design::close_loop(plant.to_state_space(), hand, delay);
        REQUIRE(model.status == design::DesignStatus::ok);
        REQUIRE(deviations.status == design::DesignStatus::ok);
        static_assert(decltype(model)::about_point && !decltype(deviations)::about_point);
        CHECK(model.loop.A == deviations.loop.A);
        CHECK(static_cast<double>(model.operating_point.x[0]) == doctest::Approx(1.0));
        CHECK(static_cast<double>(model.operating_point.u[0]) == doctest::Approx(2.0)); // r = y_op
        CHECK(static_cast<double>(model.operating_point.y[0]) == doctest::Approx(2.0));

        // The predictor ticks in absolute units on the plant at its point; the model, in deviations from its own.
        const auto                                sampled = *discretize(plant.to_state_space(), Ts, delay);
        const auto&                               op = model.operating_point;
        ColVec<decltype(sampled.A)::rows(), T>    x{};
        ColVec<decltype(model.loop.A)::rows(), T> xm = op.x; // at rest at the point
        SmithPredictor                            law{smith};
        double                                    worst = 0.0;
        for (size_t k = 0; k < 120; ++k) {
            const T r = op.u[0] + ((k < 60) ? static_cast<T>(0.5) : static_cast<T>(-0.25));
            const T y = op.y[0] + ColVec<1, T>(sampled.C * x)[0];
            worst = std::max(worst, std::abs(static_cast<double>(y - (op.y[0] + ColVec<1, T>(model.loop.C * (xm - op.x))[0]))));
            x = (sampled.A * x) + (sampled.B * ColVec<1, T>{law.step(r, y) - static_cast<T>(0.75)});
            xm = op.x + (model.loop.A * (xm - op.x)) + (model.loop.B * ColVec<1, T>{r - op.u[0]});
        }
        CHECK(worst < kTol<T>);

        // An outer design on the model is the hand-offset one's: the same loop about the point, its estimate the deviations' plus the point.
        const auto cascade = [&](const auto& outer_res, auto outer, const auto& hand_res, auto hand_outer) {
            REQUIRE(outer_res.status == design::DesignStatus::ok);
            REQUIRE(hand_res.status == design::DesignStatus::ok);
            SmithPredictor                         inner{smith};
            SmithPredictor                         hand_inner{hand};
            ColVec<decltype(sampled.A)::rows(), T> xp{};
            ColVec<decltype(sampled.A)::rows(), T> xh{};
            double                                 apart = 0.0;
            for (size_t k = 0; k < 200; ++k) {
                const T dr = (k < 10) ? T{0} : static_cast<T>(0.5); // at rest at the point first, then a step
                const T yp = T{2} + ColVec<1, T>(sampled.C * xp)[0];
                const T yh = ColVec<1, T>(sampled.C * xh)[0];
                const T up = inner.step(outer.step(T{2} + dr, yp), yp);
                const T uh = hand_inner.step(hand_outer.step(dr, yh), yh);
                apart = std::max(apart, std::abs(static_cast<double>(up - static_cast<T>(0.75) - uh)));
                if constexpr (requires { outer.state_estimate(); }) {
                    for (size_t i = 0; i < op.x.rows(); ++i) {
                        apart = std::max(apart, std::abs(static_cast<double>(outer.state_estimate()[i] - op.x[i] - hand_outer.state_estimate()[i])));
                    }
                }
                xp = (sampled.A * xp) + (sampled.B * ColVec<1, T>{up - static_cast<T>(0.75)});
                xh = (sampled.A * xh) + (sampled.B * ColVec<1, T>{uh});
            }
            CHECK(apart < kTol<T>);
            CHECK(std::abs(static_cast<double>(ColVec<1, T>(sampled.C * xp)[0])) > 0.1); // the step moved it
        };
        const design::LoopShape<T> shape{.crossover = static_cast<T>(1.2), .mode = PIDMode::PI};
        const auto                 outer_pi = design::pid(model, shape);
        const auto                 hand_pi = design::pid(deviations, shape);
        cascade(outer_pi, PIDController{outer_pi}, hand_pi, PIDController{hand_pi});
        const auto cost = design::LQRCost{.Q = decltype(model.loop.A)::identity(), .R = Matrix<1, 1, T>::identity()};
        const auto noise = design::KalmanNoise{.Q = decltype(model.loop.A)::identity(), .R = Matrix<1, 1, T>::identity()};
        const auto outer_lqg = design::state_feedback(model, cost, noise, design::TrackedOutputs{});
        const auto hand_lqg = design::state_feedback(deviations, cost, noise, design::TrackedOutputs{});
        cascade(outer_lqg, LQG{outer_lqg}, hand_lqg, LQG{hand_lqg});
        // The Smith's block is in deviations, so its states rest at 0.
        for (size_t i = decltype(sampled.A)::rows(); i < op.x.rows(); ++i) {
            CHECK(op.x[i] == T{0});
        }

        // A PID designed on the linearization is about its point too: at rest its integrator is 0, and r = y_op.
        const auto tuned = design::pid(plant, Ts, design::LoopShape{.crossover = T{1}, .mode = PIDMode::PI});
        static_assert(decltype(tuned)::kPoint);
        const auto on_pid = design::close_loop(plant, tuned);
        REQUIRE(on_pid.status == design::DesignStatus::ok);
        CHECK(static_cast<double>(on_pid.operating_point.u[0]) == doctest::Approx(2.0));
        CHECK(on_pid.operating_point.x[1] == T{0});

        // A point other than the plant's is refused.
        const auto elsewhere = design::smith_predictor(fopdt, Ts, delay, design::SIMC{.tau_c = T{1}}, design::OperatingPoint{.x = {}, .u = {static_cast<T>(0.75)}, .y = {T{3}}});
        CHECK(design::close_loop(plant, elsewhere, delay).status == design::DesignStatus::invalid_parameter);
    }

    // [i; ω] of a motor with a drag ω²/2, at rest at i = 1/2, ω = 10, v = 3/4; its sensors read [ω; i].
    constexpr auto kDragged = [](const auto& x, const auto& u) {
        using T = std::remove_cvref_t<decltype(x[0])>;
        return ColVec<2, T>{(T{-500} * x[0]) - (T{50} * x[1]) + (T{1000} * u[0]), (T{100} * x[0]) - (static_cast<T>(0.5) * x[1] * x[1])};
    };

    TEST_CASE_TEMPLATE("a law on the measured state designed about no point rests at the point's states, not its outputs", T, double, float) {
        // One output, two states: the law reads more than y holds. Evaluated at compile time, where a read past y does not compile.
        constexpr auto speed = [](const auto& x, const auto& /*u*/) { return ColVec<1, std::remove_cvref_t<decltype(x[0])>>{x[1]}; };
        constexpr auto plant = design::linearize(kDragged, speed, design::OperatingPoint{.x = ColVec<2, T>{T{0.5}, T{10}}, .u = ColVec<1, T>{T{0.75}}});
        static_assert(plant.success);
        constexpr auto lqi = design::state_feedback(
            plant.to_state_space(), kTs<T> * T{10}, design::LQRCost{.Q = Matrix<2, 2, T>::identity(), .R = Matrix<1, 1, T>::identity()}, design::IntegralAction{.Q = T{50}}
        );
        static_assert(lqi.success);
        constexpr auto model = design::close_loop(plant, lqi);
        static_assert(model.status == design::DesignStatus::ok);
        constexpr auto op = model.operating_point;
        CHECK(static_cast<double>(op.x[0]) == doctest::Approx(0.5));
        CHECK(static_cast<double>(op.x[1]) == doctest::Approx(10.0));
        CHECK(static_cast<double>(op.u[0]) == doctest::Approx(10.0)); // r = y_op, as the integrator holds still
        // The law's block at rest there: its integrator stays and it commands u_op.
        const auto         law = lqi.to_state_space();
        const ColVec<1, T> xi{op.x[2]};
        const ColVec<3, T> read{op.u[0], op.x[0], op.x[1]};
        const ColVec<1, T> next = (law.A * xi) + (law.B * read);
        const ColVec<1, T> u = (law.C * xi) + (law.D * read);
        CHECK(static_cast<double>(next[0]) == doctest::Approx(static_cast<double>(xi[0])).epsilon(1e-4));
        CHECK(static_cast<double>(u[0]) == doctest::Approx(0.75).epsilon(1e-4));
    }

    TEST_CASE_TEMPLATE("an inner law designed about the point of a part of the plant, or about another point", T, double, float) {
        constexpr auto sensors = [](const auto& x, const auto& /*u*/) { return ColVec<2, std::remove_cvref_t<decltype(x[0])>>{x[1], x[0]}; };
        constexpr auto plant = design::linearize(kDragged, sensors, design::OperatingPoint{.x = ColVec<2, T>{T{0.5}, T{10}}, .u = ColVec<1, T>{T{0.75}}});
        // The winding alone, the speed held at 10.
        constexpr auto winding = [](const auto& x, const auto& u) {
            using S = std::remove_cvref_t<decltype(x[0])>;
            return ColVec<1, S>{(S{-500} * x[0]) - S{500} + (S{1000} * u[0])};
        };
        constexpr auto current = [](const auto& x, const auto& /*u*/) { return ColVec<1, std::remove_cvref_t<decltype(x[0])>>{x[0]}; };
        constexpr auto about = [=](T i, T v) {
            const auto     part = design::linearize(winding, current, design::OperatingPoint{.x = ColVec<1, T>{i}, .u = ColVec<1, T>{v}});
            constexpr auto one = Matrix<1, 1, T>::identity();
            return design::state_feedback(
                part, kTs<T>, design::LQRCost{.Q = one, .R = one}, design::IntegralAction{.Q = T{1000}}, design::KalmanNoise{.Q = one, .R = Matrix<1, 1, T>{{static_cast<T>(1e-4)}}}
            );
        };
        constexpr auto here = about(T{0.5}, T{0.75});
        static_assert(here.success);
        constexpr auto model = design::close_loop(plant, here, design::InnerOutputs{1}, design::OuterOutputs{0}, design::InnerTicks{10});
        static_assert(model.status == design::DesignStatus::ok);
        CHECK(static_cast<double>(model.operating_point.u[0]) == doctest::Approx(0.5)); // the current's reference
        CHECK(static_cast<double>(model.operating_point.y[0]) == doctest::Approx(10.0));
        CHECK(static_cast<double>(model.operating_point.x[1]) == doctest::Approx(10.0));

        // One point in two scalars is one point.
        CHECK(design::close_loop(plant, damp::as<float>(here), design::InnerOutputs{1}).status == design::DesignStatus::ok);

        constexpr auto there = about(T{0.25}, T{0.625});
        static_assert(there.success);
        CHECK(design::close_loop(plant, there, design::InnerOutputs{1}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("an inner law's point goes to the outputs it reads, on a plant that carries none") {
        const auto I2 = Matrix<2, 2>::identity();
        const auto plant = motor<double>();
        // The same motor with its sensors listed the other way round, at rest at [i; ω] = [0.2; 10].
        auto swapped = plant;
        swapped.C = Matrix{{0.0, 1.0}, {1.0, 0.0}};
        const auto inner = design::state_feedback(
            swapped, 1e-3, design::LQRCost{.Q = I2, .R = 1.0}, design::IntegralAction{.Q = 50.0, .outputs = {0}}, design::KalmanNoise{.Q = I2, .R = I2},
            design::OperatingPoint{.x = ColVec{0.2, 10.0}, .u = ColVec{0.6}}
        );
        REQUIRE(inner.status == design::DesignStatus::ok);
        const auto model = design::close_loop(plant, inner, design::InnerOutputs{1, 0});
        REQUIRE(model.status == design::DesignStatus::ok);
        CHECK(model.operating_point.u[0] == doctest::Approx(10.0)); // the speed's reference
        CHECK(model.operating_point.y[0] == doctest::Approx(0.2));
        CHECK(model.operating_point.y[1] == doctest::Approx(10.0));
    }

    TEST_CASE("a plant whose sample time is not finite is refused") {
        auto plant = motor<double>();
        for (const double Ts : {test::runtime_nan(), test::runtime_inf()}) {
            plant.Ts = Ts;
            CHECK(design::close_loop(plant, current_pi<double>(), design::InnerOutputs{0}).status == design::DesignStatus::invalid_sample_time);
        }
    }

    TEST_CASE("a failed design's block is the zero system at its Ts, in every family") {
        const auto check = [](auto res) {
            REQUIRE(res.success);
            res.success = false;
            const auto law = res.to_state_space();
            CHECK(law.Ts == res.Ts);
            CHECK(law.A.norm() + law.B.norm() + law.C.norm() + law.D.norm() == 0.0);
        };
        check(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, 1e-3));
        check(design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 48.0, .bandwidth = 10.0}, 1e-3));
        check(design::lead_lag({.phase_boost = 35.0, .crossover = 20.0, .dc_gain_boost = 10.0}, 1e-3));
        check(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 1.0}, 0.05, design::InputDelay<8>{0.2}));
    }

    TEST_CASE("the model converts to float") {
        constexpr auto kModel = design::close_loop(motor<double>(), current_pi<double>(), design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
        constexpr auto kFloat = kModel.as<float>();
        static_assert(kFloat.success && kFloat.inner_ticks == 10 && kFloat.outputs[0] == 1);
        CHECK(static_cast<double>(kFloat.loop.A(1, 1)) == doctest::Approx(kModel.loop.A(1, 1)));
    }
}
