// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {

/// Double integrator ÿ = b·u + d, advanced exactly over one period of held u.
struct DoubleIntegrator {
    double b{1.0};
    double d{0.0};
    double y{0.0};
    double v{0.0};

    void step(double u, double Ts) {
        const double a = (b * u) + d;
        y += (v * Ts) + (0.5 * a * Ts * Ts);
        v += a * Ts;
    }
};

/// The first-order lag ẏ = −y + b·u + d, advanced exactly over one period of held u.
struct Lag {
    double b{1.0};
    double d{0.0};
    double y{0.0};

    void step(double u, double Ts) {
        const double e = std::exp(-Ts);
        y = (e * y) + ((1.0 - e) * ((b * u) + d));
    }
};

/**
 * ADRC in the scalar T on the unstable ÿ = 25 y + u, its exact ZOH model, from rest at r = 0.3:
 * the loop and the law in one function as a SIL has them. @return [y; x̂₀] after 2000 ticks
 */
template<typename T>
ColVec<2> unstable_adrc_run() {
    constexpr double    Ts = 0.005;
    StateSpace<2, 1, 1> p{};
    p.A(0, 1) = 1.0;
    p.A(1, 0) = 25.0;
    p.B(1, 0) = 1.0;
    p.C(0, 0) = 1.0;
    const auto d = discretize(p, Ts).value();
    ADRC       law{damp::as<T>(design::adrc<2>({.bandwidth = 20.0, .observer_bandwidth = 100.0, .b0 = 1.0}, Ts))};
    ColVec<2>  z{};
    for (int k = 0; k < 2000; ++k) {
        const T u = law.step(static_cast<T>(0.3), static_cast<T>(ColVec<1>(d.C * z)(0)));
        z = ColVec<2>((d.A * z) + (d.B * ColVec<1>{static_cast<double>(u)}));
    }
    return ColVec<2>{ColVec<1>(d.C * z)(0), static_cast<double>(law.state_estimate()(0))};
}

} // namespace

TEST_SUITE("Active Disturbance Rejection Control (ADRC)") {
    TEST_CASE("the gain places the sampled loop at e^(−wc·Ts): hand-computed for NX = 1 and NX = 2, the observer the ESO's") {
        //! On the ZOH chain Φ = [1, T; 0, 1], Γ = b0·[T²/2; T], det(zI − Φ + ΓK) = (z − 1)² + (z − 1)(b0·T²/2·k1 + b0·T·k2) + b0·T²·k1,
        //! which is (z − λ)² for k1 = (1 − λ)²/(b0·T²) and k2 = (2(1 − λ) − (1 − λ)²/2)/(b0·T). For NX = 1, k = (1 − λ)/(b0·T).
        constexpr double wc = 8.0;
        constexpr double wo = 40.0;
        constexpr double b0 = 2.5;
        constexpr double Ts = 1e-3;
        const double     m = 1.0 - std::exp(-wc * Ts);

        const auto first = design::adrc<1>({.bandwidth = wc, .observer_bandwidth = wo, .b0 = b0}, Ts);
        REQUIRE(first.success);
        CHECK(first.K(0, 0) == doctest::Approx(m / (b0 * Ts)).epsilon(1e-12));
        const auto eso1 = design::eso<1>({.bandwidth = wo, .b0 = b0}, Ts);
        CHECK(first.observer.M(0, 0) == doctest::Approx(eso1.L(0)).epsilon(1e-12));
        CHECK(first.observer.M(1, 0) * b0 == doctest::Approx(eso1.L(1)).epsilon(1e-12)); // d = f / b0

        const auto second = design::adrc<2>({.bandwidth = wc, .observer_bandwidth = wo, .b0 = b0}, Ts);
        REQUIRE(second.success);
        CHECK(second.K(0, 0) == doctest::Approx(m * m / (b0 * Ts * Ts)).epsilon(1e-9));
        CHECK(second.K(0, 1) == doctest::Approx(((2.0 * m) - (0.5 * m * m)) / (b0 * Ts)).epsilon(1e-9));
        for (const auto& z : second.e) {
            CHECK(z.real() == doctest::Approx(1.0 - m).epsilon(1e-6));
        }
        const auto eso2 = design::eso<2>({.bandwidth = wo, .b0 = b0}, Ts);
        for (size_t i = 0; i < 2; ++i) {
            CHECK(second.observer.M(i, 0) == doctest::Approx(eso2.L(i)).epsilon(1e-9));
        }
        CHECK(second.observer.M(2, 0) * b0 == doctest::Approx(eso2.L(2)).epsilon(1e-9));
        //! At a small wc·Ts the gain tends to the continuous law's [wc², 2·wc] / b0.
        CHECK(second.K(0, 0) == doctest::Approx(wc * wc / b0).epsilon(1e-2));
        CHECK(second.K(0, 1) == doctest::Approx(2.0 * wc / b0).epsilon(1e-2));
    }

    TEST_CASE("any order: NX = 3 places every pole at e^(−wc·Ts) and holds a triple integrator against a load") {
        constexpr double Ts = 1e-3;
        const auto       res = design::adrc<3>({.bandwidth = 6.0, .observer_bandwidth = 30.0, .b0 = 2.0}, Ts);
        REQUIRE(res.success);
        for (const auto& z : res.e) {
            CHECK(z.abs() == doctest::Approx(std::exp(-6.0 * Ts)).epsilon(1e-4));
        }
        ADRC      law{res};
        ColVec<3> x{};
        for (int k = 0; k < 8000; ++k) {
            const double u = law.step(1.0, x(0)) + ((k > 4000) ? 0.3 : 0.0);
            x = ColVec<3>{x(0) + (Ts * x(1)) + (0.5 * Ts * Ts * x(2)), x(1) + (Ts * x(2)), x(2) + (Ts * 2.0 * u)}; // Euler: the law holds it anyway
        }
        CHECK(x(0) == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE("an unstable plant holds r, and the observer's estimate y, in double and in float") {
        const ColVec<2> d = unstable_adrc_run<double>();
        CHECK(d(0) == doctest::Approx(0.3).epsilon(1e-9));
        CHECK(d(1) == doctest::Approx(0.3).epsilon(1e-9));
        const ColVec<2> f = unstable_adrc_run<float>();
        CHECK(f(0) == doctest::Approx(0.3).epsilon(1e-5));
        CHECK(f(1) == doctest::Approx(0.3).epsilon(1e-5));
    }

    TEST_CASE_TEMPLATE("a first-order law tracks and rejects a constant load, its disturbance estimate the load over b0", T, float, double) {
        const T Ts = static_cast<T>(1e-3);
        ADRC    law{design::adrc<1>({.bandwidth = T{20}, .observer_bandwidth = T{80}, .b0 = T{2}}, Ts)};
        Lag     plant{.b = 2.0, .d = 0.6};
        for (int k = 0; k < 4000; ++k) {
            const T u = law.step(T{1}, static_cast<T>(plant.y));
            plant.step(static_cast<double>(u), static_cast<double>(Ts));
        }
        CHECK(plant.y == doctest::Approx(1.0).epsilon(1e-4));
        //! d̂ in u's units is (−y + d)/b0 at rest: the lag's own dynamics are part of the disturbance.
        CHECK(static_cast<double>(law.disturbance_estimate()) == doctest::Approx((-1.0 + 0.6) / 2.0).epsilon(1e-3));
        CHECK(static_cast<double>(law.last_command()) == doctest::Approx(0.2).epsilon(1e-3));
    }

    TEST_CASE("a second-order law: the double integrator tracks with a load step, and a faster observer takes a smaller hit") {
        const auto run = [](double wo) {
            ADRC             law{design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = wo, .b0 = 1.0}, 1e-3)};
            DoubleIntegrator plant{};
            double           worst = 0.0;
            for (int k = 0; k < 6000; ++k) {
                plant.d = (k < 3000) ? 0.0 : 0.5;
                plant.step(law.step(1.0, plant.y), 1e-3);
                worst = (k > 3000) ? std::max(worst, std::abs(plant.y - 1.0)) : worst;
            }
            CHECK(plant.y == doctest::Approx(1.0).epsilon(1e-4));
            return worst;
        };
        CHECK(run(100.0) < run(30.0));
    }

    TEST_CASE("settling scales with wc, and a b0 off by 2x still tracks and rejects") {
        const auto settle = [](double wc, double b_plant) {
            ADRC             law{design::adrc<2>({.bandwidth = wc, .observer_bandwidth = 8.0 * wc, .b0 = 1.0}, 1e-3)};
            DoubleIntegrator plant{.b = b_plant, .d = 0.2};
            int              last_out = 0;
            for (int k = 0; k < 10000; ++k) {
                plant.step(law.step(1.0, plant.y), 1e-3);
                if (std::abs(plant.y - 1.0) > 0.02) {
                    last_out = k;
                }
            }
            CHECK(plant.y == doctest::Approx(1.0).epsilon(1e-3));
            return last_out;
        };
        const int slow = settle(5.0, 1.0);
        const int fast = settle(10.0, 1.0);
        CHECK(static_cast<double>(slow) / static_cast<double>(fast) == doctest::Approx(2.0).epsilon(0.15));
        static_cast<void>(settle(10.0, 2.0)); // b0 = 1 on a plant of gain 2
    }

    TEST_CASE("a reverse-acting plant: b0 < 0 is taken, and the law tracks") {
        ADRC law{design::adrc<1>({.bandwidth = 20.0, .observer_bandwidth = 80.0, .b0 = -2.0}, 1e-3)};
        Lag  plant{.b = -2.0, .d = 0.3};
        for (int k = 0; k < 4000; ++k) {
            plant.step(law.step(1.0, plant.y), 1e-3);
        }
        CHECK(plant.y == doctest::Approx(1.0).epsilon(1e-4));
        CHECK(law.last_command() < 0.0);
    }

    TEST_CASE("saturation and back_calculate: the observer runs on the input applied, and recovers") {
        const double Ts = 5e-4;
        const double umax = 0.25; // ẏ = −y + u at r = 1 needs u = 1: the loop saturates hard
        ADRC         with_aw{design::adrc<1>({.bandwidth = 20.0, .observer_bandwidth = 80.0, .b0 = 1.0}, Ts)};
        ADRC         no_aw{design::adrc<1>({.bandwidth = 20.0, .observer_bandwidth = 80.0, .b0 = 1.0}, Ts)};
        double       y_aw = 0.0;
        double       y_na = 0.0;
        const auto   run = [&](double r, int steps) {
            for (int k = 0; k < steps; ++k) {
                const double u_aw = with_aw.step(r, y_aw);
                const double applied_aw = damp::clamp(u_aw, -umax, umax);
                const double applied_na = damp::clamp(no_aw.step(r, y_na), -umax, umax); // no_aw is not told about the clamp
                with_aw.back_calculate(applied_aw);
                CHECK(with_aw.last_command() == u_aw); // the command, not the input applied
                CHECK(with_aw.applied() == applied_aw);
                y_aw += (-y_aw + applied_aw) * Ts;
                y_na += (-y_na + applied_na) * Ts;
            }
        };
        run(1.0, static_cast<int>(0.8 / Ts));
        run(0.15, static_cast<int>(1.5 / Ts)); // a feasible reference
        CHECK(y_aw == doctest::Approx(0.15).epsilon(0.03));
        CHECK(std::abs(y_aw - 0.15) <= std::abs(y_na - 0.15) + 0.02);
    }

    TEST_CASE("ActuatorLimits: the command inside them, the observer on the clamped command; a limit that is not a box is refused") {
        const auto res = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, 1e-3, design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}});
        REQUIRE(res.success);
        ADRC             law{res};
        DoubleIntegrator plant{};
        for (int k = 0; k < 14000; ++k) { // the clamped loop overshoots and settles in about 11 s
            const double u = law.step(1.0, plant.y);
            CHECK(std::abs(u) <= 0.5);
            plant.step(u, 1e-3);
        }
        CHECK(plant.y == doctest::Approx(1.0).epsilon(1e-3));
        CHECK(law.limits().actuator.upper(0) == 0.5);
        CHECK(design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, 1e-3, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("the options it gains from the LQ runtime: a measured load fed forward, a bound on d̂, a start, a handover, and late readings") {
        constexpr double Ts = 1e-3;
        //! A measured load d on ÿ = u + d, B_d on the chain's states [y, ẏ]: fed forward, so the observer has nothing left to estimate.
        const auto fed = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, Ts, design::MeasuredDisturbance{Matrix{{0.0}, {1.0}}});
        REQUIRE(fed.success);
        ADRC             law{fed};
        DoubleIntegrator plant{.d = 0.4};
        for (int k = 0; k < 4000; ++k) {
            plant.step(law.step(1.0, plant.d, plant.y), Ts);
        }
        CHECK(plant.y == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(std::abs(law.disturbance_estimate()) < 1e-6);

        //! A bound on d̂: a load past it leaves an offset, d̂ held at the bound.
        ADRC             bounded{design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, Ts, design::DisturbanceLimits{.lower = {-0.2}, .upper = {0.2}})};
        DoubleIntegrator loaded{.d = -0.4};
        for (int k = 0; k < 4000; ++k) {
            loaded.step(damp::clamp(bounded.step(1.0, loaded.y), -0.3, 0.3), Ts);
            bounded.back_calculate(damp::clamp(bounded.last_command(), -0.3, 0.3));
        }
        CHECK(bounded.disturbance_estimate() == doctest::Approx(-0.2)); // d = −0.4, held at the lower end

        //! A start, which reset() returns to: the output and its rate, d̂ left at 0.
        ADRC started{design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, Ts, design::InitialEstimate{{0.5, 0.0}})};
        static_cast<void>(started.step(1.0, 0.0));
        started.reset();
        CHECK(started.state_estimate()(0) == doctest::Approx(0.5));

        //! A Handover, and readings 2 ms late: the loop holds.
        const auto late = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, Ts, design::Handover{.fade_time = 0.05}, design::OutputDelay<2>{0.002});
        REQUIRE(late.success);
        ADRC             delayed{late};
        DoubleIntegrator held{};
        double           readings[3]{};
        for (int k = 0; k < 6000; ++k) {
            held.step(delayed.step(1.0, readings[2]), Ts);
            readings[2] = readings[1];
            readings[1] = readings[0];
            readings[0] = held.y;
        }
        CHECK(held.y == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE("track runs the observer on the input applied: the first step is the law's own command on a current estimate") {
        const double     Ts = 1e-3;
        ADRC             law{design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, Ts)};
        DoubleIntegrator plant{.b = 1.0, .d = -0.4};
        const double     u_hold = 0.4; // an operator holds the plant at rest against the load
        for (int k = 0; k < 4000; ++k) {
            law.track(u_hold, 1.0, plant.y);
            plant.step(u_hold, Ts);
        }
        CHECK(law.last_command() == u_hold);
        CHECK(law.applied() == u_hold);
        CHECK(law.disturbance_estimate() == doctest::Approx(-u_hold).epsilon(1e-6)); // d̂ = −u at rest under u
        CHECK(law.step(plant.y, plant.y) == doctest::Approx(u_hold).epsilon(1e-6));  // at r = y, ẏ = 0: the law's own command is u
    }

    TEST_CASE("set_gains(res) installs a redesign at new bandwidths and keeps the estimate") {
        const double Ts = 1e-3;
        ADRC         law{design::adrc<1>({.bandwidth = 20.0, .observer_bandwidth = 80.0, .b0 = 1.0}, Ts)};
        Lag          plant{.d = 0.2};
        for (int k = 0; k < 3000; ++k) {
            plant.step(law.step(0.5, plant.y), Ts);
        }
        const auto before = law.disturbance_estimate();
        REQUIRE(law.set_gains(design::adrc<1>({.bandwidth = 30.0, .observer_bandwidth = 120.0, .b0 = 1.0}, Ts)));
        CHECK(law.disturbance_estimate() == before);
        CHECK(law.gains()(0, 0) == doctest::Approx(design::adrc<1>({.bandwidth = 30.0, .observer_bandwidth = 120.0, .b0 = 1.0}, Ts).K(0, 0)));
        CHECK_FALSE(law.set_gains(design::adrc<1>({.bandwidth = -1.0, .observer_bandwidth = 120.0, .b0 = 1.0}, Ts))); // a refused design: nothing changed
        CHECK(law.valid());
    }

    TEST_CASE("set_gains(res) of a new b0 at rest does not move the command: d̂ is in u's units, so the command that holds the load stays") {
        //! The old ADRCController held f̂ = b0·d̂ and shifted it on a new b0; d̂ itself is the command at rest, u = −d̂, under any b0.
        const double Ts = 1e-3;
        ADRC         law{design::adrc<1>({.bandwidth = 20.0, .observer_bandwidth = 80.0, .b0 = 1.0}, Ts)};
        Lag          plant{.b = 1.5, .d = 0.2};
        for (int k = 0; k < 6000; ++k) {
            plant.step(law.step(0.5, plant.y), Ts);
        }
        const double u_rest = law.last_command();
        REQUIRE(law.set_gains(design::adrc<1>({.bandwidth = 20.0, .observer_bandwidth = 80.0, .b0 = 1.5}, Ts)));
        const double u_next = law.step(0.5, plant.y);
        CHECK(u_next == doctest::Approx(u_rest).epsilon(1e-6));
    }

    TEST_CASE_TEMPLATE("refusals: Ts, the bandwidths, and b0", T, float, double) {
        const T ts = static_cast<T>(1e-3);
        CHECK(design::adrc<1>({.bandwidth = T{10}, .observer_bandwidth = T{40}, .b0 = T{2}}, runtime_nan<T>()).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::adrc<1>({.bandwidth = T{10}, .observer_bandwidth = T{40}, .b0 = T{2}}, T{0}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::adrc<1>({.bandwidth = T{10}, .observer_bandwidth = T{40}, .b0 = T{2}}, -ts).status == design::DesignStatus::invalid_sample_time);
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), T{0}, -T{1}}) {
            CHECK(design::adrc<2>({.bandwidth = bad, .observer_bandwidth = T{40}, .b0 = T{2}}, ts).status == design::DesignStatus::invalid_parameter);
            CHECK(design::adrc<2>({.bandwidth = T{10}, .observer_bandwidth = bad, .b0 = T{2}}, ts).status == design::DesignStatus::invalid_parameter);
        }
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), T{0}, damp::numeric_limits<T>::denorm_min()}) {
            const auto refused = design::adrc<2>({.bandwidth = T{10}, .observer_bandwidth = T{40}, .b0 = bad}, ts);
            CHECK(refused.status == design::DesignStatus::invalid_parameter);
            ADRC law{refused};
            CHECK_FALSE(law.valid());
            CHECK(law.step(T{1}, T{0}) == T{0});
        }
    }

    TEST_CASE("ADRC takes only design::adrc's result, and its result is design::state_feedback's on the chain, under its own family") {
        constexpr double     wc = 8.0;
        constexpr double     wo = 40.0;
        constexpr double     b0 = 2.5;
        constexpr double     Ts = 1e-3;
        constexpr StateSpace chain{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix<2, 1>{{0.0}, {b0}}, .C = Matrix{{1.0, 0.0}}};
        const auto           adrc = design::adrc<2>({.bandwidth = wc, .observer_bandwidth = wo, .b0 = b0}, Ts);
        const auto           lqg = design::state_feedback(chain, Ts, design::Poles{-wc, -wc}, design::ObserverPoles{-wo, -wo, -wo}, design::InputDisturbance{});
        REQUIRE(adrc.success);
        REQUIRE(lqg.success);
        CHECK(adrc.K == lqg.K);
        CHECK(adrc.observer.M == lqg.observer.M);
        static_assert(std::remove_cvref_t<decltype(adrc)>::kEstimated && std::remove_cvref_t<decltype(adrc)>::ND == 1);
        ADRC law{adrc};
        LQG  same{lqg};
        static_assert(std::is_same_v<decltype(law), StateFeedback<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1, .nd = 1, .family = LqFamily::adrc}, decltype(same.estimator), double>>);
        DoubleIntegrator plant{.b = b0, .d = 0.3};
        for (int k = 0; k < 2000; ++k) {
            const double u = law.step(1.0, plant.y);
            //! Two instantiations of one law, which fast-math may round apart: to ulps of the terms the
            //! command cancels, K·x̂ with K₀ about 50 and x̂ about 1.
            CHECK(damp::test::within_ulps(u, same.step(1.0, plant.y), 256.0, 100.0));
            plant.step(u, Ts);
        }
    }
}

TEST_SUITE("ADRC on a plant") {
    TEST_CASE_TEMPLATE("design::adrc on a TransferFunction or a StateSpace: the order and b0 are the plant's", T, float, double) {
        const T    Ts = static_cast<T>(1e-3);
        const auto motor = TransferFunction{.num = {T{20}}, .den = {static_cast<T>(0.05), T{1}, T{0}}}; // 20/(s(0.05s + 1)): n = 2, b0 = 400
        const auto res = design::adrc(motor, Ts, design::ADRCGains<T>{.bandwidth = T{10}, .observer_bandwidth = T{50}});
        static_assert(std::is_same_v<decltype(res), const decltype(design::adrc<2>(design::ADRCGains<T>{}, Ts))>);
        REQUIRE(res.success);
        const auto same = design::adrc<2>(design::ADRCGains<T>{.bandwidth = T{10}, .observer_bandwidth = T{50}, .b0 = T{400}}, Ts);
        CHECK(res.K(0, 1) == doctest::Approx(same.K(0, 1)).epsilon(1e-5));
        CHECK(res.observer.M(2, 0) == doctest::Approx(same.observer.M(2, 0)).epsilon(1e-5));
        //! The result records what it was designed from: the bandwidths given, and the plant's b0 for the one left at 0.
        CHECK(res.adrc_gains.bandwidth == T{10});
        CHECK(res.adrc_gains.observer_bandwidth == T{50});
        CHECK(static_cast<double>(res.adrc_gains.b0) == doctest::Approx(400.0).epsilon(1e-5));
        CHECK(same.adrc_gains.b0 == T{400});
        CHECK(damp::as<float>(res).adrc_gains.bandwidth == 10.0F);

        //! A first-order StateSpace, 2/(s + 1): n = 1, b0 = CB = 2.
        const auto lag = StateSpace{.A = Matrix<1, 1, T>{{T{-1}}}, .B = Matrix<1, 1, T>{{T{2}}}, .C = Matrix<1, 1, T>{{T{1}}}, .D = Matrix<1, 1, T>{{T{0}}}};
        const auto first = design::adrc(lag, Ts, design::ADRCGains<T>{.bandwidth = T{20}, .observer_bandwidth = T{100}});
        REQUIRE(first.success);
        CHECK(first.K(0, 0) == design::adrc<1>(design::ADRCGains<T>{.bandwidth = T{20}, .observer_bandwidth = T{100}, .b0 = T{2}}, Ts).K(0, 0));
        //! A b0 given is the law's, a deliberate mismatch included.
        CHECK(design::adrc(lag, Ts, design::ADRCGains<T>{.bandwidth = T{20}, .observer_bandwidth = T{100}, .b0 = T{3}}).K(0, 0) == design::adrc<1>(design::ADRCGains<T>{.bandwidth = T{20}, .observer_bandwidth = T{100}, .b0 = T{3}}, Ts).K(0, 0));
    }

    TEST_CASE("design::adrc on a plant runs the plant: a step settles, and a loop it does not hold is refused") {
        constexpr double kTs = 1e-3;
        const auto       motor = StateSpace{.A = Matrix{{0.0, 1.0}, {0.0, -20.0}}, .B = Matrix{{0.0}, {400.0}}, .C = Matrix{{1.0, 0.0}}, .D = Matrix{{0.0}}}; // 20/(s(0.05s + 1))
        const auto       res = design::adrc(motor, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0});
        REQUIRE(res.success);
        ADRC       law{res};
        const auto sampled = *discretize(motor, kTs);
        ColVec<2>  x{};
        double     y = 0.0;
        for (int k = 0; k < 3000; ++k) {
            y = (sampled.C * x)(0, 0);
            const double u = law.step(1.0, y);
            x = (sampled.A * x) + (sampled.B * ColVec{u});
        }
        CHECK(y == doctest::Approx(1.0).epsilon(1e-3));
        //! A b0 of the wrong sign turns the loop's feedback positive.
        CHECK(design::adrc(motor, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = -400.0}).status == design::DesignStatus::not_stabilizable);
    }

    TEST_CASE("design::adrc on a plant with an InputDelay: designed on the delayed chain, certified on the delayed plant (#546)") {
        constexpr double kTs = 1e-3;
        const auto       motor = TransferFunction{.num = {20.0}, .den = {0.05, 1.0, 0.0}};
        const auto       res = design::adrc(motor, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0}, design::InputDelay<3>{0.0025});
        REQUIRE(res.success);
        static_assert(std::remove_cvref_t<decltype(res)>::kInputDelays == 3);
        //! The law holds the plant whose input arrives 2.5 ms late: the plant behind the delay in the loop.
        const auto late = *discretize(*motor.to_state_space(), kTs, design::InputDelay<3>{0.0025});
        ADRC       law{res};
        ColVec<5>  x{};
        double     y = 0.0;
        for (int k = 0; k < 4000; ++k) {
            y = (late.C * x)(0, 0);
            const double u = law.step(1.0, y);
            x = (late.A * x) + (late.B * ColVec{u + ((k > 2000) ? 0.01 : 0.0)});
        }
        CHECK(y == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE("design::adrc refuses a plant that gives no b0, or one in the other time domain") {
        constexpr double kTs = 1e-3;
        //! Two states whose CB is not 0: its relative degree is 1, not its order 2.
        const auto fast = StateSpace{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0}, {1.0}}, .C = Matrix{{1.0, 1.0}}, .D = Matrix{{0.0}}};
        CHECK(design::adrc(fast, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0}).status == design::DesignStatus::invalid_parameter);
        const auto through = StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}, .D = Matrix{{0.5}}};
        CHECK(design::adrc(through, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0}).status == design::DesignStatus::invalid_parameter);
        const auto sampled = *discretize(StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}, .D = Matrix{{0.0}}}, kTs);
        CHECK(design::adrc(sampled, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::adrc(TransferFunction{.num = {1.0}, .den = {1.0, 1.0}}, runtime_nan(), design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::adrc(TransferFunction{.num = {1.0}, .den = {1.0, runtime_nan()}}, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0}).status == design::DesignStatus::non_finite_model);
        CHECK(design::adrc(TransferFunction{.num = {1.0}, .den = {1.0, 1.0}}, kTs, design::ADRCGains{.bandwidth = -1.0, .observer_bandwidth = 50.0}).status == design::DesignStatus::invalid_parameter);
        //! A b0 that is not finite is refused rather than taken from the plant.
        CHECK(design::adrc(TransferFunction{.num = {1.0}, .den = {1.0, 1.0}}, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = runtime_nan()}).status == design::DesignStatus::invalid_parameter);
    }
}

namespace {

inline constexpr auto kAxis = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 1e-3, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
inline constexpr auto kMotor = TransferFunction{.num = {20.0}, .den = {0.05, 1.0, 0.0}};
inline constexpr auto kOnMotor = design::adrc(kMotor, 1e-3, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0}, design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});

/** @brief @p law on the double integrator ÿ = 2u − 0.3 for @p steps ticks of 1 ms, its references a square wave: the commands it returns. */
template<typename T, typename L>
void run_axis(L& law, int steps, double* commands) {
    DoubleIntegrator plant{.b = 2.0, .d = -0.3};
    for (int k = 0; k < steps; ++k) {
        const T r = ((k / 1000) % 2 == 0) ? static_cast<T>(0.5) : static_cast<T>(-0.2);
        const T u = law.step(r, static_cast<T>(plant.y));
        commands[k] = static_cast<double>(u);
        plant.step(static_cast<double>(u), 1e-3);
    }
}

} // namespace

TEST_SUITE("ADRC Law") {
    TEST_CASE_TEMPLATE("Law<kRes, T>, ::Tunable, and ::Dense run the same commands, and a SisoLaw each", T, float, double) {
        static_assert(kAxis.success && kOnMotor.success);
        static_assert(SisoLaw<Law<kAxis, T>, T> && SisoLaw<typename Law<kAxis, T>::Tunable, T> && SisoLaw<typename Law<kAxis, T>::Dense, T>);
        static_assert(std::is_same_v<typename Law<kAxis, T>::Dense, decltype(ADRC{damp::as<T>(kAxis)})>);
        Law<kAxis, T>                   constant;
        typename Law<kAxis, T>::Tunable tunable;
        typename Law<kAxis, T>::Dense   dense{damp::as<T>(kAxis)};
        constexpr int                   kN = 3000;
        double                          uc[kN]{};
        double                          ut[kN]{};
        double                          ud[kN]{};
        run_axis<T>(constant, kN, uc);
        run_axis<T>(tunable, kN, ut);
        run_axis<T>(dense, kN, ud);
        //! The double pole of the loop at e^(−wc·Ts) = 0.99 carries a float rounding for many ticks.
        const double tol = std::is_same_v<T, float> ? 2e-3 : 1e-9;
        for (int k = 0; k < kN; ++k) {
            CHECK(std::abs(uc[k] - ud[k]) <= tol * (1.0 + std::abs(ud[k])));
            CHECK(std::abs(ut[k] - ud[k]) <= tol * (1.0 + std::abs(ud[k])));
        }
        CHECK(sizeof(Law<kAxis, T>) < sizeof(typename Law<kAxis, T>::Dense));
        CHECK(constant.limits().actuator.upper(0) == T{1});
    }

    TEST_CASE("Law<kRes, T> of a design on a plant: its limits constants of the type") {
        static constinit Law<kOnMotor, float> law;
        CHECK(law.limits().actuator.upper(0) == 12.0f);
        CHECK(law.valid());
    }
}
