// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// NaN/Inf policy: from finite inputs the library never produces NaN or ±Inf, and a
// runtime object built from a failed (or default) design emits finite, safe output.
// Each case below is a path that used to break the rule.

#include <cmath>
#include <cstddef>
#include <limits>

#include "damp/controllers/adrc.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/filters/moving_average.hpp"
#include "damp/math/math.hpp"
#include "damp/math/trig.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/conditioning.hpp"
#include "damp/toolbox/scaling.hpp"
#include "damp/toolbox/thermistor.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {

// Finite edge inputs: zero, unit, tiny, huge, both signs.
constexpr float kEdges[] = {0.0f, 1.0f, -1.0f, 1e-30f, -1e-30f, 1e30f, -1e30f};

template<size_t N, typename T>
bool all_finite(const ColVec<N, T>& v) {
    for (size_t i = 0; i < N; ++i) {
        if (!damp::isfinite(v[i])) {
            return false;
        }
    }
    return true;
}

/** @brief A single-input law's command: a number. */
bool all_finite(float v) { return damp::isfinite(v); }

} // namespace

TEST_SUITE("NaN/Inf policy") {
    TEST_CASE("isfinite rejects run-time NaN and Inf under fast-math") {
        // clang -ffinite-math-only folded the bit test on its argument to true.
        volatile double z = 0.0;
        volatile float  zf = 0.0f;
        CHECK_FALSE(damp::isfinite(z / z));
        CHECK_FALSE(damp::isfinite(1.0 / z));
        CHECK_FALSE(damp::isfinite(-1.0 / z));
        CHECK_FALSE(damp::isfinite(zf / zf));
        CHECK_FALSE(damp::isfinite(1.0f / zf));
        CHECK_FALSE(damp::isfinite(-1.0f / zf));
        CHECK(damp::isfinite(z + 1.0));
        CHECK(damp::isfinite(zf + 1.0f));
    }

    TEST_CASE("runtime exp / pow saturate instead of overflowing to Inf") {
        float x = 200.0f; // not a constant expression: the backend path
        CHECK(damp::isfinite(damp::exp(x)));
        CHECK(damp::exp(x) == std::numeric_limits<float>::max());
        double xd = 1000.0;
        CHECK(damp::isfinite(damp::exp(xd)));
        CHECK(damp::isfinite(damp::pow(10.0f, x)));
        CHECK(damp::isfinite(damp::pow(1e-30f, -3)));
        CHECK(damp::pow(-1e30f, 3) == -std::numeric_limits<float>::max());
        CHECK(damp::exp(1.0f) == doctest::Approx(2.718281828f)); // unchanged in range
    }

    TEST_CASE("fast sin / cos stay finite and defined for huge angles") {
        // Past 2^30 half-turns the period index no longer fits an int (UB before).
        for (const double a : {1e10, -1e10, 1e300, -1e300}) {
            const auto [s, c] = detail::fast_sincos(a);
            CHECK(damp::isfinite(s));
            CHECK(damp::isfinite(c));
            CHECK(damp::isfinite(detail::fast_sin(a)));
        }
        for (const float a : {1e10f, -1e10f, 1e38f}) {
            CHECK(damp::isfinite(detail::fast_cos(a)));
        }
        CHECK(detail::fast_sin(1.0) == doctest::Approx(0.8414709848)); // unchanged in range
    }

    TEST_CASE("fast sin / cos stay in [-1, 1] in the float band where the reduction runs out") {
        for (const float a : {1.7e7f, 1e8f, 3e8f, 1e9f, 3e9f, -3e8f}) {
            const auto [s, c] = detail::fast_sincos(a);
            CHECK(std::fabs(s) <= 1.0f);
            CHECK(std::fabs(c) <= 1.0f);
        }
        // Double keeps reducing past 2^30 half-turns instead of collapsing to 0.
        CHECK(detail::fast_sin(1e10) == doctest::Approx(std::sin(1e10)).epsilon(1e-5));
    }

    TEST_CASE("fast sin / cos / sincos propagate NaN and Inf as NaN") {
        // Run-time NaN and Inf: clang -ffast-math folds arithmetic on a NaN or Inf constant.
        volatile float  z = 0.0f;
        volatile double zd = 0.0;
        const float     nan = z / z;
        const float     inf = 1.0f / z;
        for (const float a : {nan, inf, -inf}) {
            CHECK_FALSE(damp::isfinite(detail::fast_sin(a)));
            CHECK_FALSE(damp::isfinite(detail::fast_cos(a)));
            const auto [s, c] = detail::fast_sincos(a);
            CHECK_FALSE(damp::isfinite(s));
            CHECK_FALSE(damp::isfinite(c));
        }
        CHECK_FALSE(damp::isfinite(detail::fast_sin(zd / zd)));
    }

    TEST_CASE("scalar complementary filter refuses a negative dt and holds at dt = 0") {
        ComplementaryFilter<float, float> f{design::complementary({.tau = 0.5}, design::ScalarEstimate{})};
        f.step(1.0f, 0.0f, 0.01f);
        f.step(2.0f, 5.0f, -0.5f); // tau + dt = 0
        CHECK(f.last_status() == UpdateStatus::refused);
        CHECK(f.value() == 1.0f);
        ComplementaryFilter<float, float> g{design::complementary({.tau = 0.5}, design::ScalarEstimate{})};
        g.step(1.0f, 0.0f, 0.01f);
        g.step(2.0f, 5.0f, 0.0f);
        CHECK(g.value() == 1.0f); // dt = 0: hold
    }

    TEST_CASE("thermistor past its hot end reads the largest finite temperature") {
        const Thermistor<float> ntc{design::thermistor_beta(10000.0f, 298.15f, 3950.0f)};
        for (const float r : {0.0f, 1e-6f, 0.01f, 1e-30f}) {
            const float t = ntc.kelvin(r);
            CHECK(damp::isfinite(t));
            CHECK(t > 1000.0f); // shorted sensor: hot, so protection trips
        }
        CHECK(ntc.kelvin(10000.0f) == doctest::Approx(298.15f));
        const Thermistor<float> blank{};
        CHECK(damp::isfinite(blank.kelvin(1000.0f)));
    }

    TEST_CASE("affine calibration without a slope has a finite inverse and fit") {
        const AffineCal<float> flat{0.0f, 3.0f};
        CHECK(flat.invert(5.0f) == 0.0f);
        const auto degenerate = two_point_cal(2.0f, 10.0f, 2.0f, 20.0f);
        CHECK(degenerate.gain == 0.0f);
        CHECK(degenerate.apply(7.0f) == 10.0f);
        CHECK(two_point_cal(0.0f, 0.0f, 2.0f, 4.0f).gain == 2.0f);
    }

    TEST_CASE("scaled dead band of the whole span passes nothing") {
        CHECK(scaled_deadband(1.5f, 1.0f) == 0.0f);
        CHECK(scaled_deadband(-3.0f, 2.0f) == 0.0f);
        CHECK(scaled_deadband(1.0f, 0.5f) == doctest::Approx(1.0f));
    }

    TEST_CASE("comb notch window never casts an out-of-range length") {
        CHECK(comb_notch_window(1e-30f, 1e-6f) == 0);
        CHECK(comb_notch_window(50.0f, 1e-3f) == 20);
    }

    TEST_CASE("UKF with alpha = 0 falls back to the plain unscented transform") {
        design::SigmaPoints<float> p{};
        p.alpha = 0.0f;
        struct Still {
            ColVec<2, float> operator()(const ColVec<2, float>& /*x*/, const ColVec<1, float>& /*u*/) const { return ColVec<2, float>{}; }
        };
        struct First {
            ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<1, float>{x[0]}; }
        };
        UnscentedKalmanFilter<Still> ukf{Still{}, 0.01f, {.Q = Matrix<2, 2, float>::identity()}, design::InitialEstimate{1.0f, 2.0f}, design::InitialCovariance{.P0 = Matrix<2, 2, float>::identity()}, p};
        ukf.predict({});
        CHECK(ukf.valid());
        ukf.update(First{}, ColVec{1.5f}, 0.1f);
        CHECK(ukf.last_status() == UpdateStatus::ok);
        CHECK(all_finite(ukf.state()));
        CHECK(ukf.state()[0] == doctest::Approx(1.45f).epsilon(0.05));
    }

    TEST_CASE("MPC from a failed design holds its input instead of dividing by zero scales") {
        const auto refused = design::mpc<10, 3>(StateSpace<2, 1, 1, float>{}, design::MPCCost{}, design::TrackedOutputs{}); // a continuous plant: refused
        REQUIRE_FALSE(refused.success);
        MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 3, .nz = 1}, float> mpc{refused};
        CHECK_FALSE(mpc.valid());
        for (const float r : kEdges) {
            const auto u = mpc.step(ColVec<1, float>{r}, ColVec<2, float>{r, -r});
            CHECK(all_finite(u));
            CHECK(u == 0.0f);
        }
        using OffsetFree = MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 3, .nz = 1, .nd = 1}, float, FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, float>>;
        const auto failed = design::mpc<10, 3>(StateSpace<2, 1, 1, float, 2, 1>{}, design::MPCCost{}, design::KalmanNoise<2, 1, float>{.Q = Matrix<2, 2, float>::identity(), .R = 1.0f}, design::InputDisturbance{.walk = 1.0f}); // a continuous plant: refused
        REQUIRE_FALSE(failed.success);
        OffsetFree loaded{failed};
        CHECK(all_finite(loaded.step(ColVec{1.0f}, ColVec{0.5f})));
    }

    TEST_CASE("controllers from failed designs emit finite output on edge inputs") {
        PIDController<float, PIDMode::PID> pid{design::PIDResult<float>{}};
        PRController<float>                pr{design::PRResult<float>{}};
        LeadLagController<float>           lead{design::LeadLagResult<float>{}};
        ADRC                               adrc{design::adrc<2>({.bandwidth = 10.0f, .observer_bandwidth = 50.0f, .b0 = 0.0f}, 1e-3f)}; // b0 = 0: refused
        SMCController<float>               smc{design::SMCResult<float>{}};
        STSMCController<float>             stsmc{design::STSMCResult<float>{}};
        ExtremumSeekingController<float>   esc{design::ESCResult<float>{}};
        RepetitiveController<16, float>    rep{design::RepetitiveResult<float>{}};
        SmithPredictor<8, float>           smith{design::SmithPredictorResult<float>{}};
        PRController<float, 3>             harm{design::PRResult<float, 3>{}};
        auto                               lqi = LQI{design::LQIResult<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, float>{}};
        auto                               lqgi = LQGI{design::LQGIResult<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, float, 2, 1>{}};
        auto                               lqg = LQG{design::LQGResult<LqShape{.nx = 2, .nu = 1, .ny = 1}, float, 2, 1>{}};
        for (const float r : kEdges) {
            for (const float y : kEdges) {
                CHECK(damp::isfinite(pid.step(r, y)));
                CHECK(damp::isfinite(pr.step(r, y)));
                CHECK(damp::isfinite(lead.step(r, y)));
                CHECK(damp::isfinite(adrc.step(r, y)));
                CHECK(damp::isfinite(smc.step(r, y)));
                CHECK(damp::isfinite(stsmc.step(r, y)));
                CHECK(damp::isfinite(esc.step(y)));
                CHECK(damp::isfinite(rep.step(r - y)));
                CHECK(damp::isfinite(smith.step(r, y)));
                CHECK(damp::isfinite(harm.step(r, y)));
                const ColVec<1, float> rv{r};
                const ColVec<1, float> yv{y};
                CHECK(all_finite(lqi.step(rv, ColVec<2, float>{y, y})));
                CHECK(all_finite(lqgi.step(rv, yv)));
                CHECK(all_finite(lqg.step(yv)));
            }
        }
    }
}
