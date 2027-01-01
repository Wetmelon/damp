// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <initializer_list>

#include "damp/estimation/sensor_fusion.hpp"
#include "damp/filters/filters.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

/**
 * @brief Tests for the simple runtime filters added to filters.hpp:
 *        FirstOrderSection (washout), MedianFilter (despiker), and the scalar
 *        ComplementaryFilter<T, T> (sensor fusion).
 */

TEST_SUITE("Simple filters") {

    TEST_CASE("FirstOrderSection washout rejects DC exactly, passes a step transient") {
        FirstOrderSection<double> hp{design::highpass_1st({.cutoff = 2.0}, 1.0 / 1000.0)}; // 2 Hz corner @ 1 kHz (Tustin)

        // Feed a constant; after the first sample the washout must decay to ~0.
        double y = 0.0;
        for (int i = 0; i < 20000; ++i) {
            y = hp.step(5.0);
        }
        CHECK(y == doctest::Approx(0.0).epsilon(1e-6)); // DC fully removed

        // A fresh step: first sample is b0 (Tustin HF gain ≈ 1 for fc ≪ Nyquist).
        hp.reset();
        const auto   c = design::highpass_1st<double>({.cutoff = 2.0}, 1.0 / 1000.0);
        const double first = hp.step(1.0);
        CHECK(first == doctest::Approx(c.b0));
        CHECK(first == doctest::Approx(1.0).epsilon(0.02)); // near-unity HF gain
    }

    TEST_CASE("FirstOrderSection from a refused design yields zero output") {
        FirstOrderSection<double> bad_ts{design::highpass_1st({.cutoff = 10.0}, 0.0)};
        FirstOrderSection<double> bad_fc{design::highpass_1st({.cutoff = 0.0}, 0.001)};
        CHECK(bad_ts.step(1.0) == doctest::Approx(0.0));
        CHECK(bad_fc.step(1.0) == doctest::Approx(0.0));
    }

    TEST_CASE("FirstOrderSection runs the first-order design it is given") {
        static constinit FirstOrderSection<float> washout{design::highpass_1st({.cutoff = 2.0f}, 0.001f)};
        static constinit FirstOrderSection<float> smoother{design::lowpass_1st({.cutoff = 2.0f}, 0.001f)};
        float                                     hp = 0.0f;
        float                                     lp = 0.0f;
        for (int k = 0; k < 5000; ++k) {
            hp = washout.step(1.0f);
            lp = smoother.step(1.0f);
        }
        CHECK(static_cast<double>(hp) == doctest::Approx(0.0).epsilon(1e-5));
        CHECK(static_cast<double>(lp) == doctest::Approx(1.0).epsilon(1e-5));
    }

    TEST_CASE("MedianFilter rejects a single-sample spike") {
        MedianFilter<5, double> med{5};
        for (double v : {1.0, 1.0, 1.0, 1.0}) {
            (void)med.step(v);
        }
        // Inject a large spike; median of {1,1,1,1,100} = 1 (spike rejected).
        CHECK(med.step(100.0) == doctest::Approx(1.0));
        // A moving average would have jumped to ~20.8 here.
    }

    TEST_CASE("MedianFilter even window averages the two middle samples") {
        MedianFilter<4, double> med{4};
        (void)med.step(1.0);
        (void)med.step(2.0);
        (void)med.step(3.0);
        // window {1,2,3,4} -> mean(2,3) = 2.5
        CHECK(med.step(4.0) == doctest::Approx(2.5));
    }

    TEST_CASE("the scalar complementary filter seeds to the measurement then blends") {
        ComplementaryFilter<double, double> cf{design::complementary({.tau = 0.5}, design::ScalarEstimate{})}; // tau = 0.5 s
        const double                        dt = 0.01;

        // First call seeds to the measurement exactly.
        cf.step(10.0, 0.0, dt);
        CHECK(cf.value() == doctest::Approx(10.0));

        // With zero rate and a constant measurement it must converge to it.
        for (int i = 0; i < 100000; ++i) {
            cf.step(2.0, 0.0, dt);
        }
        CHECK(cf.value() == doctest::Approx(2.0).epsilon(1e-6));

        // Pure rate integration (measurement == current value) advances by rate*dt.
        cf.reset();
        cf.step(0.0, 0.0, dt); // seed at 0
        cf.step(0.0, 1.0, dt);
        CHECK(cf.value() > 0.0); // gyro term moved it positive
    }

    TEST_CASE("the scalar complementary filter carries the rate alone through a reading that is not finite") {
        //! As the orientation filter skips the blend on an unusable accelerometer reading.
        ComplementaryFilter<double, double> cf{design::complementary({.tau = 0.5}, design::ScalarEstimate{})};
        cf.step(runtime_nan(), 1.0, 0.01); // nothing to seed from: still unseeded
        CHECK(cf.value() == 0.0);
        cf.step(1.0, 0.0, 0.01); // seeds
        cf.step(runtime_nan(), 2.0, 0.01);
        CHECK(cf.value() == doctest::Approx(1.02)); // y + rate·dt
        cf.step(1.02, 0.0, 0.01);
        CHECK(cf.value() == doctest::Approx(1.02));
    }

    TEST_CASE("MedianFilter ticks in a constant expression") {
        static_assert([] {
            MedianFilter<3, double> median{3};
            for (const double x : {1.0, 1.0, 9.0}) {
                static_cast<void>(median.step(x));
            }
            return median.step(1.0) == 1.0; // the spike never comes through
        }());
    }
}
