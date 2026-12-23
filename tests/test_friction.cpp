// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>

#include "damp/backend.hpp"
#include "damp/design/linearization.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/friction.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

// A linear-guide carriage: 0.5 N sliding, 0.7 N breakaway, presliding stiffness 1e5 N/m.
constexpr FrictionParams<double> guide{
    .Fc = 0.5,
    .Fs = 0.7,
    .vs = 0.005,
    .Fv = 2.0,
    .sigma0 = 1.0e5,
    .sigma1 = 300.0,
    .vd = 0.001,
};

} // namespace

TEST_SUITE("smooth_sign") {
    TEST_CASE("exactly the sign outside the band, odd and smooth inside") {
        CHECK(smooth_sign(2.0, 1.0) == 1.0);
        CHECK(smooth_sign(-1.0, 1.0) == -1.0);
        CHECK(smooth_sign(0.0, 1.0) == 0.0);
        CHECK(smooth_sign(0.3, 1.0) == doctest::Approx(-smooth_sign(-0.3, 1.0)));
        CHECK(smooth_sign(0.999999, 1.0) == doctest::Approx(1.0).epsilon(1e-9)); // continuous at the edge
        const double slope_edge = (smooth_sign(0.999999, 1.0) - smooth_sign(0.999998, 1.0)) / 1e-6;
        CHECK(std::abs(slope_edge) < 1e-4);    // and flat there (C¹, C²)
        CHECK(smooth_sign(-3.0, 0.0) == -1.0); // width 0: the plain sign
    }
}

TEST_SUITE("Friction") {
    TEST_CASE("Stribeck curve: breakaway level at rest, Coulomb plus viscous at speed") {
        CHECK(stribeck_force(guide, 1e-6) == doctest::Approx(0.7).epsilon(1e-3));
        CHECK(stribeck_force(guide, 0.2) == doctest::Approx(0.5 + (2.0 * 0.2)));
        CHECK(stribeck_force(guide, -0.2) == doctest::Approx(-(0.5 + (2.0 * 0.2))));
        CHECK(stribeck_force(guide, 0.0) == 0.0);
        // Smoothed: continuous through zero, exact outside the band.
        CHECK(std::abs(stribeck_force(guide, 1e-9, 1e-4)) < 1e-4);
        CHECK(stribeck_force(guide, 2e-4, 1e-4) == doctest::Approx(stribeck_force(guide, 2e-4)));
    }

    TEST_CASE("LuGre at steady sliding is the Stribeck curve") {
        for (const double v : {-0.1, 0.002, 0.05}) {
            LuGre<double> f{guide};
            for (int k = 0; k < 2000; ++k) {
                (void)f.step(v, 1e-3);
            }
            CHECK(f.force() == doctest::Approx(stribeck_force(guide, v)).epsilon(1e-6));
        }
    }

    TEST_CASE("presliding: a tiny displacement from rest is a spring, not a slip") {
        LuGre<double> f{guide};
        const double  v = 1e-6; // [m/s] creep
        const double  dt = 1e-4;
        for (int k = 0; k < 1000; ++k) { // 0.1 s → 0.1 µm of travel
            (void)f.step(v, dt);
        }
        CHECK(f.deflection() == doctest::Approx(1e-7).epsilon(0.01));           // the bristles took it all
        CHECK(f.force() == doctest::Approx(guide.sigma0 * 1e-7).epsilon(0.05)); // 0.01 N ≪ breakaway
    }

    TEST_CASE("presliding at creep speeds keeps its digits in float") {
        //! a·dt from 5e-6 down to 5e-9: the bristle increment per step is the small factor
        //! 1 − e^(−a·dt), which 1 − exp(−a·dt) would round to a few ulps of 1.
        constexpr FrictionParams<float> stiff{.Fc = 8.0F, .Fs = 10.0F, .vs = 1e-3F, .sigma0 = 1e6F};
        for (const double v : {1e-6, 1e-7, 3e-8, 1e-8}) {
            CAPTURE(v);
            LuGre<float> f{stiff};
            const double dt = 50e-6;
            for (int k = 0; k < 20000; ++k) { // 1 s
                (void)f.step(static_cast<float>(v), static_cast<float>(dt));
            }
            const double g = 8.0 + (2.0 * std::exp(-(v / 1e-3) * (v / 1e-3))); // oracle
            const double a = 1e6 * v / g;
            const double exact = 1e6 * (v / a) * (1.0 - std::exp(-a * 1.0));
            CHECK(static_cast<double>(f.force()) == doctest::Approx(exact).epsilon(1e-3));
        }
    }

    TEST_CASE("as a model: the bristles' rate and the force where the runtime is, read without moving it") {
        //! ż = f(z, v) integrated by RK4 at a small step lands where the runtime's exact step does.
        LuGre<double> f{guide};
        ColVec        z{0.0};
        const double  v = 2e-3;
        const double  dt = 1e-5;
        for (int k = 0; k < 500; ++k) {
            z = detail::rk4_step(f, z, ColVec{v}, dt);
            (void)f.step(v, dt);
        }
        CHECK(z[0] == doctest::Approx(f.deflection()).epsilon(1e-9));
        CHECK(f.force(f.deflection(), v) == doctest::Approx(f.force()).epsilon(1e-9));

        //! Linearized at rest the contact is a spring of σ₀ on a deflection that follows the speed: ż = v.
        const auto h = [&f](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{f.force(x[0], u[0])}; };
        const auto lin = design::linearize(f, h);
        REQUIRE(lin.success);
        CHECK(lin.A(0, 0) == doctest::Approx(0.0));
        CHECK(lin.B(0, 0) == doctest::Approx(1.0));
        CHECK(lin.C(0, 0) == doctest::Approx(guide.sigma0));

        //! No bristles: the rate is 0 and the force viscous alone.
        const LuGre oil{FrictionParams{.Fv = 2.0}};
        CHECK(oil(ColVec{1.0}, ColVec{0.5})[0] == 0.0);
        CHECK(oil.force(0.0, 0.5) == doctest::Approx(1.0));
        const LuGre<double> refused{FrictionParams<double>{.Fc = 0.5, .sigma0 = 1e5}};
        CHECK(refused.force(1.0, 1.0) == 0.0);
    }

    TEST_CASE("a mass breaks away near the static level, not the Coulomb level") {
        const double  m = 0.5;
        const double  dt = 1e-5;
        LuGre<double> f{guide};
        double        v = 0.0;
        double        push = 0.0;
        double        broke_at = -1.0;
        for (int k = 0; k < 200000 && broke_at < 0.0; ++k) {
            push = 1.0 * (k * dt); // 1 N/s ramp
            const double fr = f.step(v, dt);
            v += ((push - fr) / m) * dt;
            if (v > 1e-3) {
                broke_at = push;
            }
        }
        CHECK(broke_at > 0.6); // held well past the 0.5 N sliding level
        CHECK(broke_at < 0.8); // and let go near the 0.7 N breakaway
    }

    TEST_CASE("stable at a large step however stiff the bristles") {
        FrictionParams<float> stiff = guide.as<float>();
        stiff.sigma0 = 1.0e8f;
        LuGre<float> f{stiff};
        float        worst = 0.0f;
        for (int k = 0; k < 10000; ++k) {
            const float v = ((k / 50) % 2 == 0) ? 0.01f : -0.01f; // reversals every 50 ms
            const float fr = f.step(v, 1e-3f);
            CHECK(damp::isfinite(fr));
            worst = damp::max(worst, damp::abs(fr));
        }
        CHECK(worst < 1.0f); // bounded by the breakaway level plus the viscous part
    }

    TEST_CASE("passivity fix: bristle damping fades with speed") {
        LuGre<double> f{guide};
        (void)f.step(0.05, 1e-3); // 50× vd: σ₁·e^{−2500} ≈ 0
        CHECK(f.force() == doctest::Approx((guide.sigma0 * f.deflection()) + (guide.Fv * 0.05)).epsilon(1e-12));
    }

    TEST_CASE("parameters no contact can have are refused, and the model then gives no force") {
        CHECK(guide.valid());
        CHECK(FrictionParams<double>{}.valid());                // no friction
        CHECK(FrictionParams<double>{.Fv = 2.0}.valid());       // viscous alone
        CHECK_FALSE(FrictionParams<double>{.Fc = 0.5}.valid()); // breakaway below sliding
        CHECK_FALSE(FrictionParams<double>{.Fs = 0.5}.valid()); // breakaway with no sliding friction
        CHECK_FALSE(FrictionParams<double>{.Fc = 0.5, .Fs = 0.5, .vs = 0.0}.valid());
        CHECK_FALSE(FrictionParams<double>{.Fv = test::runtime_nan<double>()}.valid());
        LuGre<double> f{FrictionParams<double>{.Fc = 0.5, .sigma0 = 1e5}};
        CHECK_FALSE(f.valid());
        CHECK(f.step(0.1, 1e-3) == 0.0);
        static_assert(LuGre<double>{guide}.valid());
    }

    TEST_CASE_TEMPLATE("a speed or a step that is not finite is refused, and the model runs on", T, float, double) {
        LuGre<T> f{guide.as<T>()};
        (void)f.step(T(1e-4), T(1e-4));
        const T force = f.force();
        const T z = f.deflection();
        for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            CHECK(f.step(bad, T(1e-4)) == force);
            CHECK(f.step(T(1e-4), bad) == force);
            CHECK(f.deflection() == z);
            CHECK_FALSE(f.reset(bad));
        }
        CHECK(f.step(T(1e-4), T(1e-4)) > force);
    }

    TEST_CASE("float at the ends of its range: a creep below the smallest normal, and a rate past the largest") {
        FrictionParams<float> p = guide.as<float>();
        LuGre<float>          f{p};
        CHECK(damp::isfinite(f.step(1e-42F, 1e-3F)));
        p.vs = 1e-42F; // whose reciprocal is past the range: no dip, and no NaN at rest
        LuGre<float> dipless{p};
        CHECK(dipless.step(0.0F, 1e-3F) == 0.0F);
        CHECK(damp::isfinite(dipless.step(0.1F, 1e-3F)));
        p.vs = guide.as<float>().vs;
        p.sigma0 = 1e36F;
        LuGre<float> stiff{p};
        CHECK(stiff.step(0.1F, 1e3F) == doctest::Approx(static_cast<float>(stribeck_force(guide, 0.1))).epsilon(1e-4));
    }

    TEST_CASE_TEMPLATE("a relaxation rate past the scalar's range is a settled bristle", T, float, double) {
        for (const double sigma1 : {0.0, 300.0}) {
            CAPTURE(sigma1);
            FrictionParams<T> p{.Fc = T(0.5), .Fs = T(0.8), .vs = T(0.01), .Fv = T(2), .sigma1 = T(sigma1)};
            p.sigma0 = damp::numeric_limits<T>::max() / T(100);
            LuGre<T> f{p};
            const T  force = f.step(T(1000), T(1e-3)); // sigma0*|v|/g overflows
            REQUIRE(damp::isfinite(force));
            CHECK(force == doctest::Approx(stribeck_force(p, T(1000))).epsilon(1e-5));
            CHECK(f.step(T(-1000), T(1e-3)) == doctest::Approx(-force).epsilon(1e-5));
        }
    }

    TEST_CASE("LuGre ticks in a constant expression") {
        static_assert([] {
            LuGre<double> friction{guide};
            for (int k = 0; k < 200; ++k) {
                static_cast<void>(friction.step(0.05, 1e-3));
            }
            return damp::abs(friction.force() - stribeck_force(guide, 0.05)) < 1e-3 * guide.Fs;
        }());
    }
}
