// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/kinematics/delta.hpp"
#include "damp/kinematics/machine_maps.hpp"
#include "damp/kinematics/pose.hpp"
#include "damp/math/geometry.hpp"
#include "damp/matrix/matrix.hpp"
#include "nonfinite.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::kinematics;

namespace {

// Reproducible LCG (no <random> dependence on platform).
struct Rng {
    uint64_t s{0x9E3779B97F4A7C15ull};
    double   operator()(double lo, double hi) {
        s = (s * 6364136223846793005ull) + 1442695040888963407ull;
        const double u = static_cast<double>(s >> 11) / static_cast<double>(1ull << 53);
        return lo + ((hi - lo) * u);
    }
};

constexpr double pi = 3.14159265358979323846;

/// The deltas of these cases, in mm.
template<typename T>
constexpr RotaryDeltaGeometry<T> rotary() {
    return {.base_side = T(200), .effector_side = T(80), .upper_arm = T(80), .forearm = T(280)};
}
template<typename T>
constexpr LinearDeltaGeometry<T> linear() {
    return {.base_radius = T(120), .effector_radius = T(30), .rod_length = T(250)};
}

} // namespace

TEST_SUITE("kinematics") {

    // ---- Pose foundation -----------------------------------------------------

    TEST_CASE("Pose: identity, compose, and inverse round-trip") {
        const auto   q = Quaternion<double>::from_axis_angle(Vec3<double>{0.0, 0.0, 1.0}, 0.7).value();
        Pose<double> p;
        p.translation = Translation3<double>(1.0, -2.0, 3.0);
        p.orientation = q;

        const Pose<double> id = p * p.inverse();
        CHECK(id.translation.norm() < 1e-12);
        CHECK(std::abs(std::abs(id.orientation.w()) - 1.0) < 1e-12);

        // identity is the neutral element
        const Pose<double> p2 = p * Pose<double>::identity();
        CHECK(p2.translation.distance(p.translation) < 1e-12);
    }

    TEST_CASE("Pose: transform_point matches translate-then-rotate, both ways") {
        const auto   q = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 0.0, 0.0}, pi / 2.0).value();
        Pose<double> p;
        p.translation = Translation3<double>(0.0, 0.0, 5.0);
        p.orientation = q;
        // 90° about x: (0,1,0) -> (0,0,1); then + translation
        const Vec3<double> out = p.transform_point(Vec3<double>{0.0, 1.0, 0.0});
        CHECK(out[0] == doctest::Approx(0.0));
        CHECK(out[1] == doctest::Approx(0.0));
        CHECK(out[2] == doctest::Approx(6.0));
        // round-trip through the inverse pose
        const Vec3<double> back = p.inverse().transform_point(out);
        CHECK(back[0] == doctest::Approx(0.0));
        CHECK(back[1] == doctest::Approx(1.0));
        CHECK(back[2] == doctest::Approx(0.0));
    }

    TEST_CASE("Pose: Transform4 export/import round-trips") {
        const auto   q = Quaternion<double>::from_axis_angle(Vec3<double>{0.3, 0.5, 0.8}, 1.1).value().normalized();
        Pose<double> p;
        p.translation = Translation3<double>(2.0, 3.0, -1.0);
        p.orientation = q;
        const Pose<double> r = Pose<double>::from_transform4(p.to_transform4());
        CHECK(r.translation.distance(p.translation) < 1e-9);
        // quaternion equal up to sign
        const double dotq = (r.orientation.w() * q.w()) + (r.orientation.x() * q.x()) + (r.orientation.y() * q.y()) + (r.orientation.z() * q.z());
        CHECK(std::abs(std::abs(dotq) - 1.0) < 1e-9);
    }

    TEST_CASE("Pose: as<float> preserves orientation then translation (designated-init order)") {
        const auto   q = Quaternion<double>::from_axis_angle(Vec3<double>{0.0, 0.0, 1.0}, 0.4).value();
        Pose<double> p;
        p.orientation = q;
        p.translation = Translation3<double>(1.5, -2.5, 3.5);
        const Pose<float> pf = p.as<float>();
        CHECK(pf.translation[0] == doctest::Approx(1.5f));
        CHECK(pf.translation[1] == doctest::Approx(-2.5f));
        CHECK(pf.translation[2] == doctest::Approx(3.5f));
        CHECK(pf.orientation.w() == doctest::Approx(static_cast<float>(q.w())));
        CHECK(pf.orientation.x() == doctest::Approx(static_cast<float>(q.x())));
        CHECK(pf.orientation.y() == doctest::Approx(static_cast<float>(q.y())));
        CHECK(pf.orientation.z() == doctest::Approx(static_cast<float>(q.z())));
        // Not identity orientation (guards against swapped members silently zeroing q)
        CHECK(std::abs(pf.orientation.w() - 1.0f) > 0.01f);
    }

    // ---- CoreXY / polar / Cartesian ------------------------------------------

    TEST_CASE("CoreXY: belt sum/difference and round-trip") {
        const auto m = CoreXY<double>::inverse({3.0, 1.0});
        REQUIRE(m);
        CHECK(m.values[0] == doctest::Approx(4.0));
        CHECK(m.values[1] == doctest::Approx(2.0));
        const auto pt = CoreXY<double>::forward(m.values);
        CHECK(pt[0] == doctest::Approx(3.0));
        CHECK(pt[1] == doctest::Approx(1.0));
    }

    TEST_CASE("Polar: known point and round-trip") {
        const auto ax = PolarMap<double>::inverse({0.0, 2.0});
        REQUIRE(ax);
        CHECK(ax.values[0] == doctest::Approx(2.0));
        CHECK(ax.values[1] == doctest::Approx(pi / 2.0));
        const auto pt = PolarMap<double>::forward(ax.values);
        CHECK(pt[0] == doctest::Approx(0.0));
        CHECK(pt[1] == doctest::Approx(2.0));
    }

    TEST_CASE("Cartesian: per-axis affine round-trip") {
        constexpr CartesianMap<3, double> m{{{{.gain = 2.0, .offset = 10.0}, {.gain = 0.5, .offset = -3.0}, {.gain = -1.0}}}};
        static_assert(m.valid());
        const damp::array<double, 3> act{4.0, 8.0, 5.0};
        const auto                   task = m.forward(act);
        CHECK(task[0] == doctest::Approx(18.0));
        CHECK(task[1] == doctest::Approx(1.0));
        CHECK(task[2] == doctest::Approx(-5.0));
        const auto back = m.inverse(task);
        REQUIRE(back);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(back.values[i] == doctest::Approx(act[i]));
        }
    }

    TEST_CASE("cartesian map: valid and as<float>; a map with an axis that has no inverse solves nothing") {
        const CartesianMap<2, double> m{{{{.gain = 0.01, .offset = 5.0}, {.gain = -2.0, .offset = 1.0}}}};
        CHECK(m.valid());
        const auto mf = m.as<float>();
        CHECK(mf.inverse(mf.forward({100.0F, 3.0F})).values[0] == doctest::Approx(100.0F).epsilon(1e-5));

        const CartesianMap<2, double> flat{{{{.gain = 0.0, .offset = 5.0}, {.gain = 1.0}}}};
        CHECK_FALSE(flat.valid());
        CHECK_FALSE(flat.as<float>().valid());
        CHECK(flat.inverse({7.0, 3.0}).status == SolutionStatus::invalid);
        CHECK_FALSE(CartesianMap<1, double>{{{{.gain = test::runtime_nan<double>()}}}}.valid());
        CHECK_FALSE(CartesianMap<2, double>{}.valid());
    }

    TEST_CASE_TEMPLATE("the maps that reach every point refuse one that is not finite", T, float, double) {
        const T nan = test::runtime_nan<T>();
        CHECK(CoreXY<T>::inverse({nan, T(1)}).status == SolutionStatus::invalid);
        CHECK(PolarMap<T>::inverse({T(1), nan}).status == SolutionStatus::invalid);
        CHECK(CartesianMap<1, T>{{{{.gain = T(2)}}}}.inverse({nan}).status == SolutionStatus::invalid);
    }

    // ---- Rotary delta --------------------------------------------------------

    TEST_CASE("rotary delta: forward->inverse round-trips over reachable angles") {
        const RotaryDelta<double> d(design::rotary_delta(rotary<double>()));
        REQUIRE(d.valid());
        Rng rng;
        int tested = 0;
        for (int i = 0; i < 2000; ++i) {
            const damp::array<double, 3> angles{rng(0.15, 0.9), rng(0.15, 0.9), rng(0.15, 0.9)};
            const auto                   fk = d.forward(angles);
            if (!fk) {
                continue;
            }
            const auto ik = d.inverse(fk.values);
            if (!ik) {
                continue;
            }
            for (size_t k = 0; k < 3; ++k) {
                CHECK(ik.values[k] == doctest::Approx(angles[k]).epsilon(1e-6));
            }
            ++tested;
        }
        REQUIRE(tested > 100); // the chosen geometry/range is mostly reachable
    }

    TEST_CASE("rotary delta: symmetric angles give an on-axis point") {
        const RotaryDelta<double> d(design::rotary_delta(rotary<double>()));
        const auto                fk = d.forward({0.5, 0.5, 0.5});
        REQUIRE(fk);
        CHECK(fk.values[0] == doctest::Approx(0.0).epsilon(1e-9));
        CHECK(fk.values[1] == doctest::Approx(0.0).epsilon(1e-9));
        CHECK(fk.values[2] < 0.0); // platform hangs below the base
    }

    TEST_CASE("rotary delta: a far target, and one the forearms cannot fold to, are out of reach") {
        const RotaryDelta<double> d(design::rotary_delta(rotary<double>()));
        CHECK(d.inverse({10000.0, 0.0, -100.0}).status == SolutionStatus::out_of_reach);
        // Each arm's platform joint is 35 mm in from its base joint: the forearm (280) cannot fold that short.
        CHECK(d.inverse({0.0, 0.0, 0.0}).status == SolutionStatus::out_of_reach);
    }

    TEST_CASE("rotary delta: coincident elbows have no forward solution, in float too") {
        // Bicep as long as the base offset, folded straight back: all three elbows at the centre.
        const RotaryDeltaGeometry<float> g{.base_side = 2.0F * damp::sqrt(3.0F) * 100.0F + 80.0F, .effector_side = 80.0F, .upper_arm = 100.0F, .forearm = 280.0F};
        const RotaryDelta<float>         d(design::rotary_delta(g));
        REQUIRE(d.valid());
        const float back = damp::numbers::pi_v<float>;
        CHECK(d.forward({back, back, back}).status == SolutionStatus::out_of_reach);
    }

    // ---- Linear delta --------------------------------------------------------

    TEST_CASE("linear delta: inverse->forward round-trips over the workspace") {
        const LinearDelta<double> d(design::linear_delta(linear<double>()));
        REQUIRE(d.valid());
        Rng rng;
        int tested = 0;
        for (int i = 0; i < 2000; ++i) {
            const Vec3<double> p{rng(-50.0, 50.0), rng(-50.0, 50.0), rng(-230.0, -170.0)};
            const auto         ik = d.inverse(p);
            if (!ik) {
                continue;
            }
            const auto fk = d.forward(ik.values);
            REQUIRE(fk);
            for (size_t k = 0; k < 3; ++k) {
                CHECK(fk.values[k] == doctest::Approx(p[k]).epsilon(1e-6));
            }
            ++tested;
        }
        REQUIRE(tested > 100);
    }

    TEST_CASE("linear delta: centered point lifts all carriages equally") {
        const LinearDelta<double> d(design::linear_delta(linear<double>()));
        const auto                ik = d.inverse({0.0, 0.0, -200.0});
        REQUIRE(ik);
        CHECK(ik.values[0] == doctest::Approx(ik.values[1]));
        CHECK(ik.values[1] == doctest::Approx(ik.values[2]));
    }

    TEST_CASE_TEMPLATE("linear delta: the forward solve does not depend on how high the carriages are", T, float, double) {
        const LinearDelta<T> d(design::linear_delta(linear<T>())); // mm
        const auto           low = d.inverse({T(20), T(-35), T(0)});
        REQUIRE(low);
        REQUIRE(d.forward(low.values));
        for (const T lift : {T(2048), T(65536)}) {
            CAPTURE(lift);
            auto h = low.values;
            for (T& x : h) {
                x += lift;
            }
            const auto up = d.forward(h);
            REQUIRE(up);
            // The heights as given are rounded at the lift's size, and the answer is no worse than a few of those.
            const T tol = T(8) * damp::eps<T>() * (lift + T(250));
            CHECK(damp::abs(up.values[0] - T(20)) <= tol);
            CHECK(damp::abs(up.values[1] + T(35)) <= tol);
            CHECK(damp::abs(up.values[2] - lift) <= tol);
        }
    }

    // ---- Both deltas ---------------------------------------------------------

    TEST_CASE_TEMPLATE("deltas: a target in reach may be outside the actuators' limits, and still has its values", T, float, double) {
        auto rg = rotary<T>();
        rg.limits = {.lower = T(0), .upper = T(1)};
        const RotaryDelta<T> rd(design::rotary_delta(rg));
        CHECK(rd.limits().upper[0] == T(1));
        const auto inside = rd.forward({T(0.5), T(0.6), T(0.7)});
        const auto past = rd.forward({T(0.5), T(1.1), T(0.7)});
        REQUIRE((inside && past));
        CHECK(rd.inverse(inside.values));
        const auto stopped = rd.inverse(past.values);
        CHECK(stopped.status == SolutionStatus::outside_limits);
        CHECK(stopped.values[1] == doctest::Approx(1.1).epsilon(1e-4));

        auto lg = linear<T>();
        lg.limits = {.lower = T(0), .upper = T(400)};
        const LinearDelta<T> ld(design::linear_delta(lg));
        CHECK(ld.inverse({T(0), T(0), T(100)}));
        const auto high = ld.inverse({T(0), T(0), T(300)});
        CHECK(high.status == SolutionStatus::outside_limits);
        CHECK(high.values[0] > T(400));
        CHECK(ld.limits().upper[0] == T(400));
    }

    TEST_CASE_TEMPLATE("design::rotary_delta and design::linear_delta refuse what no robot can be built on", T, float, double) {
        using design::DesignStatus;
        constexpr auto kRotary = design::rotary_delta(rotary<double>());
        constexpr auto kLinear = design::linear_delta(linear<double>());
        static_assert(kRotary.success && kLinear.success);
        CHECK(RotaryDelta<T>(kRotary.template as<T>()).valid());
        CHECK(LinearDelta<T>(kLinear.template as<T>()).valid());

        auto rg = rotary<T>();
        rg.upper_arm = T(0);
        CHECK(design::rotary_delta(rg).status == DesignStatus::invalid_parameter);
        rg = rotary<T>();
        rg.base_side = T(2000); // the base joints 554 mm out, the arms 360 mm long
        CHECK_FALSE(design::rotary_delta(rg).success);
        rg = rotary<T>();
        rg.limits = {.lower = T(1), .upper = T(0)};
        const auto refused = design::rotary_delta(rg);
        CHECK_FALSE(refused.success);
        CHECK_FALSE(RotaryDelta<T>(refused).valid());
        CHECK(RotaryDelta<T>(refused).inverse({T(0), T(0), T(-250)}).status == SolutionStatus::invalid);

        auto lg = linear<T>();
        lg.rod_length = T(80); // the towers stand 90 in from the effector's joints
        CHECK(design::linear_delta(lg).status == DesignStatus::invalid_parameter);
        lg = linear<T>();
        lg.effector_radius = lg.base_radius; // parallel rods
        CHECK_FALSE(design::linear_delta(lg).success);
        CHECK(LinearDelta<T>{}.forward({T(1), T(1), T(1)}).status == SolutionStatus::invalid);
    }

    TEST_CASE("non-finite guards and as<float>: deltas refuse NaN/Inf under -ffast-math") {
        const double nan = test::runtime_nan<double>();
        const double inf = test::runtime_inf<double>();

        CHECK(rotary<double>().as<float>().valid());
        CHECK_FALSE(RotaryDeltaGeometry<double>{nan, 80.0, 80.0, 280.0}.valid());
        const RotaryDelta<double> rd(design::rotary_delta(rotary<double>()));
        CHECK(rd.inverse({nan, 0.0, -200.0}).status == SolutionStatus::invalid);
        CHECK(rd.forward({0.5, inf, 0.5}).status == SolutionStatus::invalid);

        CHECK(linear<double>().as<float>().valid());
        CHECK_FALSE(LinearDeltaGeometry<double>{120.0, 30.0, inf}.valid());
        const LinearDelta<double> ld(design::linear_delta(linear<double>()));
        CHECK(ld.inverse({0.0, nan, -200.0}).status == SolutionStatus::invalid);
        CHECK(ld.forward({100.0, 100.0, nan}).status == SolutionStatus::invalid);
    }
}
