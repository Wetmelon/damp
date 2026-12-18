// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_trim.cpp
 * @brief design::trim: the operating point of a nonlinear model, from what is known of it
 */

#include <cmath>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/status.hpp"
#include "damp/design/trim.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/operating_point.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using design::DesignStatus;

namespace {

// A pendulum, θ from upright: m ℓ² θ̈ = m g ℓ sin θ − b θ̇ + τ. Held still at θ, τ = −m g ℓ sin θ.
constexpr double kM = 1.0;
constexpr double kG = 9.81;
constexpr double kL = 0.5;
constexpr double kB = 0.1;

template<typename T>
constexpr ColVec<2, T> pendulum(const ColVec<2, T>& x, const ColVec<1, T>& u) {
    const T mgl = static_cast<T>(kM * kG * kL);
    return ColVec{x(1), ((mgl * damp::sin(x(0))) - (static_cast<T>(kB) * x(1)) + u(0)) / static_cast<T>(kM * kL * kL)};
}

template<typename T>
constexpr T holding_torque(T theta) {
    return -static_cast<T>(kM * kG * kL) * damp::sin(theta);
}

// At compile time: θ held at 0.5 rad, θ̇ and τ found
constexpr auto kHeld = design::trim(pendulum<double>, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
static_assert(kHeld.success);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kHeld)>, design::TrimResult<2, 1, 0, double>>);
static_assert(kHeld.operating_point.x(0) == 0.5); // held: never moved

// The point trim found is the one linearize takes, and the model rests there
constexpr auto kLinearized = design::linearize(pendulum<double>, kHeld.operating_point);
static_assert(kLinearized.success && kLinearized.at_rest());

// A thermal model, ẋ = −(x − ambient)/τ + k u, read y = x: the heater's power at a temperature
constexpr ColVec<1, double> heater(const ColVec<1, double>& x, const ColVec<1, double>& u) {
    return ColVec{(-(x(0) - 20.0) / 300.0) + (0.05 * u(0))};
}
constexpr ColVec<1, double> sensor(const ColVec<1, double>& x, const ColVec<1, double>& /*u*/) {
    return ColVec{x(0)};
}

// A model with its own Jacobian: trim reads it, as linearize does
struct AnalyticCart {
    constexpr ColVec<2, double> operator()(const ColVec<2, double>& x, const ColVec<1, double>& u) const {
        return ColVec{x(1), (-2.0 * x(1) * x(1) * x(1)) + u(0)};
    }
    constexpr DynamicsJacobian<2, 1, double> jacobian(const ColVec<2, double>& x, const ColVec<1, double>& /*u*/) const {
        return {.A = Matrix{{0.0, 1.0}, {0.0, -6.0 * x(1) * x(1)}}, .B = Matrix<2, 1>{{0.0}, {1.0}}};
    }
};

} // namespace

TEST_SUITE("Trim") {
    TEST_CASE_TEMPLATE("the pendulum held at an angle: θ̇ = 0 and τ = −m g ℓ sin θ", T, float, double) {
        for (const double angle : {0.0, 0.3, 0.5, -1.2, 2.5}) {
            const T    theta = static_cast<T>(angle);
            const auto held = design::trim(pendulum<T>, design::OperatingPoint{.x = {theta, T{0}}}, design::FixedStates{0});
            CAPTURE(angle);
            REQUIRE(held.success);
            CHECK(held.status == DesignStatus::ok);
            CHECK(held.operating_point.x(0) == theta);
            // Within the rounding of the terms that form θ̈: m g ℓ |sin θ| and the torque
            const T scale = static_cast<T>(kM * kG * kL);
            CHECK(damp::abs(held.operating_point.u(0) - holding_torque(theta)) <= T{16} * damp::eps<T>() * scale);
            CHECK(damp::abs(held.operating_point.x(1)) <= T{16} * damp::eps<T>());
            CHECK(held.iterations <= 10);
        }
    }

    TEST_CASE_TEMPLATE("the torque given, the angle found near the guess", T, float, double) {
        const T    tau = static_cast<T>(-1.0);
        const auto held = design::trim(pendulum<T>, design::OperatingPoint{.x = {static_cast<T>(0.1), T{0}}, .u = {tau}}, design::FixedInputs{0});
        REQUIRE(held.success);
        const T expected = static_cast<T>(std::asin(1.0 / (kM * kG * kL))); // the root near 0, not π − it
        CHECK(damp::abs(held.operating_point.x(0) - expected) <= T{64} * damp::eps<T>());
        CHECK(held.operating_point.u(0) == tau);
    }

    TEST_CASE("an output held at its target: the heater's power at 60 °C") {
        const auto hot = design::trim(heater, sensor, design::OperatingPoint{.x = {}, .u = {}, .y = {60.0}});
        REQUIRE(hot.success);
        static_assert(decltype(hot.operating_point)::outputs == 1);
        CHECK(hot.operating_point.x(0) == doctest::Approx(60.0).epsilon(1e-12));
        CHECK(hot.operating_point.u(0) == doctest::Approx(40.0 / 300.0 / 0.05).epsilon(1e-12));
        CHECK(hot.operating_point.y(0) == doctest::Approx(60.0).epsilon(1e-12));
        // The same with the output listed
        const auto listed = design::trim(heater, sensor, design::OperatingPoint{.x = {}, .u = {}, .y = {60.0}}, design::TrackedOutputs{0});
        CHECK(listed.success);
        CHECK(listed.operating_point.u(0) == doctest::Approx(hot.operating_point.u(0)).epsilon(1e-12));
    }

    TEST_CASE("a given ẋ: a cart at a constant speed, the force that holds it") {
        const auto cruise = design::trim(AnalyticCart{}, design::FixedStates{0}, design::StateDerivative{3.0, 0.0});
        REQUIRE(cruise.success);
        CHECK(cruise.operating_point.x(1) == doctest::Approx(3.0).epsilon(1e-12));
        CHECK(cruise.operating_point.u(0) == doctest::Approx(54.0).epsilon(1e-12)); // 2·3³
    }

    TEST_CASE("a generic model takes its sizes from the point") {
        const auto f = [](const auto& x, const auto& u) { return ColVec{x(1), (-damp::sin(x(0))) + u(0)}; };
        const auto held = design::trim(f, design::OperatingPoint{.x = {0.25f, 0.0f}, .u = {0.0f}}, design::FixedStates{0});
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(held)>, design::TrimResult<2, 1, 0, float>>);
        REQUIRE(held.success);
        CHECK(damp::abs(held.operating_point.u(0) - damp::sin(0.25f)) <= 16.0f * damp::eps<float>());
    }

    TEST_CASE("a model with no equilibrium where asked is not converged, with the last iterate") {
        const auto f = [](const ColVec<1, double>& x, const ColVec<1, double>& u) { return ColVec{(x(0) * x(0)) + 1.0 + (0.0 * u(0))}; };
        const auto none = design::trim(f, design::OperatingPoint{.x = {2.0}}, design::FixedInputs{0});
        CHECK_FALSE(none.success);
        CHECK(none.status == DesignStatus::not_converged);
        CHECK(damp::abs(none.operating_point.x(0)) < 1.0); // toward the merit's minimum at 0
        // A guess in another basin: still certified or refused, never a non-root called success
        const auto pendulum_f = pendulum<double>;
        const auto far = design::trim(pendulum_f, design::OperatingPoint{.x = {0.5, 0.0}, .u = {100.0}}, design::FixedInputs{0});
        CHECK_FALSE(far.success); // |τ| past m g ℓ: no angle holds it
    }

    TEST_CASE_TEMPLATE("the point a converged trim found is at rest: the linearization there is one a design takes", T, float, double) {
        for (const double angle : {0.0, 0.3, 0.5, -1.2, 2.5}) {
            const T    theta = static_cast<T>(angle);
            const auto held = design::trim(pendulum<T>, design::OperatingPoint{.x = {theta, T{0}}}, design::FixedStates{0});
            CAPTURE(angle);
            REQUIRE(held.success);
            const auto lin = design::linearize(pendulum<T>, held.operating_point);
            REQUIRE(lin.success);
            CHECK(lin.at_rest()); // twice the bound the trim certified its residual to
            // The same point with the torque a part in a thousand of m g ℓ off is not
            auto off = held.operating_point;
            off.u(0) += static_cast<T>(1e-3 * kM * kG * kL);
            CHECK_FALSE(design::linearize(pendulum<T>, off).at_rest());
        }
        // An output held at its target, in another model's units
        const auto hot = design::trim(heater, sensor, design::OperatingPoint{.x = {}, .u = {}, .y = {60.0}});
        REQUIRE(hot.success);
        CHECK(design::linearize(heater, sensor, hot.operating_point).at_rest());
    }

    TEST_CASE("a trim with a StateDerivative, or one that did not converge, gives a point that is not at rest") {
        // The cart cruising at 3: the trim converged on ẋ = [3, 0], which the linearization there keeps as its drift
        const auto cruise = design::trim(AnalyticCart{}, design::FixedStates{0}, design::StateDerivative{3.0, 0.0});
        REQUIRE(cruise.success);
        const auto moving = design::linearize(AnalyticCart{}, cruise.operating_point);
        REQUIRE(moving.success);
        CHECK(moving.drift(0) == doctest::Approx(3.0).epsilon(1e-12));
        CHECK(damp::abs(moving.drift(1)) <= 1e-9);
        CHECK_FALSE(moving.at_rest());

        // No equilibrium where asked: the trim says not_converged, and its last iterate is not at rest either.
        // The linearization reads the model again there and succeeds: the trim's status is the trim's to test.
        const auto f = [](const ColVec<1, double>& x, const ColVec<1, double>& u) { return ColVec{(x(0) * x(0)) + 1.0 + (0.0 * u(0))}; };
        const auto none = design::trim(f, design::OperatingPoint{.x = {2.0}}, design::FixedInputs{0});
        REQUIRE(none.status == DesignStatus::not_converged);
        const auto at_last = design::linearize(f, none.operating_point);
        CHECK(at_last.success);
        CHECK(at_last.drift(0) >= 1.0); // x² + 1
        CHECK_FALSE(at_last.at_rest());
    }

    TEST_CASE_TEMPLATE("a model that rounds its state at a large offset's resolution: not converged, and certified with a RestTolerance whose linearization is at rest (#399)", T, float, double) {
        //! ẋ = ((c + x) − c) − p, the state carried on an offset c whose resolution is 2⁻¹⁰ in either
        //! scalar: f is a staircase, and no x brings |ẋ| below 0.2·2⁻¹⁰ = 2e-4 at p = 0.3. The bound,
        //! from the slope 1, is 128·ε; the volatiles keep the order fast-math would regroup.
        const T    c = T{1} / (T{1024} * damp::eps<T>());
        const T    p = static_cast<T>(0.3);
        const auto f = [c, p](const ColVec<1, T>& x, const ColVec<1, T>& u) {
            volatile T sum = c + x(0);
            volatile T net = sum - c;
            return ColVec{net - p + (T{0} * u(0))};
        };
        const design::JacobianStep<T> step{static_cast<T>(1e-2)}; // ten of the staircase's steps, so its slope shows
        const design::RestTolerance   tolerance{.drift = {static_cast<T>(1e-3)}};
        const auto                    bare = design::trim(f, design::FixedInputs{0}, step);
        CHECK(bare.status == DesignStatus::not_converged);
        const auto held = design::trim(f, design::FixedInputs{0}, step, tolerance);
        REQUIRE(held.success);
        CHECK(damp::abs(held.operating_point.x(0) - p) <= static_cast<T>(1e-3)); // the step of the staircase nearest p
        const ColVec<1, T> r = f(held.operating_point.x, held.operating_point.u);
        CHECK(damp::abs(r(0)) <= static_cast<T>(2.5e-4)); // as near as the model resolves, not at the tolerance's edge
        //! The linearization there, given the same tolerance, is at rest, and a design takes it; without it, not
        const auto lin = design::linearize(f, held.operating_point, step, tolerance);
        CHECK(lin.at_rest());
        CHECK_FALSE(design::linearize(f, held.operating_point, step).at_rest());
    }

    TEST_CASE_TEMPLATE("an output held at a target it reads at a large offset's resolution: certified with the output's RestTolerance (#399)", T, float, double) {
        //! ẋ = u − x, y = ((c + x) − c): the target 0.3 is met to the staircase's step, 2e-4, not to its rounding
        const T    c = T{1} / (T{1024} * damp::eps<T>());
        const auto f = [](const ColVec<1, T>& x, const ColVec<1, T>& u) { return ColVec{u(0) - x(0)}; };
        const auto h = [c](const ColVec<1, T>& x, const ColVec<1, T>& /*u*/) {
            volatile T sum = c + x(0);
            volatile T net = sum - c;
            return ColVec{T{net}};
        };
        const design::OperatingPoint  target{.x = {}, .u = {}, .y = {static_cast<T>(0.3)}};
        const design::JacobianStep<T> step{static_cast<T>(1e-2)};
        CHECK(design::trim(f, h, target, step).status == DesignStatus::not_converged);
        CHECK(design::trim(f, h, target, step, design::RestTolerance{.drift = {static_cast<T>(1e-3)}}).status == DesignStatus::not_converged); // the drift's is not the output's
        const auto met = design::trim(f, h, target, step, design::RestTolerance{.drift = {}, .output = {static_cast<T>(1e-3)}});
        REQUIRE(met.success);
        CHECK(damp::abs(met.operating_point.y(0) - static_cast<T>(0.3)) <= static_cast<T>(2.5e-4));
        CHECK(design::linearize(f, h, met.operating_point).at_rest()); // ẋ = u − x rests exactly: the tolerance was the output's
    }

    TEST_CASE("an output held within a RestTolerance narrower than its stair, on the stair's edge: ẋ finished (#442)") {
        //! ẋ = u − x and y = (c + x) − c, read in stairs of q. Minimizing |y − target| leaves x exactly
        //! on the edge between two stairs, where an ulp of x the wrong way moves y by a whole stair,
        //! past the tolerance. The step that finishes ẋ moves u alone.
        for (int e = 10; e <= 18; ++e) {
            for (const double target : {0.003, 0.01, 0.3, 1.7, 100.3}) {
                for (const double step : {1e-2, 3e-2, 1e-1}) {
                    CAPTURE(e);
                    CAPTURE(target);
                    CAPTURE(step);
                    const double c = std::ldexp(1.0, 52 - e); // a stair is 2^−e, the spacing of doubles at c
                    const auto   f = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{u(0) - x(0)}; };
                    const auto   h = [c](const ColVec<1>& x, const ColVec<1>& /*u*/) {
                        volatile double sum = c + x(0);
                        volatile double net = sum - c;
                        return ColVec{double{net}};
                    };
                    const auto met = design::trim(f, h, design::OperatingPoint{.x = {}, .u = {}, .y = {target}}, design::JacobianStep<double>{step}, design::RestTolerance{.drift = {}, .output = {1e-5}});
                    if (damp::abs(met.operating_point.y(0) - target) <= 1e-5) { // a stair lies within the tolerance
                        CHECK(met.success);
                        CHECK(damp::abs(met.operating_point.u(0) - met.operating_point.x(0)) <= 1e-13 * (1.0 + target));
                    } else {
                        CHECK(met.status == DesignStatus::not_converged);
                    }
                }
            }
        }
    }

    TEST_CASE("an output held just past the edge of its stair: the steps that only creep do not spend the trim") {
        //! ẋ = (v + u/10, u − sin p − v/2) and an output in stairs of q, its target a thousandth of a stair
        //! off one. The output's residual kept each step helping a little, and one trim in ten ran out of them.
        const auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec<2>{x(1) + (0.1 * u(0)), u(0) - damp::sin(x(0)) - (0.5 * x(1))}; };
        for (const double q : {0.0625, 0.03125, 0.015625}) {
            const auto h = [q](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec<1>{q * damp::floor(((x(0) + (0.3 * x(0) * x(0) * x(0))) / q) + 0.5)}; };
            for (int stair = -40; stair <= 40; ++stair) {
                CAPTURE(q);
                CAPTURE(stair);
                const double target = (static_cast<double>(stair) + 0.001) * q;
                const auto   met = design::trim(
                    f, h, design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.0}, .y = {target}}, design::JacobianStep<double>{0.05},
                    design::RestTolerance{.drift = {}, .output = {0.45 * q}}
                );
                REQUIRE(met.success);
                CHECK(damp::abs(met.operating_point.y(0) - target) <= 0.45 * q);
                const auto drift = f(met.operating_point.x, met.operating_point.u);
                CHECK(damp::max(damp::abs(drift(0)), damp::abs(drift(1))) <= 1e-13);
            }
        }
    }

    TEST_CASE_TEMPLATE("an output within its RestTolerance when a step below rounding stalls the search: held, and ẋ finished (#399)", T, float, double) {
        //! The same model on a staircase of 2⁻¹³ with the target 0.003. In double every step is taken,
        //! each smaller than the last, until one is below rounding with u − x still at 9e-7: the hold
        //! starts there, as where no step lowers the merit, and takes ẋ to 0
        const T    c = T{1} / (T{8192} * damp::eps<T>());
        const auto f = [](const ColVec<1, T>& x, const ColVec<1, T>& u) { return ColVec{u(0) - x(0)}; };
        const auto h = [c](const ColVec<1, T>& x, const ColVec<1, T>& /*u*/) {
            volatile T sum = c + x(0);
            volatile T net = sum - c;
            return ColVec{T{net}};
        };
        const design::OperatingPoint  target{.x = {}, .u = {}, .y = {static_cast<T>(0.003)}};
        const design::JacobianStep<T> step{static_cast<T>(3e-2)};
        const auto                    met = design::trim(f, h, target, step, design::RestTolerance{.drift = {}, .output = {static_cast<T>(1e-3)}});
        REQUIRE(met.success);
        CHECK(damp::abs(met.operating_point.y(0) - static_cast<T>(0.003)) <= static_cast<T>(1e-3));
        CHECK(design::linearize(f, h, met.operating_point).at_rest());
    }

    TEST_CASE_TEMPLATE("a held output whose Jacobian row is zero freezes no unknown (#494)", T, float, double) {
        //! ẋ = x³ + x − 1 reads x alone, and the output is u in stairs of 1/16, flat to the differences:
        //! its residual swamps the merit, and the hold that then finishes ẋ must leave x free
        const auto f = [](const ColVec<1, T>& x, const ColVec<1, T>& /*u*/) { return ColVec{T{(x(0) * x(0) * x(0)) + x(0) - T{1}}}; };
        const auto stair = [](T v) { return damp::floor(v * T{16}) / T{16}; };
        const auto h = [stair](const ColVec<1, T>& /*x*/, const ColVec<1, T>& u) { return ColVec{T{stair(u(0))}}; };
        const auto flat = design::trim(f, h, design::OperatingPoint{.x = {T{0.5}}, .u = {static_cast<T>(0.53)}, .y = {static_cast<T>(0.51)}}, design::JacobianStep<T>{static_cast<T>(1e-3)}, design::RestTolerance{.drift = {}, .output = {static_cast<T>(0.05)}});
        CHECK(flat.success);
        CHECK(damp::abs(f(flat.operating_point.x, flat.operating_point.u)(0)) <= T{8} * damp::eps<T>());
    }

    TEST_CASE("an index past its field or listed twice is refused with bad_index_lists, in every list") {
        CHECK(design::trim(pendulum<double>, design::FixedStates{2}).status == DesignStatus::bad_index_lists);
        CHECK(design::trim(pendulum<double>, design::FixedInputs{1}).status == DesignStatus::bad_index_lists);
        CHECK(design::trim(heater, sensor, design::TrackedOutputs{1}).status == DesignStatus::bad_index_lists);
        const auto two_inputs = [](const ColVec<2, double>& x, const ColVec<2, double>& u) { return ColVec{x(1) + u(0), -x(0) + u(1)}; };
        CHECK(design::trim(two_inputs, design::FixedStates{0, 1}).success);
        CHECK(design::trim(two_inputs, design::FixedStates{0, 0}).status == DesignStatus::bad_index_lists);
    }

    TEST_CASE("a guess or a target that is not finite is refused with invalid_parameter, as every design refuses such a point") {
        CHECK(design::trim(pendulum<double>, design::OperatingPoint{.x = {damp::test::runtime_nan(), 0.0}}, design::FixedStates{0}).status == DesignStatus::invalid_parameter);
        CHECK(design::trim(pendulum<double>, design::OperatingPoint{.x = {0.5, 0.0}, .u = {damp::test::runtime_inf()}}, design::FixedStates{0}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE("a non-finite model at the guess is refused with non_finite_model") {
        const auto f = [](const ColVec<1, double>& x, const ColVec<1, double>& u) { return ColVec{(x(0) * damp::test::runtime_nan()) + u(0)}; };
        CHECK(design::trim(f, design::FixedInputs{0}).status == DesignStatus::non_finite_model);
    }

    TEST_CASE("the result converts with .as<U>()") {
        const auto held = kHeld.as<float>();
        CHECK(held.success);
        CHECK(held.operating_point.x(0) == 0.5f);
        CHECK(held.operating_point.u(0) == static_cast<float>(kHeld.operating_point.u(0)));
        CHECK(held.iterations == kHeld.iterations);
    }
}
