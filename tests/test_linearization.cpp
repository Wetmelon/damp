// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <type_traits>

#include "damp/controllers/state_feedback.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/status.hpp"
#include "damp/matlab.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;

TEST_SUITE("Linearization") {
    TEST_CASE("linearize computes A B C D at operating point") {
        auto dynamics = [](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<2> {
            return ColVec<2>{
                x(1, 0),
                std::sin(x(0, 0)) + (2.0 * u(0, 0))
            };
        };

        auto output = [](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<1> {
            return ColVec<1>{x(0, 0) + (3.0 * u(0, 0))};
        };

        const auto lin = design::linearize(dynamics, output, design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.0}}, design::JacobianStep{1e-6});

        CHECK(lin.A(0, 0) == doctest::Approx(0.0).epsilon(1e-6));
        CHECK(lin.A(0, 1) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(lin.A(1, 0) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(lin.A(1, 1) == doctest::Approx(0.0).epsilon(1e-6));

        CHECK(lin.B(0, 0) == doctest::Approx(0.0).epsilon(1e-6));
        CHECK(lin.B(1, 0) == doctest::Approx(2.0).epsilon(1e-6));

        CHECK(lin.C(0, 0) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(lin.C(0, 1) == doctest::Approx(0.0).epsilon(1e-6));
        CHECK(lin.D(0, 0) == doctest::Approx(3.0).epsilon(1e-6));
    }

    TEST_CASE("linearize captures nonzero-point Jacobian") {
        auto dynamics = [](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<2> {
            return ColVec<2>{
                x(1, 0),
                std::sin(x(0, 0)) + u(0, 0)
            };
        };

        auto output = [](const ColVec<2>& x, const ColVec<1>& /*u*/) -> ColVec<1> {
            return ColVec<1>{x(0, 0)};
        };

        const auto lin = design::linearize(dynamics, output, design::OperatingPoint{.x = {0.3, 0.0}}, design::JacobianStep{1e-6});

        CHECK(lin.A(1, 0) == doctest::Approx(std::cos(0.3)).epsilon(1e-6));
        CHECK(lin.C(0, 0) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(lin.D(0, 0) == doctest::Approx(0.0).epsilon(1e-6));
    }

    TEST_CASE("identity-output overload and to_state_space") {
        auto dynamics = [](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<2> {
            return ColVec<2>{x(1, 0), x(0, 0) + u(0, 0)};
        };

        const auto lin = design::linearize(dynamics, design::JacobianStep{1e-6});
        const auto sys = lin.to_state_space();

        CHECK(lin.C(0, 0) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(lin.C(1, 1) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(lin.D(0, 0) == doctest::Approx(0.0).epsilon(1e-6));
        CHECK(lin.D(1, 0) == doctest::Approx(0.0).epsilon(1e-6));

        CHECK(sys.A(0, 1) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(sys.B(1, 0) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(sys.Ts == doctest::Approx(0.0));
    }

    TEST_CASE("matlab linmod wrapper returns state-space") {
        auto dynamics = [](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<2> {
            return ColVec<2>{x(1, 0), x(0, 0) + (2.0 * u(0, 0))};
        };

        auto output = [](const ColVec<2>& x, const ColVec<1>& u) -> ColVec<1> {
            return ColVec<1>{x(0, 0) + u(0, 0)};
        };

        const ColVec x_op{0.0, 0.0};
        const ColVec u_op{0.0};

        const auto sys = matlab::linmod(dynamics, output, x_op, u_op, 1e-6);

        CHECK(sys.A(0, 1) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(sys.A(1, 0) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(sys.B(1, 0) == doctest::Approx(2.0).epsilon(1e-6));
        CHECK(sys.C(0, 0) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(sys.D(0, 0) == doctest::Approx(1.0).epsilon(1e-6));
    }

    TEST_CASE("linearize is accurate at a large operating point") {
        const auto f = [](const ColVec<1>& x, const ColVec<1>& u) {
            return ColVec<1>{(x(0) * x(0)) + (u(0) * u(0))};
        };
        const auto lin = design::linearize(f, design::OperatingPoint{.x = {1e10}, .u = {-3e10}});
        CHECK(lin.A(0, 0) == doctest::Approx(2e10).epsilon(1e-6));
        CHECK(lin.B(0, 0) == doctest::Approx(-6e10).epsilon(1e-6));
    }

    TEST_CASE("linearize reports its status; a non-finite model or step is refused") {
        const auto dynamics = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec<1>{-x(0) + u(0)}; };
        const auto output = [](const ColVec<1>& x, const ColVec<1>&) { return ColVec<1>{x(0)}; };
        const auto ok = design::linearize(dynamics, output, design::OperatingPoint{.x = {1.0}});
        CHECK(ok.success);
        CHECK(ok.status == design::DesignStatus::ok);
        const auto nan_model = [](const ColVec<1>& x, const ColVec<1>&) { return ColVec<1>{x(0) * runtime_nan()}; };
        CHECK(design::linearize(nan_model, output, design::OperatingPoint{.x = {1.0}}).status == design::DesignStatus::bad_weights);
        CHECK(design::linearize(dynamics, output, design::OperatingPoint{.x = {1.0}}, design::JacobianStep{runtime_nan()}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::linearize(dynamics, output, design::JacobianStep{0.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::linearize(dynamics, output, design::JacobianStep{-1e-6}).status == design::DesignStatus::invalid_parameter);
    }
}

namespace {

// A plain function and a lambda with a non-template call: their parameter types give NX and NU
constexpr ColVec<2, double> damped_pendulum(const ColVec<2, double>& x, const ColVec<1, double>& u) {
    return ColVec{x(1), (9.81 * damp::sin(x(0))) - (0.1 * x(1)) + u(0)};
}
constexpr ColVec<1, double> angle(const ColVec<2, double>& x, const ColVec<1, double>& /*u*/) {
    return ColVec{x(0)};
}

// The origin form, deduced from the function's types, at compile time
constexpr auto kAtOrigin = design::linearize(damped_pendulum, angle);
static_assert(kAtOrigin.success);
static_assert(decltype(kAtOrigin.operating_point)::states == 2 && decltype(kAtOrigin.operating_point)::inputs == 1);
static_assert(decltype(kAtOrigin.operating_point)::outputs == 1);
static_assert(kAtOrigin.operating_point.x(0) == 0.0 && kAtOrigin.operating_point.u(0) == 0.0);

// The same model at the origin, with the point written out: the same result, entry for entry
constexpr auto kExplicit = design::linearize(damped_pendulum, angle, design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.0}});
static_assert(kExplicit.A(0, 1) == kAtOrigin.A(0, 1) && kExplicit.A(1, 0) == kAtOrigin.A(1, 0) && kExplicit.A(1, 1) == kAtOrigin.A(1, 1));
static_assert(kExplicit.B(1, 0) == kAtOrigin.B(1, 0) && kExplicit.C(0, 0) == kAtOrigin.C(0, 0) && kExplicit.D(0, 0) == kAtOrigin.D(0, 0));

// An integer point is a double one, as in a Matrix literal
static_assert(design::linearize(damped_pendulum, design::OperatingPoint{.x = {0, 0}, .u = {0}}).success);

// The origin is an equilibrium of the pendulum: no drift, and at rest
static_assert(kAtOrigin.drift(0) == 0.0 && kAtOrigin.drift(1) == 0.0 && kAtOrigin.at_rest());

// With a torque and no angle to balance it, it is not: the linearization succeeds, and keeps ẋ there
constexpr auto kTorqued = design::linearize(damped_pendulum, angle, design::OperatingPoint{.x = {0.0, 0.0}, .u = {1.5}});
static_assert(kTorqued.success && kTorqued.drift(0) == 0.0 && kTorqued.drift(1) == 1.5 && !kTorqued.at_rest());

} // namespace

TEST_SUITE("Linearization at an OperatingPoint") {
    TEST_CASE_TEMPLATE("the origin form deduces NX and NU from a lambda's parameter types", T, float, double) {
        const auto f = [](const ColVec<2, T>& x, const ColVec<1, T>& u) { return ColVec{x(1), -damp::sin(x(0)) + u(0)}; };
        const auto lin = design::linearize(f);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(lin)>, design::LinearizationResult<2, 1, 2, T>>); // about no point
        static_assert(!std::remove_cvref_t<decltype(lin)>::about_point);
        REQUIRE(lin.success);
        // The point written out, as the old (f, x_op, u_op) call took it: the same Jacobians
        const auto explicit_zero = design::linearize(f, design::OperatingPoint{.x = {T{0}, T{0}}, .u = {T{0}}});
        CHECK(damp::test::within_ulps(lin.A, explicit_zero.A));
        CHECK(damp::test::within_ulps(lin.B, explicit_zero.B));
        CHECK(lin.A(1, 0) == doctest::Approx(-1.0).epsilon(static_cast<double>(damp::cbrt(damp::eps<T>()))));
        CHECK(lin.C(0, 0) == T{1}); // y = x: C = I exactly, from its own Jacobian
        CHECK(lin.D(1, 0) == T{0});
    }

    TEST_CASE_TEMPLATE("a generic model takes its sizes and scalar from the point", T, float, double) {
        const auto f = [](const auto& x, const auto& u) { return ColVec{x(1), -damp::sin(x(0)) + u(0)}; };
        const auto lin = design::linearize(f, design::OperatingPoint{.x = {T{0.5}, T{0}}, .u = {T{0}}});
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(lin)>, design::LinearizationResult<2, 1, 2, T, true>>); // about the point given
        REQUIRE(lin.success);
        CHECK(lin.A(1, 0) == doctest::Approx(-std::cos(0.5)).epsilon(static_cast<double>(damp::cbrt(damp::eps<T>()))));
        CHECK(lin.operating_point.x(0) == T{0.5});
        CHECK(lin.operating_point.y(0) == T{0.5}); // y = x there
    }

    TEST_CASE("a field left out is zero, sized from the model, and a point in another scalar is converted") {
        const auto lin = design::linearize(damped_pendulum, angle, design::OperatingPoint{.x = {0.5f, 0.0f}});
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(lin)>, design::LinearizationResult<2, 1, 1, double, true>>);
        CHECK(lin.success);
        CHECK(lin.operating_point.u(0) == 0.0);
        CHECK(lin.operating_point.x(0) == static_cast<double>(0.5f));
        CHECK(lin.operating_point.y(0) == static_cast<double>(0.5f));
    }

    TEST_CASE_TEMPLATE("a point deduces from ColVecs in hand, as from braces, a leading field left out as {}", T, float, double) {
        const ColVec<2, T>           x0{static_cast<T>(0.5), T{0}};
        const ColVec<1, T>           u0{static_cast<T>(-1.5)};
        const ColVec<1, T>           y0{static_cast<T>(0.5)};
        const design::OperatingPoint at{.x = x0, .u = u0};
        static_assert(std::is_same_v<std::remove_cv_t<decltype(at)>, design::OperatingPoint<2, 1, 0, T>>);
        CHECK(at.x(0) == x0(0));
        CHECK(at.u(0) == u0(0));
        const design::OperatingPoint with_y{.x = x0, .u = u0, .y = y0};
        static_assert(std::is_same_v<std::remove_cv_t<decltype(with_y)>, design::OperatingPoint<2, 1, 1, T>>);
        CHECK(with_y.y(0) == y0(0));
        const design::OperatingPoint loop{.x = {}, .u = u0, .y = y0}; // a relay test's: no state
        static_assert(std::is_same_v<std::remove_cv_t<decltype(loop)>, design::OperatingPoint<0, 1, 1, T>>);
        const design::OperatingPoint target{.x = {}, .u = {}, .y = {T{60}}}; // a trim's output target
        static_assert(std::is_same_v<std::remove_cv_t<decltype(target)>, design::OperatingPoint<0, 0, 1, T>>);
        const design::OperatingPoint no_input{.x = {T{1}, T{2}}, .u = {}, .y = {T{3}}};
        static_assert(std::is_same_v<std::remove_cv_t<decltype(no_input)>, design::OperatingPoint<2, 0, 1, T>>);
        CHECK(no_input.y(0) == T{3});
        // A Matrix expression deduces too, and the point is linearize's option as braces are
        const auto lin = design::linearize(damped_pendulum, design::OperatingPoint{.x = (x0 * T{2}).template as<double>(), .u = u0.template as<double>()});
        REQUIRE(lin.success);
        CHECK(lin.operating_point.x(0) == static_cast<double>(x0(0) * T{2}));
    }

    TEST_CASE("the result's point converts with .as<U>()") {
        const auto lin = design::linearize(damped_pendulum, angle, design::OperatingPoint{.x = {0.5, 0.25}, .u = {-1.0}}).as<float>();
        CHECK(lin.operating_point.x(1) == 0.25f);
        CHECK(lin.operating_point.u(0) == -1.0f);
        CHECK(lin.operating_point.y(0) == 0.5f);
        CHECK(lin.drift(0) == 0.25f); // θ̇ = ω: the drift converts with the rest
        CHECK_FALSE(lin.at_rest());
    }

    TEST_CASE_TEMPLATE("the result keeps the model's ẋ at the point, its drift: 0 at an equilibrium, f(x, u) anywhere else", T, float, double) {
        const T    g = static_cast<T>(9.81);
        const auto f = [g](const ColVec<2, T>& x, const ColVec<1, T>& u) { return ColVec{x(1), (g * damp::sin(x(0))) - (static_cast<T>(0.1) * x(1)) + u(0)}; };
        const T    theta = static_cast<T>(0.5);
        const T    hold = -g * damp::sin(theta); // the torque that balances gravity at θ

        // Held still at θ: at rest, to the rounding of the terms that form θ̈
        const auto held = design::linearize(f, design::OperatingPoint{.x = {theta, T{0}}, .u = {hold}});
        REQUIRE(held.success);
        CHECK(held.drift(0) == T{0});
        CHECK(damp::abs(held.drift(1)) <= T{4} * damp::eps<T>() * g);
        CHECK(held.at_rest());

        // The double's torque, rounded to T as a design in another scalar hands it over: still at rest
        const auto rounded = design::linearize(f, design::OperatingPoint{.x = {theta, T{0}}, .u = {static_cast<T>(-9.81 * std::sin(0.5))}});
        CHECK(rounded.at_rest());

        // With no torque it falls. The Jacobians are valid there and the linearization succeeds; the drift says it moves
        const auto falling = design::linearize(f, design::OperatingPoint{.x = {theta, T{0}}});
        REQUIRE(falling.success);
        CHECK(damp::test::within_ulps(falling.drift(1), g * damp::sin(theta), T{4}));
        CHECK_FALSE(falling.at_rest());
        CHECK(falling.A(1, 0) == doctest::Approx(static_cast<double>(held.A(1, 0))).epsilon(static_cast<double>(damp::cbrt(damp::eps<T>()))));

        // A part in a thousand off the angle that torque holds is not at rest, in float either
        for (const T off : {static_cast<T>(1e-3), static_cast<T>(-1e-3)}) {
            const auto near = design::linearize(f, design::OperatingPoint{.x = {theta + off, T{0}}, .u = {hold}});
            REQUIRE(near.success);
            CHECK_FALSE(near.at_rest());
        }

        // Nor is a point the model passes through at a speed, its acceleration 0
        const T    speed = static_cast<T>(0.25);
        const auto passing = design::linearize(f, design::OperatingPoint{.x = {theta, speed}, .u = {hold + (static_cast<T>(0.1) * speed)}});
        REQUIRE(passing.success);
        CHECK(passing.drift(0) == speed);
        CHECK_FALSE(passing.at_rest());
    }

    TEST_CASE_TEMPLATE("a point far from 0 is judged against its own terms: at rest to their rounding, whatever the units", T, float, double) {
        // ẋ = −k·(x − u): a first-order lag at x = u = 4096·k', where each term of ẋ is 1e6 and their difference rounds at 1e6·ε
        const T    k = static_cast<T>(250.0);
        const auto lag = [k](const ColVec<1, T>& x, const ColVec<1, T>& u) { return ColVec{(k * u(0)) - (k * x(0))}; };
        const T    level = static_cast<T>(4096.0);
        CHECK(design::linearize(lag, design::OperatingPoint{.x = {level}, .u = {level}}).at_rest());
        // One step of the scalar away: the terms' rounding, still at rest
        const T    next = level * (T{1} + damp::eps<T>());
        const auto ulp_off = design::linearize(lag, design::OperatingPoint{.x = {next}, .u = {level}});
        CHECK(ulp_off.drift(0) != T{0});
        CHECK(ulp_off.at_rest());
        // A part in a thousand away is not
        CHECK_FALSE(design::linearize(lag, design::OperatingPoint{.x = {level * static_cast<T>(1.001)}, .u = {level}}).at_rest());
    }

    TEST_CASE("a linearization that did not succeed, or none, is not at rest") {
        //! A default result holds zeros: a zero drift within a zero bound, which says nothing about a model.
        CHECK_FALSE(design::LinearizationResult<2, 1, 1>{}.at_rest());
        CHECK_FALSE(design::LinearizationResult<2, 1, 1, float>{}.at_rest());
        const auto refused = design::linearize(
            [](const ColVec<1, double>& x, const ColVec<1, double>& u) { return ColVec{u(0) - x(0)}; }, design::OperatingPoint{.x = {runtime_nan()}, .u = {0.0}}
        );
        CHECK_FALSE(refused.success);
        CHECK(refused.status == design::DesignStatus::invalid_parameter); // a point not finite, as every design refuses one
        CHECK_FALSE(refused.at_rest());
    }

    TEST_CASE("terms that cancel at the point and depend on neither x nor u are not in the bound: a true equilibrium is refused, and stated instead") {
        //! ẋ = (c + p) − c − x with c = 1e8 and p = 0.3: in exact arithmetic x = 0.3 is at rest, but
        //! the model's evaluation rounds c + p at c's resolution (1.5e-8 in double), and the Jacobians
        //! see only the −x term. The volatiles keep the model's own order of evaluation, which
        //! fast-math would otherwise regroup (to p − x, or to (c + p) − (c + x)).
        const double c = 1e8;
        const double p = 0.3;
        const auto   f = [c, p](const ColVec<1, double>& x, const ColVec<1, double>& u) {
            volatile double sum = c + p; // the model's own large intermediate
            volatile double net = sum - c;
            return ColVec{net - x(0) + (0.0 * u(0))};
        };
        const auto lin = design::linearize(f, design::OperatingPoint{.x = {p}, .u = {0.0}});
        REQUIRE(lin.success);
        CHECK(lin.drift(0) != 0.0); // the constants' rounding
        CHECK(damp::abs(lin.drift(0)) <= 1e-8);
        CHECK_FALSE(lin.at_rest()); // the bound is 6e-14 of the −x term
        //! The caller who knows the point is a rest point says so: the StateSpace with the point as an option, unchecked.
        const auto law = design::state_feedback(lin.to_state_space(), 0.01, design::LQRCost{.Q = 1.0, .R = 1.0}, design::OperatingPoint{.x = {p}, .u = {0.0}});
        CHECK(law.success);
        CHECK(design::state_feedback(lin, 0.01, design::LQRCost{.Q = 1.0, .R = 1.0}).status == design::DesignStatus::not_at_rest);
    }

    TEST_CASE("an ẋ that is not finite at the point is refused, where the model's own Jacobian is") {
        struct Broken {
            ColVec<1, double>              operator()(const ColVec<1, double>& x, const ColVec<1, double>& u) const { return ColVec{(x(0) * runtime_nan()) + u(0)}; }
            DynamicsJacobian<1, 1, double> jacobian(const ColVec<1, double>& /*x*/, const ColVec<1, double>& /*u*/) const { return {.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}}; }
        };
        const auto lin = design::linearize(Broken{}, design::OperatingPoint{.x = {1.0}, .u = {1.0}});
        CHECK_FALSE(lin.success);
        CHECK(lin.status == design::DesignStatus::bad_weights);
        CHECK_FALSE(lin.at_rest());
    }
}
