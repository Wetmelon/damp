// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// BrysonWeights and IntegralAction::integral_max: the design of the LQRCost they stand for, bit
// for bit, and their refusals.

#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/bryson_weights.hpp"
#include "damp/design/status.hpp"
#include "damp/matlab.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {

/** A cart on a track: position and velocity, a force in, the position out, continuous. */
template<typename T>
constexpr StateSpace<2, 1, 1, T> cart() {
    return {.A = Matrix<2, 2, T>{{T{0}, T{1}}, {T{0}, static_cast<T>(-0.4)}}, .B = Matrix<2, 1, T>{{T{0}}, {T{2}}}, .C = Matrix<1, 2, T>{{T{1}, T{0}}}};
}

/** The cart with its velocity read too, and a feedthrough of the force on it. */
template<typename T>
constexpr StateSpace<2, 1, 2, T> cart_two_outputs() {
    return {
        .A = Matrix<2, 2, T>{{T{0}, T{1}}, {T{0}, static_cast<T>(-0.4)}},
        .B = Matrix<2, 1, T>{{T{0}}, {T{2}}},
        .C = Matrix<2, 2, T>{{T{1}, T{0}}, {T{0}, T{1}}},
        .D = Matrix<2, 1, T>{{T{0}}, {static_cast<T>(0.1)}},
    };
}

/** The cart sampled at 10 ms, as a discrete plant. */
template<typename T>
constexpr StateSpace<2, 1, 1, T> discrete_cart() {
    return {
        .A = Matrix<2, 2, T>{{T{1}, static_cast<T>(0.01)}, {T{0}, static_cast<T>(0.996)}},
        .B = Matrix<2, 1, T>{{static_cast<T>(1e-4)}, {static_cast<T>(0.02)}},
        .C = Matrix<1, 2, T>{{T{1}, T{0}}},
        .Ts = static_cast<T>(0.01),
    };
}

/** Bryson's rule as a user writes it by hand. */
template<typename T>
constexpr T weight(T x) {
    return T{1} / (x * x);
}

/** Two designs whose gains and Riccati solutions are equal, bit for bit. */
template<typename A, typename B>
void check_same(const A& a, const B& b) {
    REQUIRE(a.success);
    REQUIRE(b.success);
    for (size_t i = 0; i < a.K.rows(); ++i) {
        for (size_t j = 0; j < a.K.cols(); ++j) {
            CHECK(a.K(i, j) == b.K(i, j));
        }
    }
    for (size_t i = 0; i < a.S.rows(); ++i) {
        for (size_t j = 0; j < a.S.cols(); ++j) {
            CHECK(a.S(i, j) == b.S(i, j));
        }
    }
}

template<typename T>
void check_states_bit_for_bit() {
    constexpr T kTs = static_cast<T>(0.01);
    const T     x0 = static_cast<T>(0.02);
    const T     x1 = static_cast<T>(0.5);
    const T     u0 = static_cast<T>(1.5);
    const auto  bryson = design::BrysonWeights{.x_max = {x0, x1}, .u_max = {u0}};
    const auto  cost = design::LQRCost{.Q = diag(weight(x0), weight(x1)), .R = weight(u0)};
    check_same(design::state_feedback(cart<T>(), kTs, bryson), design::state_feedback(cart<T>(), kTs, cost));
    check_same(design::state_feedback(discrete_cart<T>(), bryson), design::state_feedback(discrete_cart<T>(), cost));
    check_same(design::state_feedback(cart<T>(), bryson), design::state_feedback(cart<T>(), cost)); // the continuous gain alone

    // +Inf: don't care, weight 0
    const auto free_speed = design::BrysonWeights{.x_max = {x0, runtime_inf<T>()}, .u_max = {u0}};
    const auto no_speed = design::LQRCost{.Q = diag(weight(x0), T{0}), .R = weight(u0)};
    check_same(design::state_feedback(cart<T>(), kTs, free_speed), design::state_feedback(cart<T>(), kTs, no_speed));
}

template<typename T>
void check_outputs_bit_for_bit() {
    constexpr T kTs = static_cast<T>(0.01);
    const T     y0 = static_cast<T>(0.02);
    const T     y1 = static_cast<T>(0.3);
    const T     u0 = static_cast<T>(1.5);
    const auto  plant = cart_two_outputs<T>();
    const auto  bryson = design::BrysonWeights{.y_max = {y0, y1}, .u_max = {u0}};
    const auto  Qy = diag(weight(y0), weight(y1));
    const auto  R = Matrix<1, 1, T>{{weight(u0)}};
    const auto  cost = design::LQRCost{.Q = plant.C.transpose() * Qy * plant.C, .R = R + (plant.D.transpose() * Qy * plant.D), .N = plant.C.transpose() * Qy * plant.D};
    check_same(design::state_feedback(plant, kTs, bryson), design::state_feedback(plant, kTs, cost));
    check_same(design::state_feedback(plant, bryson), matlab::lqry(plant, Qy, R)); // MATLABÂ®'s lqry, on the continuous plant
}

constexpr double kTs = 0.01;
constexpr auto   kBryson = design::state_feedback(cart<double>(), kTs, design::BrysonWeights{.x_max = {0.02, 0.5}, .u_max = {1.5}});

} // namespace

TEST_SUITE("BrysonWeights") {
    TEST_CASE_TEMPLATE("a .u_max left out weighs nothing, as +Inf does and as on design::mpc", T, double, float) {
        const T    kTsT = static_cast<T>(kTs);
        const auto design_of = [&](const auto& spec) { return design::state_feedback(cart<T>(), kTsT, spec); };
        const auto left_out = design_of(design::BrysonWeights{.x_max = {static_cast<T>(0.02), static_cast<T>(0.5)}});
        const auto infinite = design_of(design::BrysonWeights{.x_max = {static_cast<T>(0.02), static_cast<T>(0.5)}, .u_max = {runtime_inf<T>()}});
        REQUIRE(left_out.success); // cheap control, which a sampled plant takes, as of an LQRCost without its R
        CHECK(left_out.K == infinite.K);
        CHECK(design::state_feedback(cart<T>(), design::BrysonWeights{.x_max = {T{1}, T{1}}}).status == design::DesignStatus::bad_weights); // the gain of a continuous plant divides by R
    }

    TEST_CASE("sizes and scalar deduce from the braces") {
        constexpr auto on_states = design::BrysonWeights{.x_max = {0.02, 0.5}, .u_max = {1.5}};
        constexpr auto on_outputs = design::BrysonWeights{.y_max = {0.02f}, .u_max = {1.5f, 3.0f}};
        static_assert(std::is_same_v<decltype(on_states), const design::BrysonWeights<2, 1, double, 0>>);
        static_assert(std::is_same_v<decltype(on_outputs), const design::BrysonWeights<0, 2, float, 1>>);
        static_assert(design::detail::state_feedback_spec::takes<design::BrysonWeights<2, 1>>);
        CHECK(on_states.x_max[1] == 0.5);
        CHECK(on_outputs.u_max[1] == 3.0f);
    }

    TEST_CASE("constexpr design, deployed as a Law") {
        static_assert(kBryson.success);
        static constinit Law<kBryson, float> law;
        law.update(ColVec{0.01f, 0.0f});
        CHECK(law.control() < 0.0f);
    }

    TEST_CASE("x_max is the LQRCost of 1/xÂ², bit for bit") {
        check_states_bit_for_bit<double>();
        check_states_bit_for_bit<float>();
    }

    TEST_CASE("y_max is lqry's cost of 1/yÂ², bit for bit") {
        check_outputs_bit_for_bit<double>();
        check_outputs_bit_for_bit<float>();
    }

    TEST_CASE("IntegralAction::integral_max is the .Q of 1/Î¾Â², bit for bit") {
        const auto bryson = design::BrysonWeights{.x_max = {0.02, 0.5}, .u_max = {1.5}};
        check_same(
            design::state_feedback(cart<double>(), kTs, bryson, design::IntegralAction{.integral_max = 0.004}),
            design::state_feedback(cart<double>(), kTs, bryson, design::IntegralAction{.Q = weight(0.004)})
        );
        const auto bryson_f = design::BrysonWeights{.x_max = {0.02f, 0.5f}, .u_max = {1.5f}};
        check_same(
            design::state_feedback(cart<float>(), 0.01f, bryson_f, design::IntegralAction{.integral_max = 0.004f}, design::AntiWindup{.tracking_time = 0.5f}),
            design::state_feedback(cart<float>(), 0.01f, bryson_f, design::IntegralAction{.Q = weight(0.004f)}, design::AntiWindup{.tracking_time = 0.5f})
        );
        // a ColVec of tolerances, on the outputs listed
        const auto two = cart_two_outputs<double>();
        check_same(
            design::state_feedback(two, kTs, bryson, design::IntegralAction{.integral_max = ColVec{0.004}, .outputs = {0}}),
            design::state_feedback(two, kTs, bryson, design::IntegralAction{.Q = Matrix{{weight(0.004)}}, .outputs = {0}})
        );
        constexpr auto ia = design::IntegralAction{.integral_max = ColVec{0.004, 0.1}, .outputs = {1, 0}};
        static_assert(ia.NI == 2 && ia.listed == 2);
    }

    TEST_CASE("a tolerance NaN, âˆ’Inf, zero, or negative is refused") {
        const double bad[] = {runtime_nan<double>(), -runtime_inf<double>(), 0.0, -0.1};
        for (const double x : bad) {
            CHECK(design::state_feedback(cart<double>(), kTs, design::BrysonWeights{.x_max = {0.02, x}, .u_max = {1.5}}).status == design::DesignStatus::bad_weights);
            CHECK(design::state_feedback(cart<double>(), kTs, design::BrysonWeights{.x_max = {0.02, 0.5}, .u_max = {x}}).status == design::DesignStatus::bad_weights);
            CHECK(design::state_feedback(cart_two_outputs<double>(), kTs, design::BrysonWeights{.y_max = {x, 0.3}, .u_max = {1.5}}).status == design::DesignStatus::bad_weights);
            CHECK(design::state_feedback(cart<double>(), kTs, design::BrysonWeights{.x_max = {0.02, 0.5}, .u_max = {1.5}}, design::IntegralAction{.integral_max = x}).status == design::DesignStatus::bad_weights);
        }
        const float bad_f = runtime_nan<float>();
        CHECK(design::state_feedback(cart<float>(), 0.01f, design::BrysonWeights{.x_max = {bad_f, 0.5f}, .u_max = {1.5f}}).status == design::DesignStatus::bad_weights);
        CHECK(design::state_feedback(discrete_cart<float>(), design::BrysonWeights{.x_max = {0.02f, 0.5f}, .u_max = {bad_f}}).status == design::DesignStatus::bad_weights);
        // 1/xÂ² not finite: refused, never an Inf weight
        CHECK(design::state_feedback(cart<double>(), kTs, design::BrysonWeights{.x_max = {1e-200, 0.5}, .u_max = {1.5}}).status == design::DesignStatus::bad_weights);
    }

    TEST_CASE_TEMPLATE("an input at +Inf is unweighted: cheap control where the plant is discrete or sampled, refused on a continuous gain (#485)", T, float, double) {
        constexpr T kTsT = static_cast<T>(0.01);
        const T     x0 = static_cast<T>(0.02);
        const T     x1 = static_cast<T>(0.5);
        const auto  free_input = design::BrysonWeights{.x_max = {x0, x1}, .u_max = {runtime_inf<T>()}};
        const auto  cheap = design::LQRCost{.Q = diag(weight(x0), weight(x1)), .R = T{0}};
        check_same(design::state_feedback(cart<T>(), kTsT, free_input), design::state_feedback(cart<T>(), kTsT, cheap));
        check_same(design::state_feedback(discrete_cart<T>(), free_input), design::state_feedback(discrete_cart<T>(), cheap));
        CHECK(design::state_feedback(cart<T>(), free_input).status == design::DesignStatus::bad_weights); // the CARE's gain divides by R
        // An integrator at +Inf is a mode at z = 1 the cost does not see.
        CHECK(design::state_feedback(cart<T>(), kTsT, design::BrysonWeights{.x_max = {x0, x1}, .u_max = {static_cast<T>(1.5)}}, design::IntegralAction{.integral_max = runtime_inf<T>()}).status == design::DesignStatus::bad_weights);
    }
}
