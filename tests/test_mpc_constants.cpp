// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_constants.cpp
 * @brief Law<kRes, T> of a constexpr MPC holds the QP's data as constants of the type (#487): its
 *        commands are those of ::Tunable and ::Dense in a loop at its limits, on each QP that a tick
 *        solves, and it holds the limits a set_limits can move as members and nothing else of the design.
 */

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/invariant_set.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.1;

/// A cart pushed by a force: its position and speed, the position read.
constexpr StateSpace kCart{.A = Matrix{{1.0, kTs}, {0.0, 1.0}}, .B = Matrix{{0.5 * kTs * kTs}, {kTs}}, .C = Matrix{{1.0, 0.0}}, .Ts = kTs};

/// The same cart with its speed read too.
constexpr StateSpace kCartBoth{.A = kCart.A, .B = kCart.B, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .Ts = kTs};

/// Wide enough to pull, tight enough that the loops below run at each of them.
constexpr design::MPCCost            kCost{.Qy = 1.0, .Rdu = 0.1};
constexpr design::ActuatorLimits     kForce{.lower = -1.0, .upper = 1.0};
constexpr design::ActuatorRateLimits kForceRate{.lower = -8.0, .upper = 8.0};
constexpr design::KalmanNoise        kNoise{.Q = diag(1e-4, 1e-3), .R = 1e-4};

constexpr auto kLimited = design::mpc<10, 4>(
    kCartBoth, design::MPCCost{.Qy = diag(1.0, 0.1), .Rdu = 0.01}, design::TrackedOutputs{0}, kForce, kForceRate, design::OutputLimits{.outputs = {1}, .lower = {-0.5}, .upper = {0.5}}
);
constexpr auto kPoint = design::mpc<10, 4>(
    kCart, kCost, design::TrackedOutputs{}, kForce, design::OperatingPoint{.x = ColVec{3.0, 0.0}, .u = ColVec{0.0}, .y = ColVec{3.0}}
);
constexpr auto kFiltered = design::mpc<10, 4>(
    kCart, kCost, kNoise, design::InputDisturbance{.walk = 0.1}, kForce, kForceRate, design::OperatingPoint{.x = ColVec{3.0, 0.0}, .u = ColVec{0.0}, .y = ColVec{3.0}}
);
constexpr auto kStepped = design::mpc<8, 3>(kCart, design::MPCCost{.Qy = 1.0, .Rdu = 0.001}, design::TrackedOutputs{}, design::IntegerInputs{0}, design::ActuatorLimits{.lower = -2.0, .upper = 2.0});
constexpr auto kFree = design::mpc<10, 4>(kCart, kCost, design::TrackedOutputs{});
constexpr auto kInvariant = design::mpc<4, 4>(kCart, kCost, kForce, design::InvariantSet<64>{}, design::TrackedOutputs{});
constexpr auto kOnline = design::mpc<5, 1>(kCart, design::MPCCost{.Qy = {}, .Rdu = 0.05}, design::ActuatorLimits{.lower = -0.5, .upper = 0.5});
constexpr auto kExplicit = design::explicit_mpc<8, 8>(
    kOnline,
    design::ExplicitRange{
        .state = Bounds{.lower = ColVec{-2.0, -2.0}, .upper = ColVec{2.0, 2.0}},
        .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
    }
);
static_assert(kLimited.success && kPoint.success && kFiltered.success && kStepped.success && kFree.success && kInvariant.success && kExplicit.success);

/// The three laws of one design in float, on the same readings.
template<const auto& Res>
struct Laws {
    Law<Res, float>                   constant{};
    typename Law<Res, float>::Tunable tunable{};
    typename Law<Res, float>::Dense   dense{Res.template as<float>()};

    /// One tick of each at @p args: the constant law's command, once the three agree to rounding.
    template<typename... Args>
    float step(const Args&... args) {
        const float u = constant.step(args...);
        CHECK(within_ulps(u, tunable.step(args...), 256.0F, 1.0F)); // the solve's rounding: the three are compiled apart, and may take the active sides in another order
        CHECK(within_ulps(u, dense.step(args...), 256.0F, 1.0F));
        CHECK(constant.last_qp_status() == tunable.last_qp_status());
        CHECK(constant.last_qp_status() == dense.last_qp_status());
        return u;
    }

    /// The same limits or operating point on each, which all three take or all three refuse.
    template<typename Set>
    bool all(const Set& set) {
        const bool taken = set(constant);
        CHECK(set(tunable) == taken);
        CHECK(set(dense) == taken);
        return taken;
    }
};

/// The cart's next state under the force @p u and the load @p d.
ColVec<2, float> pushed(const ColVec<2, float>& x, float u, float d = 0.0F) {
    return (kCart.A.as<float>() * x) + (kCart.B.as<float>() * ColVec{u + d});
}

} // namespace

TEST_CASE("MPC constants: at its limits on u, on its rate, and on an output, the Law commands what ::Tunable and ::Dense do") {
    static constinit Law<kLimited, float> law; // built at compile time
    CHECK(law.valid());

    Laws<kLimited>   laws;
    ColVec<2, float> x{0.0F, 0.0F};
    size_t           at_force = 0;
    size_t           at_speed = 0;
    for (size_t k = 0; k < 120; ++k) {
        const float ref = (k < 60) ? 1.5F : -0.5F;
        if (k == 30) {
            CHECK(laws.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = -0.6F, .upper = 0.6F}, design::OutputLimits{.outputs = {1}, .lower = {-0.3F}, .upper = {0.3F}}); }));
        }
        if (k == 40) { // refused, and nothing changed
            CHECK_FALSE(laws.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = 0.6F, .upper = -0.6F}); }));
        }
        const float u = laws.step(ref, x);
        at_force += (damp::abs(u) > ((k < 30) ? 0.999F : 0.599F)) ? 1U : 0U;
        at_speed += (damp::abs(x(1)) > 0.29F) ? 1U : 0U;
        CHECK(damp::abs(u) <= ((k < 30) ? 1.0F : 0.6F));
        x = pushed(x, u);
    }
    CHECK(at_force > 3);
    CHECK(at_speed > 10);
    CHECK(laws.constant.actuator_limits().upper[0] == 0.6F);
    CHECK(laws.constant.actuator_rate_limits().upper[0] == 8.0F);

    //! The solver forgets its last active set, and never the factor, which is the type's
    laws.constant.qp_solver().reset();
    laws.tunable.qp_solver().reset();
    laws.dense.qp_solver().reset();
    static_cast<void>(laws.step(1.5F, x));
    laws.all([](auto& l) {
        l.reset();
        return l.valid();
    });
    static_cast<void>(laws.step(1.5F, x));
}

TEST_CASE("MPC constants: a Preview reads the reference maps, which are the type's too") {
    Laws<kLimited>   laws;
    ColVec<2, float> x{0.0F, 0.0F};
    for (size_t k = 0; k < 60; ++k) {
        decltype(laws.constant)::Preview ahead{};
        for (size_t j = 0; j < ahead.size(); ++j) {
            ahead[j] = ColVec{(k + j < 30) ? 0.0F : 0.8F};
        }
        x = pushed(x, laws.step(ahead, x));
    }
    CHECK(x(0) == doctest::Approx(0.8F).epsilon(0.05));
}

TEST_CASE("MPC constants: about an operating point, which a law on the measured state still moves") {
    Laws<kPoint>     laws;
    ColVec<2, float> x{0.0F, 0.0F};
    for (size_t k = 0; k < 260; ++k) {
        if (k == 60) {
            CHECK(laws.all([](auto& l) { return l.set_operating_point(design::OperatingPoint{.x = ColVec{-1.0F, 0.0F}, .u = ColVec{0.25F}, .y = ColVec{-1.0F}}); }));
            CHECK(laws.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = -0.5F, .upper = 0.75F}); }));
        }
        x = pushed(x, laws.step((k < 60) ? 3.0F : -1.0F, x), (k < 60) ? 0.0F : -0.25F);
    }
    CHECK(x(0) == doctest::Approx(-1.0F).epsilon(0.02));
    CHECK(laws.constant.operating_point().u(0) == 0.25F);
}

TEST_CASE("MPC constants: with a filter, a disturbance model, and an operating point") {
    Laws<kFiltered>  laws;
    ColVec<2, float> x{3.0F, 0.0F};
    for (size_t k = 0; k < 200; ++k) {
        if (k == 100) {
            CHECK(laws.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = -0.8F, .upper = 0.8F}, design::ActuatorRateLimits{.lower = -4.0F, .upper = 4.0F}); }));
        }
        x = pushed(x, laws.step((k < 100) ? 5.0F : 4.0F, ColVec{x(0)}), 0.2F);
    }
    CHECK(x(0) == doctest::Approx(4.0F).epsilon(0.01)); // offset-free under the load
    CHECK(laws.constant.disturbance_estimate() == doctest::Approx(0.2F).epsilon(0.05));
}

TEST_CASE("MPC constants: with integer inputs, without a limit, and with an invariant set") {
    Laws<kStepped>   stepped;
    Laws<kFree>      free;
    Laws<kInvariant> invariant;
    ColVec<2, float> xs{0.0F, 0.0F};
    ColVec<2, float> xf{0.0F, 0.0F};
    ColVec<2, float> xi{-0.3F, 0.0F};
    for (size_t k = 0; k < 60; ++k) {
        if (k == 20) {
            CHECK(stepped.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = -1.0F, .upper = 1.0F}); }));
        }
        const float u = stepped.step(2.0F, xs);
        CHECK(u == static_cast<float>(static_cast<int>(u)));
        xs = pushed(xs, u);
        xf = pushed(xf, free.step(2.0F, xf));
        xi = pushed(xi, invariant.step(0.0F, xi));
        CHECK(within_ulps(free.constant.last_cost(), free.dense.last_cost(), 256.0F, 1.0F));
    }
    CHECK(xf(0) == doctest::Approx(2.0F).epsilon(0.05));

    //! The set was built for the design's limits: those are taken again, and others refused
    CHECK(invariant.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = -1.0F, .upper = 1.0F}); }));
    CHECK_FALSE(invariant.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = -0.5F, .upper = 0.5F}); }));
    CHECK(invariant.constant.actuator_limits().upper[0] == 1.0F);
}

TEST_CASE("MPC constants: an explicit law's limits are its regions', constants with the rest") {
    Laws<kExplicit>  laws;
    ColVec<2, float> x{1.5F, 0.5F};
    size_t           at_force = 0;
    for (size_t k = 0; k < 80; ++k) {
        const float u = laws.step(x);
        at_force += (damp::abs(u) > 0.499F) ? 1U : 0U;
        x = pushed(x, u);
    }
    CHECK(at_force > 3);
    CHECK(damp::abs(x(0)) < 0.1F);
    CHECK(laws.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = -0.5F, .upper = 0.5F}); }));
    CHECK_FALSE(laws.all([](auto& l) { return l.set_limits(design::ActuatorLimits{.lower = -0.4F, .upper = 0.4F}); }));
}

namespace {

/// The RAM of the QP's matrices of @p Res in float: what only ::Tunable and ::Dense hold.
template<const auto& Res>
constexpr size_t kMatrices = [] {
    using Qp = decltype(Res.template as<float>().mpc);
    return sizeof(Qp::H) + sizeof(Qp::F_x) + sizeof(Qp::F_r) + sizeof(Qp::F_ut) + sizeof(Qp::A_con) + sizeof(Qp::B_map);
}();

/// The RAM of the bounds and the limits in force of @p Res in float: what set_limits moves.
template<const auto& Res>
constexpr size_t kInForce = sizeof(decltype(Res.template as<float>().mpc)::b_bound);

template<const auto& Res>
constexpr bool holds_no_matrix = sizeof(Law<Res, float>) + kMatrices<Res> <= sizeof(typename Law<Res, float>::Tunable);

} // namespace

TEST_CASE("MPC constants: the RAM is the memory and the limits in force") {
    static_assert(holds_no_matrix<kLimited> && holds_no_matrix<kPoint> && holds_no_matrix<kFiltered> && holds_no_matrix<kStepped> && holds_no_matrix<kFree> && holds_no_matrix<kInvariant>);

    //! Where no set_limits moves a limit, the bounds and the limits are the type's too: less RAM than the bounds alone take
    static_assert(sizeof(Law<kInvariant, float>) < kInForce<kInvariant>);
    static_assert(sizeof(Law<kExplicit, float>) + sizeof(decltype(kExplicit.as<float>().mpc.mpc)) <= sizeof(Law<kExplicit, float>::Tunable));
}
