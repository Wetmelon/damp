// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Nested caps on one state (#254): design::DemandLimits, Teel's nested saturations read out of one
// finished LQ gain. A balancing robot's lean: the position, the speed, and the integral ask for at
// most 0.26 rad together, and the integral alone at most 0.14 of it. The oracles: the hand formula
// z_c = sat_0.26(−(K_p p + K_v v)/k_θ + sat_0.14(−K_ξ ξ/k_θ)) on every store, the design that boxes
// ξ at the share's value (the workaround that designs twice), and the hand-offset design about a
// point far from 0.

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.005; // [s] 200 Hz

// The balancer of checks/codegen: x = [p, v, θ, ω], one torque, y = p.
constexpr StateSpace kBalancer{
    .A = Matrix{{0.0, 1.0, 0.0, 0.0}, {0.0, -0.4, -2.0, 0.0}, {0.0, 0.0, 0.0, 1.0}, {0.0, 0.8, 40.0, 0.0}},
    .B = Matrix{{0.0}, {1.2}, {0.0}, {-4.0}},
    .C = Matrix{{1.0, 0.0, 0.0, 0.0}},
};
// The same plant with a push on the cart, a second input, for the simulation: holding against a push
// of −2 takes a lean of 0.2, more than the integral's share.
constexpr StateSpace kPushed{
    .A = kBalancer.A,
    .B = Matrix{{0.0, 0.0}, {1.2, 1.0}, {0.0, 0.0}, {-4.0, 0.0}},
    .C = kBalancer.C,
};

constexpr design::LQRCost         kCost{.Q = Matrix{{4.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 50.0, 0.0}, {0.0, 0.0, 0.0, 1.0}}, .R = 1.0};
constexpr design::ActuatorLimits  kTorque{.lower = {-6.0}, .upper = {6.0}};
constexpr design::IntegralAction  kIntegral{.Q = 200.0};
constexpr design::SetpointWeights kIntegralAlone{.b = 0.0}; // no feedforward: the law is u = −K·[x; ξ]
constexpr design::IntegralAction  kFedIntegral{.Q = 200.0}; // with feedforward; named: in a template clang deduces nothing from .Q (llvm/llvm-project#114870)
constexpr double                  kLean = 0.26;             // [rad] 15°
constexpr double                  kShare = 0.14;            // [rad] 8°
constexpr design::DemandLimit     kLeanCap{.state = 2, .outer = {0, 1, 4}, .lower = -kLean, .upper = kLean};
constexpr design::DemandLimit     kShareCap{.state = 2, .outer = {4}, .lower = -kShare, .upper = kShare};

constexpr auto kNested = design::state_feedback(kBalancer, kTs, kCost, kTorque, design::DemandLimits{kShareCap, kLeanCap}, kIntegral, kIntegralAlone);
constexpr auto kSingle = design::state_feedback(kBalancer, kTs, kCost, kTorque, kLeanCap, kIntegral, kIntegralAlone);
static_assert(kNested.success && kSingle.success);

// The workaround of #254: the lean cap, and the integrator's share of u bounded where its share of the
// lean is 0.14, k_θ times that, read off the first design's gain. The limits do not enter the Riccati equation, so the gain is the same.
constexpr auto kBoxed = [] {
    const double share = damp::abs(kSingle.state_gain()(0, 2)) * kShare;
    return design::state_feedback(kBalancer, kTs, kCost, kTorque, kLeanCap, kIntegral, kIntegralAlone, design::IntegralLimits{.lower = -share, .upper = share});
}();
static_assert(kBoxed.success);

/** @brief The hand formula: u = −K_θ θ − K_ω ω + k_θ·sat_lean(−(K_p p + K_v v)/k_θ + sat_share(−K_ξ ξ/k_θ)), into the torque limits. */
template<typename T>
T hand_command(const Matrix<1, 5, T>& K, const ColVec<4, T>& x, T xi, T lean, T share, bool& inner, bool& outer) {
    const T k = K(0, 2);
    const T d_share = -(K(0, 4) * xi) / k;
    const T d_lean = (-((K(0, 0) * x(0)) + (K(0, 1) * x(1))) / k) + damp::clamp(d_share, -share, share);
    inner = damp::abs(d_share) > share;
    outer = damp::abs(d_lean) > lean;
    const T u = -((K(0, 2) * x(2)) + (K(0, 3) * x(3))) + (k * damp::clamp(d_lean, -lean, lean));
    return damp::clamp(u, T{-6}, T{6});
}

/** @brief The plant with a push, sampled once, in double. */
const StateSpace<4, 2, 1, double>& pushed_model() {
    static const auto m = discretize(kPushed, kTs).value();
    return m;
}

/** @brief One step of the pushed plant from @p x under the torque @p u and the push @p push. */
ColVec<4> plant_step(const ColVec<4>& x, double u, double push) {
    const auto& m = pushed_model();
    return (m.A * x) + (m.B * ColVec{u, push});
}

/**
 * @brief Runs @p law (an LQI on the measured state) from a start 3 m short of the reference against a
 *        push, and checks each command against the hand formula on the law's own ξ.
 */
template<typename T, typename Law>
void check_hand(Law& law, const Matrix<1, 5, T>& K) {
    ColVec<4> x{-3.0, 0.0, 0.0, 0.0};
    int       inner_bound = 0;
    int       outer_bound = 0;
    for (int k = 0; k < 4000; ++k) {
        const double push = (k < 2000) ? -2.0 : 0.0;
        const auto   xt = damp::as<T>(x);
        law.update(xt);
        const T xi = law.integral.xi(0);
        bool    inner = false;
        bool    outer = false;
        const T expected = hand_command<T>(K, xt, xi, static_cast<T>(kLean), static_cast<T>(kShare), inner, outer);
        const T u = law.control(ColVec<1, T>{T{0}});
        T       terms = damp::abs(K(0, 4) * xi); // the command is what is left of K·[x; ξ]: held to its terms' rounding
        for (size_t i = 0; i < 4; ++i) {
            terms += damp::abs(K(0, i) * xt(i));
        }
        CHECK(within_ulps(u, expected, T{64}, T{1} + terms));
        inner_bound += inner ? 1 : 0;
        outer_bound += outer ? 1 : 0;
        law.predict();
        x = plant_step(x, static_cast<double>(u), push);
    }
    CHECK(inner_bound > 100); // each cap binds over the run
    CHECK(outer_bound > 100);
    CHECK(damp::abs(x(0)) < 1e-3); // and the law settles at the reference once the push is gone
}

/** @brief The largest |K_ξ ξ / K_θ| a law's integrator asks over a run against the push, and where p, θ settle under it. */
struct PushRun {
    double share{0};     ///< The largest lean the integral alone asks [rad]
    double lean{0};      ///< The largest lean the outer terms ask together [rad]
    double p_settled{0}; ///< p under the push, settled [m]
    double t_settled{0}; ///< θ under the push, settled [rad]
};

template<typename T, typename Law>
PushRun run_pushed(Law& law, const Matrix<1, 5, T>& K, ColVec<4, double>* path) {
    PushRun   out{};
    ColVec<4> x{};
    for (int k = 0; k < 6000; ++k) {
        law.update(damp::as<T>(x));
        const double xi = static_cast<double>(law.integral.xi(0));
        const double k_t = static_cast<double>(K(0, 2));
        const double share = -(static_cast<double>(K(0, 4)) * xi) / k_t;
        const double lean = (-((static_cast<double>(K(0, 0)) * x(0)) + (static_cast<double>(K(0, 1)) * x(1))) / k_t) + damp::clamp(share, -kShare, kShare);
        out.share = damp::max(out.share, damp::abs(share));
        out.lean = damp::max(out.lean, damp::abs(lean));
        const T u = law.control(ColVec<1, T>{T{0}});
        law.predict();
        x = plant_step(x, static_cast<double>(u), -2.0);
        path[k] = x;
    }
    out.p_settled = x(0);
    out.t_settled = x(2);
    return out;
}

// About a point far from 0: x_op = 4096 on the position and on the lean, so that a float law that
// formed anything absolute would round at 4096's ulp. The caps are absolute, the same 0.25 and
// 0.125 either side of the point's lean; the hand design holds them as deviations. No torque
// limit, so that the caps alone shape the command.
constexpr design::OperatingPoint kFar{.x = {4096.0, 0.0, 4096.0, 0.0}, .u = {2.0}, .y = {4096.0}};
constexpr auto                   kFarNested = design::state_feedback(
    kBalancer, kTs, kCost,
    design::DemandLimits{design::DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = 4095.75, .upper = 4096.25}, design::DemandLimit{.state = 2, .outer = {4}, .lower = 4095.875, .upper = 4096.125}},
    kIntegral, kIntegralAlone, kFar
);
constexpr auto kHandNested = design::state_feedback(
    kBalancer, kTs, kCost,
    design::DemandLimits{design::DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.25, .upper = 0.25}, design::DemandLimit{.state = 2, .outer = {4}, .lower = -0.125, .upper = 0.125}},
    kIntegral, kIntegralAlone
);
constexpr auto kHandFree = design::state_feedback(kBalancer, kTs, kCost, kIntegral, kIntegralAlone);
static_assert(kFarNested.success && kHandNested.success && kHandFree.success);

/** @brief A value handed over as a sensor's would be: through a volatile, out of the compiler's sight. */
inline float handed_over(float v) {
    volatile float h = v;
    return h;
}

/** @brief Ticks @p law about kFar and @p hand on the deviations, from a start far off, and compares the absolute commands; the caps bind on some ticks (the hand law without them commands otherwise). */
template<typename About, typename Hand>
void check_far(About& law, Hand& hand, const ColVec<4, float>& x_op, int ticks) {
    damp::Law<kHandFree, float> free;
    int                         capped = 0;
    const float                 u_op = static_cast<float>(kFar.u(0));
    const float                 y_op = static_cast<float>(kFar.y(0));
    const float                 largest_term = static_cast<float>(damp::abs(kHandNested.K(0, 0) * 30.0)); // K(0)*dx(0): 492, of which the command is what is left
    for (int k = 0; k < ticks; ++k) {
        const float            wave = damp::sin(0.013f * static_cast<float>(k));
        const ColVec<4, float> dx{30.0f * wave, 3.0f * damp::cos(0.021f * static_cast<float>(k)), 0.01f * wave, 0.02f * wave};
        ColVec<4, float>       x{};
        ColVec<4, float>       dx_hand{};
        for (size_t i = 0; i < 4; ++i) {
            x(i) = handed_over(x_op(i) + dx(i));
            dx_hand(i) = handed_over(x(i) - x_op(i));
        }
        const float r = handed_over(y_op + 0.5f);
        const float u = law.step(r, x);
        const float u_hand = hand.step(handed_over(r - y_op), dx_hand) + u_op;
        CHECK(within_ulps(u, u_hand, 4.0f, largest_term));
        capped += (damp::abs(u_hand - u_op - free.step(handed_over(r - y_op), dx_hand)) > 1e-3f) ? 1 : 0;
    }
    CHECK(capped > ticks / 10);
}

} // namespace

TEST_SUITE("Nested demand caps") {
    TEST_CASE_TEMPLATE("Nested caps are the hand formula's nested saturations, on the Law, ::Tunable, and ::Dense", T, float, double) {
        const Matrix<1, 5, T> K = damp::as<T>(kNested.K);
        {
            Law<kNested, T> law;
            check_hand<T>(law, K);
        }
        {
            typename Law<kNested, T>::Tunable law{};
            check_hand<T>(law, K);
        }
        {
            LQI law{damp::as<T>(kNested)}; // ::Dense, deduced
            static_assert(damp::is_same_v<decltype(law), typename Law<kNested, T>::Dense>);
            check_hand<T>(law, K);
        }
    }

    TEST_CASE_TEMPLATE("BalanceBot: nested caps hold the integral to its share as the twice-designed box on ξ does", T, float, double) {
        // The two designs agree while the share does not bind and settle at the same place: the box clamps
        // ξ itself, where the cap clamps ξ's share and holds ξ, which can pass the box by a tick before it
        // holds.
        static ColVec<4, double> nested_path[6000];
        static ColVec<4, double> boxed_path[6000];
        Law<kNested, T>          nested;
        Law<kBoxed, T>           boxed;
        const PushRun            a = run_pushed<T>(nested, damp::as<T>(kNested.K), nested_path);
        const PushRun            b = run_pushed<T>(boxed, damp::as<T>(kBoxed.K), boxed_path);
        CHECK(a.share <= kShare * 1.02); // a tick's step past its share at most
        CHECK(b.share <= kShare * (1.0 + 1e-5));
        CHECK(a.lean == doctest::Approx(b.lean).epsilon(1e-3));   // the outer terms ask past the lean cap, alike
        CHECK(a.t_settled == doctest::Approx(0.2).epsilon(1e-3)); // the lean that holds the push
        CHECK(a.t_settled == doctest::Approx(b.t_settled).epsilon(1e-3));
        CHECK(a.p_settled == doctest::Approx(b.p_settled).epsilon(1e-2)); // short of the reference by what 0.06 of lean asks of the position
        CHECK(damp::abs(a.p_settled) > 0.01);
        double worst = 0.0;
        for (int k = 0; k < 6000; ++k) {
            worst = damp::max(worst, damp::abs(nested_path[k](0) - boxed_path[k](0)));
        }
        CHECK(worst < 0.05); // [m] the two runs are one law but for a tick at the share
    }

    TEST_CASE_TEMPLATE("A target folded into a gain on r splits per cap: the Law against ::Dense, which forms the target, an LQR and an LQI with feedforward", T, float, double) {
        // The Law folds the target into one gain on y_ref and asks each cap its own share of it
        // (TargetFold::outer per cap); ::Dense forms x_t and reads z = x − x_t. One law: to rounding. The
        // output is twice the position, so that the target's position r/2 is a share of the gain on r.
        static constexpr StateSpace kGeared{.A = kBalancer.A, .B = kBalancer.B, .C = Matrix{{2.0, 0.0, 0.0, 0.0}}};
        static constexpr auto       kLqr = design::state_feedback(
            kGeared, kTs, kCost, design::TrackedOutputs{},
            design::DemandLimits{design::DemandLimit{.state = 2, .outer = {0, 1}, .lower = -kLean, .upper = kLean}, design::DemandLimit{.state = 2, .outer = {0}, .lower = -kShare, .upper = kShare}}
        );
        static constexpr auto kLqi = design::state_feedback(kBalancer, kTs, kCost, design::DemandLimits{kLeanCap, kShareCap}, kFedIntegral);
        static constexpr auto kLqrFree = design::state_feedback(kGeared, kTs, kCost, design::TrackedOutputs{});
        static_assert(decltype(detail::LqMatrices<kLqr, T>::kTargetOuter)::rows() == 2); // a share per cap, one input
        static constexpr auto kLqiFree = design::state_feedback(kBalancer, kTs, kCost, kFedIntegral);
        static_assert(kLqr.success && kLqi.success && kLqrFree.success && kLqiFree.success);
        const auto check = [](auto& law, auto& dense, auto& free) {
            int capped = 0;
            for (int k = 0; k < 2000; ++k) {
                const T            wave = damp::sin(static_cast<T>(0.011) * static_cast<T>(k));
                const T            r = static_cast<T>(3 * ((k / 500) % 2));
                const ColVec<4, T> x{T{2} * wave, static_cast<T>(0.5) * wave, static_cast<T>(0.01) * wave, T{0}};
                const T            u = law.step(r, x);
                CHECK(within_ulps(u, dense.step(r, x), T{64}, T{4}));
                capped += (damp::abs(u - free.step(r, x)) > static_cast<T>(1e-3)) ? 1 : 0;
            }
            CHECK(capped > 200); // the caps bind
        };
        {
            Law<kLqr, T>                 law;
            typename Law<kLqr, T>::Dense dense{damp::as<T>(kLqr)};
            Law<kLqrFree, T>             free;
            check(law, dense, free);
        }
        Law<kLqi, T>                 law;
        typename Law<kLqi, T>::Dense dense{damp::as<T>(kLqi)};
        Law<kLqiFree, T>             free;
        check(law, dense, free);
    }

    TEST_CASE("DemandLimits: one cap is the DemandLimit, caps are held innermost first, and a Law holds them in no storage") {
        static constexpr auto kOne = design::state_feedback(kBalancer, kTs, kCost, kTorque, design::DemandLimits{kLeanCap}, kIntegral, kIntegralAlone);
        static_assert(damp::is_same_v<decltype(kOne), decltype(kSingle)>);
        static_assert(sizeof(Law<kNested, float>) == sizeof(Law<kSingle, float>)); // constants of the type
        static constexpr auto kFlipped = design::state_feedback(kBalancer, kTs, kCost, kTorque, design::DemandLimits{kLeanCap, kShareCap}, kIntegral, kIntegralAlone);
        const auto            limits = detail::Access::limits(Law<kFlipped, float>{}).demand;
        CHECK(limits.lim.lower(0) == static_cast<float>(-kShare)); // the share's cap first, whatever the order given
        CHECK(limits.lim.upper(1) == static_cast<float>(kLean));
        CHECK(limits.outer(0, 4));
        CHECK(limits.outer(1, 4)); // the integrator is in both lists, its own in the inner one
        CHECK(limits.own(0, 4));
        CHECK_FALSE(limits.own(1, 4));
        CHECK(limits.own(1, 0));
        CHECK(limits.parent(0) == 1);
        CHECK(limits.parent(1) == 2);
        CHECK(limits.same(detail::Access::limits(Law<kNested, float>{}).demand));
        //! demand_limit() gives them back as options, innermost first, each list whole and then size_t(-1).
        const auto caps = Law<kFlipped, float>{}.demand_limit();
        static_assert(damp::is_same_v<damp::remove_cvref_t<decltype(caps)>, design::DemandLimits<2, 5, float>>);
        CHECK(caps.caps[0].upper == static_cast<float>(kShare));
        CHECK(caps.caps[1].upper == static_cast<float>(kLean));
        CHECK(caps.caps[0].outer[0] == 4);
        CHECK(caps.caps[0].outer[1] == static_cast<size_t>(-1));
        CHECK(caps.caps[1].outer[2] == 4); // of {0, 1, 4}
        CHECK(caps.caps[1].outer[3] == static_cast<size_t>(-1));
    }

    TEST_CASE("DemandLimits refuses caps that overlap in part, caps on two states, and a cap a DemandLimit would refuse") {
        const auto status = [](const auto& caps) { return design::state_feedback(kBalancer, kTs, kCost, caps, kIntegral, kIntegralAlone).status; };
        CHECK(status(design::DemandLimits{design::DemandLimit{.state = 2, .outer = {0, 1}}, design::DemandLimit{.state = 2, .outer = {1, 4}}}) == design::DesignStatus::invalid_parameter);
        CHECK(status(design::DemandLimits{design::DemandLimit{.state = 2, .outer = {0, 4}}, design::DemandLimit{.state = 1, .outer = {0}}}) == design::DesignStatus::invalid_parameter);
        CHECK(status(design::DemandLimits{kLeanCap, design::DemandLimit{.state = 2, .outer = {4, 4}}}) == design::DesignStatus::invalid_parameter);
        CHECK(status(design::DemandLimits{kLeanCap, design::DemandLimit{.state = 2, .outer = {2}}}) == design::DesignStatus::invalid_parameter); // asks of itself
        CHECK(status(design::DemandLimits{kLeanCap, design::DemandLimit{.state = 2, .outer = {4}, .lower = 1.0, .upper = -1.0}}) == design::DesignStatus::invalid_parameter);
        CHECK(status(design::DemandLimits{design::DemandLimit{.state = 2, .outer = {0}}, design::DemandLimit{.state = 2, .outer = {4}}}) == design::DesignStatus::ok); // disjoint: two caps side by side
        CHECK(status(design::DemandLimits{kLeanCap, kShareCap}) == design::DesignStatus::ok);
    }

    TEST_CASE("set_limits replaces the caps whole: ::Dense and ::Tunable take another nest, refuse a bad one, and turn them off") {
        LQI                        dense{kNested.as<float>()};
        LQI                        plain{kNested.as<float>()};
        const design::DemandLimits limits{design::DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.3f, .upper = 0.3f}, design::DemandLimit{.state = 2, .outer = {0}, .lower = -0.1f, .upper = 0.1f}};
        REQUIRE(dense.set_limits(limits));
        const auto held = detail::Access::limits(dense).demand;
        CHECK(held.own(0, 0)); // the position's cap, innermost
        REQUIRE(dense.set_limits(dense.demand_limit()));
        CHECK(detail::Access::limits(dense).demand.same(held)); // the getter's option goes back in and changes nothing
        const design::DemandLimits bad{design::DemandLimit{.state = 2, .outer = {0, 1}}, design::DemandLimit{.state = 2, .outer = {1, 4}}};
        CHECK_FALSE(dense.set_limits(bad));
        CHECK(detail::Access::limits(dense).demand.same(held)); // nothing changed
        const design::DemandLimits off{design::DemandLimit<1>{}, design::DemandLimit<1>{}};
        REQUIRE(dense.set_limits(off));
        REQUIRE(plain.set_limits(off));
        CHECK(dense.demand_limit().caps[1].state == static_cast<size_t>(-1));
        REQUIRE(dense.set_limits(dense.demand_limit())); // off, from the getter
        const ColVec<4, float> x{-3.0f, 0.0f, 0.0f, 0.0f};
        dense.update(x);
        plain.update(x);
        CHECK(within_ulps(dense.control(ColVec{0.0f}), plain.control(ColVec{0.0f}), 8.0f, 1.0f));

        Law<kNested, float>::Tunable tunable{};
        auto                         t = tunable.demand_limit();
        t.caps[0].lower = -0.1f; // a narrower share
        REQUIRE(tunable.set_limits(t));
        CHECK(tunable.demand_limit().caps[0].lower == -0.1f);
    }

    TEST_CASE("Nested caps about a point far from 0 are absolute: the hand-offset design on the Law, ::Tunable, and ::Dense, and set_operating_point and set_limits shift them") {
        const ColVec<4, float> x_op = kFar.x.as<float>();
        {
            Law<kFarNested, float>  law;
            Law<kHandNested, float> hand;
            check_far(law, hand, x_op, 3000);
        }
        {
            Law<kFarNested, float>::Tunable  law{};
            Law<kHandNested, float>::Tunable hand{};
            check_far(law, hand, x_op, 3000);
        }
        LQI law{kFarNested.as<float>()};
        LQI hand{kHandNested.as<float>()};
        CHECK(law.demand_limit().caps[1].lower == 4095.75f); // as given: absolute
        check_far(law, hand, x_op, 3000);

        // The point's lean moves by 0.125: the caps stay where they are, so as deviations they move by −0.125.
        const design::OperatingPoint<4, 1, 1, float> moved{.x = {4096.0f, 0.0f, 4096.125f, 0.0f}, .u = {2.0f}, .y = {4096.0f}};
        LQI                                          law2{kFarNested.as<float>()};
        LQI                                          hand2{kHandNested.as<float>()};
        REQUIRE(law2.set_operating_point(moved));
        auto shifted = hand2.demand_limit();
        shifted.caps[0].lower = -0.25f;
        shifted.caps[0].upper = 0.0f;
        shifted.caps[1].lower = -0.375f;
        shifted.caps[1].upper = 0.125f;
        REQUIRE(hand2.set_limits(shifted));
        CHECK(law2.demand_limit().caps[1].upper == 4096.25f); // still as given
        check_far(law2, hand2, moved.x, 3000);

        // New absolute caps at the far point: the law holds them less the point, as the hand law's deviations.
        LQI  law3{kFarNested.as<float>()};
        LQI  hand3{kHandNested.as<float>()};
        auto wider = law3.demand_limit();
        wider.caps[1].lower = 4095.5f;
        wider.caps[1].upper = 4096.5f;
        REQUIRE(law3.set_limits(wider));
        auto wider_hand = hand3.demand_limit();
        wider_hand.caps[1].lower = -0.5f;
        wider_hand.caps[1].upper = 0.5f;
        REQUIRE(hand3.set_limits(wider_hand));
        check_far(law3, hand3, x_op, 3000);
    }
}
