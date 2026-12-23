// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::StateLimits on an LQ law (#701): the reference of one state, its own x*_s and what the gain's
// outer terms ask on top of it, clamped into the limits. The oracles: the hand formula
// r = x*_s − K_o·(z − z*)/k_s, u = u* − K_in·z + k_s·(clamp(r) − x*_s), on every store, and the hand-offset
// design about a point far from 0. The plants: a balancing robot whose position, speed, and integral
// ask for a lean, and an oven whose load asks for the element's temperature, which the target of y_ref
// moves.

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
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
constexpr double                  kLean = 0.26;             // [rad] 15°
constexpr double                  kShare = 0.14;            // [rad] 8°
constexpr design::StateLimits     kLeanLimit{.states = {2}, .outer = {0, 1, 4}, .lower = {-kLean}, .upper = {kLean}};

constexpr auto kRobot = design::state_feedback(kBalancer, kTs, kCost, kTorque, kLeanLimit, kIntegral, kIntegralAlone);
static_assert(kRobot.success);

// The integral alone may ask for 0.14 of the lean: its share of u is bounded at k_θ times that, read off
// the first design's gain. The limits do not enter the Riccati equation, so the gain is the same.
constexpr auto kShared = [] {
    const double share = damp::abs(kRobot.state_gain()(0, 2)) * kShare;
    return design::state_feedback(kBalancer, kTs, kCost, kTorque, kLeanLimit, kIntegral, kIntegralAlone, design::IntegralLimits{.lower = -share, .upper = share});
}();
static_assert(kShared.success);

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

/** @brief What a run saw: the ticks on which the limit bound, and the farthest lean the law asked for, read off its commands [rad]. */
struct Asked {
    int    bound{0};
    double farthest{0.0};
};

/**
 * @brief Runs @p law (kRobot, on the measured state) from 3 m short of the reference against a push, the
 *        lean's own reference at @p lean_ref, and checks each command against the hand formula on the
 *        law's own ξ: u = −K_θ·(θ − clamp(r)) − K_ω·ω, r = lean_ref − (K_p·p + K_v·v + K_ξ·ξ)/K_θ.
 */
template<typename T, typename L>
Asked check_robot(L& law, double lean_ref) {
    const Matrix<1, 5, T> K = damp::as<T>(kRobot.K);
    const T               own = static_cast<T>(lean_ref);
    const T               lean = static_cast<T>(kLean);
    ColVec<4>             x{-3.0, 0.0, 0.0, 0.0};
    Asked                 out{};
    for (int k = 0; k < 4000; ++k) {
        const double       push = (k < 2000) ? -2.0 : 0.0;
        const auto         xt = damp::as<T>(x);
        const ColVec<4, T> x_ref{T{0}, T{0}, own, T{0}};
        law.update(xt);
        const T xi = law.integral.xi(0);
        const T r = own - (((K(0, 0) * xt(0)) + (K(0, 1) * xt(1)) + (K(0, 4) * xi)) / K(0, 2));
        const T held = damp::clamp(r, -lean, lean);
        const T expected = -((K(0, 2) * (xt(2) - held)) + (K(0, 3) * xt(3)));
        const T u = law.control(ColVec<1, T>{T{0}}, x_ref, ColVec<1, T>{T{0}});
        T       terms = damp::abs(K(0, 4) * xi); // the command is what is left of K·[x; ξ]: held to its terms' rounding
        for (size_t i = 0; i < 4; ++i) {
            terms += damp::abs(K(0, i) * xt(i));
        }
        CHECK(within_ulps(u, damp::clamp(expected, T{-6}, T{6}), T{64}, T{1} + terms));
        if (damp::abs(u) < T{6}) { // the lean asked for, from the command alone
            const double asked = static_cast<double>(xt(2) + ((u + (K(0, 3) * xt(3))) / K(0, 2)));
            out.farthest = damp::max(out.farthest, damp::abs(asked));
        }
        out.bound += (r != held) ? 1 : 0;
        law.predict();
        x = plant_step(x, static_cast<double>(u), push);
    }
    return out;
}

// An oven: x = [load, element], the element heated, and the load held at y_ref. At rest the element is
// kElement times as hot as the load, so the target of y_ref moves the element's reference, and the load's
// error asks for more on top of it.
template<int Loss>
constexpr StateSpace kOven{
    .A = Matrix{{-0.1, 0.1 / (1.0 + (0.25 * Loss))}, {0.2, -0.3}},
    .B = Matrix{{0.0}, {1.0}},
    .C = Matrix{{1.0, 0.0}},
};
constexpr double              kOvenTs = 0.5; // [s]
constexpr design::LQRCost     kOvenCost{.Q = Matrix{{4.0, 0.0}, {0.0, 0.1}}, .R = 0.5};
constexpr double              kHot = 6.0; // the element's highest reference
constexpr design::StateLimits kElementLimit{.states = {1}, .outer = {0}, .lower = {-1.0}, .upper = {kHot}};

template<int Loss>
constexpr auto kOvenLaw = design::state_feedback(kOven<Loss>, kOvenTs, kOvenCost, design::TrackedOutputs{}, kElementLimit);

/** @brief Ticks @p law on a grid of states and references and checks it against the hand formula about the design's own target. */
template<typename T, typename L, typename Design>
void check_oven(L& law, const Design& design_of) {
    const Matrix<1, 2, T> K = damp::as<T>(design_of.K);
    const Matrix<3, 1, T> at = damp::as<T>(design_of.target.target_y_ref); // [x_t; u_t] per unit y_ref
    int                   bound = 0;
    int                   own_bound = 0;
    for (int k = 0; k < 900; ++k) {
        const T            y_ref = static_cast<T>(0.01 * k);
        const ColVec<2, T> x{y_ref - static_cast<T>(0.02 * (k % 100)), static_cast<T>(0.05 * (k % 37))};
        const T            r = (at(1, 0) * y_ref) - ((K(0, 0) * (x(0) - (at(0, 0) * y_ref))) / K(0, 1));
        const T            held = damp::clamp(r, T{-1}, static_cast<T>(kHot));
        const T            u = law.step(y_ref, x);
        CHECK(within_ulps(u, (at(2, 0) * y_ref) - (K(0, 1) * (x(1) - held)), T{32}, T{60}));
        bound += (r != held) ? 1 : 0;
        own_bound += (at(1, 0) * y_ref > static_cast<T>(kHot)) ? 1 : 0;
    }
    CHECK(bound > 100);     // the load's error asks past the limit
    CHECK(own_bound > 100); // and the target alone does, past y_ref = 6
}

/** @brief A value handed over as a sensor's would be: through a volatile, out of the compiler's sight. */
inline float handed_over(float v) {
    volatile float h = v;
    return h;
}

/** @brief @p dx about @p x_op as a sensor gives it, and into @p hand the deviation it reads. */
template<size_t N>
ColVec<N, float> about(const ColVec<N, float>& x_op, const ColVec<N, float>& dx, ColVec<N, float>& hand) {
    ColVec<N, float> x{};
    for (size_t i = 0; i < N; ++i) {
        x(i) = handed_over(x_op(i) + dx(i));
        hand(i) = handed_over(x(i) - x_op(i));
    }
    return x;
}

// About a point far from 0: x_op = 4096 on the position and on the lean, so that a float law that
// formed anything absolute would round at 4096's ulp. The limits are absolute, 0.25 either side of the
// point's lean; the hand design holds them as deviations. No torque limit, so that the limit on the lean alone
// shapes the command.
constexpr design::OperatingPoint kFar{.x = {4096.0, 0.0, 4096.0, 0.0}, .u = {2.0}, .y = {4096.0}};
constexpr design::StateLimits    kFarLean{.states = {2}, .outer = {0, 1, 4}, .lower = {4095.75}, .upper = {4096.25}};
constexpr design::StateLimits    kHandLean{.states = {2}, .outer = {0, 1, 4}, .lower = {-0.25}, .upper = {0.25}};
constexpr auto                   kFarRobot = design::state_feedback(kBalancer, kTs, kCost, kFarLean, kIntegral, kIntegralAlone, kFar);
constexpr auto                   kHandRobot = design::state_feedback(kBalancer, kTs, kCost, kHandLean, kIntegral, kIntegralAlone);
constexpr auto                   kFreeRobot = design::state_feedback(kBalancer, kTs, kCost, kIntegral, kIntegralAlone);
static_assert(kFarRobot.success && kHandRobot.success && kFreeRobot.success);

/** @brief Ticks @p law about @p x_op and @p hand on the deviations, a reference of its own on the lean, and compares the absolute commands; the limit binds on some ticks (the hand law without it commands otherwise). */
template<typename About, typename Hand>
void check_far(About& law, Hand& hand, const ColVec<4, float>& x_op, int ticks) {
    Law<kFreeRobot, float> free;
    int                    limited = 0;
    const float            u_op = static_cast<float>(kFar.u(0));
    const float            y_op = static_cast<float>(kFar.y(0));
    const float            largest_term = static_cast<float>(damp::abs(kHandRobot.K(0, 0) * 30.0)); // K(0)*dx(0): 492, of which the command is what is left
    const ColVec<1, float> u_ref{0.0f};
    for (int k = 0; k < ticks; ++k) {
        const float            wave = damp::sin(0.013f * static_cast<float>(k));
        const ColVec<4, float> x_ref{0.0f, 0.0f, handed_over(0.125f * wave), 0.0f}; // with a y_ref, an offset on the target
        ColVec<4, float>       dx{};
        const auto             x = about(x_op, ColVec{30.0f * wave, 3.0f * damp::cos(0.021f * static_cast<float>(k)), 0.01f * wave, 0.02f * wave}, dx);
        const float            r = handed_over(y_op + 0.5f);
        const float            u = law.step(r, x_ref, u_ref, x);
        const float            u_hand = hand.step(handed_over(r - y_op), x_ref, u_ref, dx) + u_op;
        CHECK(within_ulps(u, u_hand, 4.0f, largest_term));
        limited += (damp::abs(u_hand - u_op - free.step(handed_over(r - y_op), x_ref, u_ref, dx)) > 1e-3f) ? 1 : 0;
    }
    CHECK(limited > ticks / 10);
}

} // namespace

TEST_SUITE("StateLimits on an LQ law") {
    TEST_CASE_TEMPLATE("The law asks for a lean inside the limits, the state's own reference counted, on the Law, ::Tunable, and ::Dense", T, float, double) {
        //! At limits of ±0.26 and a reference of 0.1 on the lean itself, the law asked for 0.36: the clamp was
        //! on what the outer terms add.
        for (const double lean_ref : {0.0, 0.1, -0.1, 0.4}) {
            CAPTURE(lean_ref);
            const auto check = [&](Asked got) {
                CHECK(got.bound > 100);
                CHECK(got.farthest <= kLean * (1.0 + (512.0 * static_cast<double>(eps<T>()))));
                CHECK(got.farthest > kLean * 0.999); // and all of it is used
            };
            Law<kRobot, T> law;
            check(check_robot<T>(law, lean_ref));
            typename Law<kRobot, T>::Tunable tunable{};
            check(check_robot<T>(tunable, lean_ref));
            LQI dense{damp::as<T>(kRobot)};
            static_assert(damp::is_same_v<decltype(dense), typename Law<kRobot, T>::Dense>);
            check(check_robot<T>(dense, lean_ref));
        }
    }

    TEST_CASE_TEMPLATE("BalanceBot: an IntegralLimits of k_θ times 0.14 holds the integral to its share of the lean", T, float, double) {
        const Matrix<1, 5, T> K = damp::as<T>(kShared.K);
        Law<kShared, T>       law;
        ColVec<4>             x{};
        double                share = 0.0;
        double                lean = 0.0;
        for (int k = 0; k < 6000; ++k) {
            law.update(damp::as<T>(x));
            const double k_t = static_cast<double>(K(0, 2));
            const double asks = -(static_cast<double>(K(0, 4)) * static_cast<double>(law.integral.xi(0))) / k_t;
            share = damp::max(share, damp::abs(asks));
            lean = damp::max(lean, damp::abs(asks - (((static_cast<double>(K(0, 0)) * x(0)) + (static_cast<double>(K(0, 1)) * x(1))) / k_t)));
            const T u = law.control(ColVec<1, T>{T{0}});
            law.predict();
            x = plant_step(x, static_cast<double>(u), -2.0);
        }
        CHECK(share <= kShare * (1.0 + 1e-5));
        CHECK(share > kShare * 0.999);                     // it binds
        CHECK(lean > kLean);                               // the outer terms ask past the lean's limit too
        CHECK(x(2) == doctest::Approx(0.2).epsilon(1e-3)); // the lean that holds the push
        CHECK(damp::abs(x(0)) > 0.01);                     // short of the reference by what 0.06 of lean asks of the position
    }

    TEST_CASE_TEMPLATE("A target that moves the limited state counts: y_ref itself (Loss 0) and a gain on it (Loss 1), folded on the Law and formed on ::Dense", T, float, double) {
        const auto check = [](auto loss) {
            constexpr int         kLoss = decltype(loss)::value;
            static constexpr auto kLaw = kOvenLaw<kLoss>;
            static_assert(kLaw.success);
            Law<kLaw, T>                   law;
            typename Law<kLaw, T>::Tunable tunable{};
            LQR                            dense{damp::as<T>(kLaw)};
            check_oven<T>(law, kLaw);
            check_oven<T>(tunable, kLaw);
            check_oven<T>(dense, kLaw);
        };
        check(damp::integral_constant<int, 0>{});
        check(damp::integral_constant<int, 1>{});
    }

    TEST_CASE_TEMPLATE("A disturbance estimate and a measured disturbance that move the limited state's target count, on the Law as on ::Dense", T, float, double) {
        // The load torque on the element's side moves the element's rest temperature with the load's: the Law
        // folds it into its gain on [d̂; d; y_ref], and ::Dense forms the target.
        static constexpr design::KalmanNoise         kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-4}}, .R = 1e-3};
        static constexpr design::CustomDisturbance   kDraft{.Bd = Matrix{{1.0}, {0.0}}, .Cd = Matrix{{0.0}}, .walk = 0.1};
        static constexpr design::MeasuredDisturbance kDoor{.Bd = Matrix{{0.5}, {0.0}}};
        static constexpr auto                        kLaw = design::state_feedback(kOven<1>, kOvenTs, kOvenCost, kNoise, kDraft, kDoor, kElementLimit);
        static constexpr auto                        kFree = design::state_feedback(kOven<1>, kOvenTs, kOvenCost, kNoise, kDraft, kDoor);
        static_assert(kLaw.success && kFree.success);
        Law<kLaw, T>  law;
        Law<kFree, T> free;
        LQG           dense{damp::as<T>(kLaw)};
        int           bound = 0;
        for (int k = 0; k < 600; ++k) {
            const T            y_ref = static_cast<T>(3.0 + (0.5 * ((k / 100) % 3)));
            const ColVec<1, T> door{static_cast<T>(0.05 * ((k / 50) % 4))};
            const T            y = static_cast<T>(2.5 + (0.4 * damp::sin(0.05 * k)));
            const T            u = law.step(y_ref, door, y);
            CHECK(within_ulps(u, dense.step(y_ref, door, y), T{64}, T{60}));
            // the element's reference, from the command: at the target's u_t, clamp(r) = x̂_s + (u − u_t)/k_s
            const auto& Td = kLaw.target.target_d; // per unit [d̂; d]
            const T     u_t = static_cast<T>((kLaw.target.target_y_ref(2, 0) * static_cast<double>(y_ref)) + (Td(2, 0) * static_cast<double>(dense.disturbance_estimate())) + (Td(2, 1) * static_cast<double>(door(0))));
            const T     asked = dense.state_estimate()(1) + ((u - u_t) / static_cast<T>(kLaw.K(0, 1)));
            CHECK(asked <= static_cast<T>(kHot) * (T{1} + (T{64} * eps<T>())));
            bound += (damp::abs(free.step(y_ref, door, y) - u) > static_cast<T>(1e-3)) ? 1 : 0;
        }
        CHECK(bound > 50);
    }

    TEST_CASE("Limits about a point far from 0 are absolute: the hand-offset design on the Law, ::Tunable, and ::Dense, and set_operating_point and set_limits shift them") {
        const ColVec<4, float> x_op = kFar.x.as<float>();
        {
            Law<kFarRobot, float>  law;
            Law<kHandRobot, float> hand;
            check_far(law, hand, x_op, 3000);
        }
        {
            Law<kFarRobot, float>::Tunable  law{};
            Law<kHandRobot, float>::Tunable hand{};
            check_far(law, hand, x_op, 3000);
        }
        LQI law{kFarRobot.as<float>()};
        LQI hand{kHandRobot.as<float>()};
        CHECK(law.state_limits().lower(0) == 4095.75f); // as given: absolute
        check_far(law, hand, x_op, 3000);

        // The point's lean moves by 0.125: the limits stay where they are, so as deviations they move by −0.125.
        const design::OperatingPoint<4, 1, 1, float> moved{.x = {4096.0f, 0.0f, 4096.125f, 0.0f}, .u = {2.0f}, .y = {4096.0f}};
        LQI                                          law2{kFarRobot.as<float>()};
        LQI                                          hand2{kHandRobot.as<float>()};
        REQUIRE(law2.set_operating_point(moved));
        auto shifted = hand2.state_limits();
        shifted.lower = -0.375f;
        shifted.upper = 0.125f;
        REQUIRE(hand2.set_limits(shifted));
        CHECK(law2.state_limits().upper(0) == 4096.25f); // still as given
        check_far(law2, hand2, moved.x, 3000);

        // New absolute limits at the far point: the law holds them less the point, as the hand law's deviations.
        LQI  law3{kFarRobot.as<float>()};
        LQI  hand3{kHandRobot.as<float>()};
        auto wider = law3.state_limits();
        wider.lower = 4095.5f;
        wider.upper = 4096.5f;
        REQUIRE(law3.set_limits(wider));
        auto wider_hand = hand3.state_limits();
        wider_hand.lower = -0.5f;
        wider_hand.upper = 0.5f;
        REQUIRE(hand3.set_limits(wider_hand));
        check_far(law3, hand3, x_op, 3000);
    }

    TEST_CASE("About a far point the state's own reference is a deviation too: a planned trajectory in absolute units, and a target of y_ref") {
        static constexpr design::OperatingPoint kPoint{.x = {4096.0, 4096.0}, .u = {2.0}, .y = {4096.0}};
        static constexpr design::StateLimits    kFarLimit{.states = {1}, .outer = {0}, .lower = {4095.0}, .upper = {4102.0}};
        const auto                              run = [](auto& law, auto& hand, bool planned) {
            int binds = 0;
            for (int k = 0; k < 900; ++k) {
                const float      plan = 0.0078125f * static_cast<float>(k); // exact in a float at 4096 (2⁻⁷)
                ColVec<2, float> dx{};
                const auto       x = about(ColVec{4096.0f, 4096.0f}, ColVec{plan - (0.02f * static_cast<float>(k % 100)), 0.05f * static_cast<float>(k % 37)}, dx);
                float            u{};
                float            u_hand{};
                if constexpr (requires { law.step(1.0f, x); }) {
                    static_cast<void>(planned);
                    u = law.step(handed_over(4096.0f + plan), x);
                    u_hand = hand.step(plan, dx) + 2.0f;
                } else {
                    ColVec<2, float> dx_ref{};
                    const auto       x_ref = about(ColVec{4096.0f, 4096.0f}, ColVec{plan, plan}, dx_ref);
                    u = law.step(x_ref, ColVec{2.0f}, x);
                    u_hand = hand.step(dx_ref, ColVec{0.0f}, dx) + 2.0f;
                    const float r = dx_ref(1) - (static_cast<float>(hand.K(0, 0)) * (dx(0) - dx_ref(0)) / static_cast<float>(hand.K(0, 1)));
                    binds += (r > static_cast<float>(kHot)) ? 1 : 0;
                }
                CHECK(within_ulps(u, u_hand, 8.0f, 60.0f));
            }
            return binds;
        };
        {
            static constexpr auto kFarPlan = design::state_feedback(kOven<0>, kOvenTs, kOvenCost, kFarLimit, kPoint);
            static constexpr auto kHandPlan = design::state_feedback(kOven<0>, kOvenTs, kOvenCost, kElementLimit);
            static_assert(kFarPlan.success && kHandPlan.success);
            Law<kFarPlan, float>  law;
            Law<kHandPlan, float> hand;
            CHECK(run(law, hand, true) > 100);
            LQR dense{kFarPlan.as<float>()};
            CHECK(run(dense, hand, true) > 100);
        }
        const auto tracked = [&](auto loss) {
            constexpr int         kLoss = decltype(loss)::value;
            static constexpr auto kFarTrack = design::state_feedback(kOven<kLoss>, kOvenTs, kOvenCost, design::TrackedOutputs{}, kFarLimit, kPoint);
            static constexpr auto kHandTrack = kOvenLaw<kLoss>;
            static_assert(kFarTrack.success);
            Law<kFarTrack, float>  law;
            Law<kHandTrack, float> hand;
            static_cast<void>(run(law, hand, false));
            LQR dense{damp::as<float>(kFarTrack)};
            static_cast<void>(run(dense, hand, false));
        };
        tracked(damp::integral_constant<int, 0>{});
        tracked(damp::integral_constant<int, 1>{});
    }

    TEST_CASE("The integrators hold against the clamp with a reference of the state's own, as they do against the command's limits") {
        // Held 3 m short, the outer terms ask past the limit for good: ξ stays where the clamp first bound.
        Law<kRobot, float>     law;
        const ColVec<4, float> x{-3.0f, 0.0f, 0.0f, 0.0f};
        const ColVec<4, float> x_ref{0.0f, 0.0f, 0.1f, 0.0f};
        for (int k = 0; k < 400; ++k) {
            static_cast<void>(law.step(0.0f, x_ref, ColVec{0.0f}, x));
        }
        const float held = law.integral.xi(0);
        for (int k = 0; k < 400; ++k) {
            static_cast<void>(law.step(0.0f, x_ref, ColVec{0.0f}, x));
        }
        CHECK(law.integral.xi(0) == held);
        CHECK(damp::abs(held) < 3.0f * static_cast<float>(kTs) * 4.0f); // at most a few ticks' steps
    }

    TEST_CASE("The braces give the option its sizes: .outer apart from an end, by its length or by its values") {
        static_assert(damp::is_same_v<decltype(kLeanLimit), const design::StateLimits<1, double, 3>>);
        constexpr size_t kPos = 0;
        static_assert(damp::is_same_v<decltype(design::StateLimits{.states = {2}, .outer = {kPos, 1}, .upper = 0.2f}), design::StateLimits<1, float, 2>>); // a size_t and an int
        static_assert(damp::is_same_v<decltype(design::StateLimits{.states = {2}, .outer = {kPos}, .lower = -0.2, .upper = {0.2}}), design::StateLimits<1, double, 1>>);
        static_assert(damp::is_same_v<decltype(design::StateLimits{.states = {2, 0}, .lower = {-0.2, 1.0}}), design::StateLimits<2>>);
        // {0} may be a term or an end: the option has the place for a term, and it holds none.
        constexpr design::StateLimits kInteger{.states = {1}, .lower = {0}, .upper = {5}};
        static_assert(kInteger.lower(0) == 0.0 && kInteger.upper(0) == 5.0 && !detail::outer_given(kInteger));
        CHECK(design::mpc<8, 3>(kOven<0>, kOvenTs, design::MPCCost{}, kInteger).success);
        CHECK(design::mhe<4>(kOven<0>, kOvenTs, design::KalmanNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-4}}, .R = 1e-3}, kInteger).success);
        CHECK(design::state_feedback(kOven<0>, kOvenTs, kOvenCost, kInteger).status == design::DesignStatus::invalid_parameter); // no outer term
    }

    TEST_CASE("An MPC and an MHE refuse outer terms, and an LQ law a softness") {
        constexpr design::StateLimits kOuter{.states = {1}, .outer = {0}, .lower = {-1.0}, .upper = {1.0}}; // as many terms as states: the values tell
        const design::KalmanNoise     noise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-4}}, .R = 1e-3};
        CHECK(design::mpc<8, 3>(kOven<0>, kOvenTs, design::MPCCost{}, kOuter).status == design::DesignStatus::bad_index_lists);
        CHECK(design::mhe<4>(kOven<0>, kOvenTs, noise, kOuter).status == design::DesignStatus::bad_index_lists);
        MPC mpc{design::mpc<8, 3>(kOven<0>, kOvenTs, design::MPCCost{}, design::StateLimits{.states = {1}, .lower = {-1.0}, .upper = {1.0}})};
        CHECK_FALSE(mpc.set_limits(kOuter));
        CHECK(mpc.set_limits(mpc.state_limits()));
        MHE mhe{design::mhe<4>(kOven<0>, kOvenTs, noise, design::StateLimits{.states = {1}, .lower = {-1.0}, .upper = {1.0}})};
        CHECK_FALSE(mhe.set_limits(kOuter));

        const auto status = [](const auto& limit) { return design::state_feedback(kOven<0>, kOvenTs, kOvenCost, limit).status; };
        CHECK(status(design::StateLimits{.states = {1}, .outer = {0}, .upper = {1.0}, .softness = {.upper = {0.5}}}) == design::DesignStatus::invalid_parameter);
        CHECK(status(design::StateLimits{.states = {1}, .outer = {0}, .upper = {1.0}, .softness = {.lower = {0.0}}}) == design::DesignStatus::invalid_parameter);
        CHECK(status(design::StateLimits{.states = {1}, .outer = {0}, .upper = {1.0}, .softness = {.lower = {1.0}, .upper = {1.0}}}) == design::DesignStatus::ok); // the default
    }

    TEST_CASE("set_limits takes another state and other outer terms, and StateLimits{.states = {i}} turns the limit off") {
        LQI                          dense{kRobot.as<float>()};
        LQI                          plain{kFreeRobot.as<float>()};
        Law<kRobot, float>::Tunable  tunable{};
        const design::ActuatorLimits free{};
        REQUIRE(dense.set_limits(free));
        const design::StateLimits speed{.states = {1}, .outer = {0}, .lower = -0.5f, .upper = 0.5f}; // the position asks for a speed
        REQUIRE(dense.set_limits(speed));
        REQUIRE(tunable.set_limits(speed));
        CHECK(dense.state_limits().states[0] == 1);
        CHECK(tunable.state_limits().outer[0] == 0);
        CHECK(tunable.state_limits().outer[1] == static_cast<size_t>(-1));
        const ColVec<4, float> x{-3.0f, 0.0f, 0.0f, 0.0f};
        const float            u = plain.step(0.0f, x);
        const float            k_v = static_cast<float>(kRobot.K(0, 1));
        CHECK(within_ulps(dense.step(0.0f, x), k_v * 0.5f, 8.0f, damp::abs(u))); // K_v times the most the position may ask
        REQUIRE(dense.set_limits(design::StateLimits{.states = {1}}));
        CHECK(dense.state_limits().states[0] == static_cast<size_t>(-1));
        dense.reset();
        CHECK(within_ulps(dense.step(0.0f, x), u, 8.0f, 1.0f));
    }
}
