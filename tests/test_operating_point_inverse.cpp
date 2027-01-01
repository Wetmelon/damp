// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


// Model inverses about an operating point, and linearization / at-rest refusals across designs (#336).

#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/design/trim.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.05;

// A cart on a slope: a double integrator, its point the one a slope's pull of 2 holds at x = 0.5,
// read by a sensor with its own offset (y off C·x). kMoved is another point of the same model: the
// cart 0.3 further up where the slope pulls by 2.4, the reading 0.3 more.
constexpr StateSpace             kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint kPoint{.x = {0.5, 0.0}, .u = {2.0}, .y = {0.7}};
constexpr design::OperatingPoint kMoved{.x = {0.8, 0.0}, .u = {2.4}, .y = {1.0}};
constexpr double                 kLow = 0.5;
constexpr double                 kHigh = 3.5;
constexpr design::MPCCost        kCost{.Qy = 10.0, .Rdu = 0.5, .Ru = 0.05};

// The limits about the point, and by hand on the deviations: u, its rate, the output and the position.
constexpr design::ActuatorLimits     kInput{.lower = {kLow}, .upper = {kHigh}};
constexpr design::ActuatorLimits     kInputHand{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}};
constexpr design::ActuatorRateLimits kRate{.lower = {-20.0}, .upper = {20.0}};
constexpr design::OutputLimits       kOutput{.outputs = {0}, .lower = {0.2}, .upper = {1.6}};
constexpr design::OutputLimits       kOutputHand{.outputs = {0}, .lower = {0.2 - 0.7}, .upper = {1.6 - 0.7}};
constexpr design::StateLimits        kState{.states = {0}, .lower = {0.1}, .upper = {1.5}};
constexpr design::StateLimits        kStateHand{.states = {0}, .lower = {0.1 - 0.5}, .upper = {1.5 - 0.5}};

constexpr auto kMpc = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState, kPoint);
constexpr auto kMpcHand = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInputHand, kRate, kOutputHand, kStateHand);
constexpr auto kMpcMoved = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState, kMoved);
static_assert(kMpc.success && kMpcHand.success && kMpcMoved.success);
constexpr design::KalmanNoise kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4};
// The MHE: a hard floor under the position, absolute 0.3, by hand 0.3 − 0.5.
constexpr design::StateLimits kFloor{.states = {0}, .lower = {0.3}, .softness = {.lower = {0.0}}};
// The inverses, on a lag that the stable inverse takes (the sampled double integrator's zero at −1
// it refuses): 1/((s + 1)(s + 2)), held at x = 0.4 by u = 0.8.
constexpr StateSpace             kLag{.A = Matrix{{0.0, 1.0}, {-2.0, -3.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint kHeld{.x = {0.4, 0.0}, .u = {0.8}, .y = {0.45}};
constexpr design::OperatingPoint kHeldMoved{.x = {0.6, 0.0}, .u = {1.2}, .y = {0.65}};
constexpr auto                   kForward = design::state_feedforward(kLag, kTs, kHeld);
constexpr auto                   kForwardHand = design::state_feedforward(kLag, kTs);
constexpr auto                   kForwardMoved = design::state_feedforward(kLag, kTs, kHeldMoved);
constexpr auto                   kInverse = design::output_inverse<4>(kLag, kTs, kHeld);
constexpr auto                   kInverseHand = design::output_inverse<4>(kLag, kTs);
constexpr auto                   kInverseMoved = design::output_inverse<4>(kLag, kTs, kHeldMoved);
static_assert(kForward.success && kForwardHand.success && kForwardMoved.success && kInverse.success && kInverseHand.success && kInverseMoved.success);
constexpr auto kForwardDelayed = design::state_feedforward(kLag, kTs, design::InputDelay<2>{0.08}, kHeld);
constexpr auto kForwardDelayedMoved = design::state_feedforward(kLag, kTs, design::InputDelay<2>{0.08}, kHeldMoved);
constexpr auto kInverseDelayed = design::output_inverse<4>(kLag, kTs, design::InputDelay<2>{0.08}, kHeld);
constexpr auto kInverseDelayedMoved = design::output_inverse<4>(kLag, kTs, design::InputDelay<2>{0.08}, kHeldMoved);
static_assert(kForwardDelayed.success && kForwardDelayedMoved.success && kInverseDelayed.success && kInverseDelayedMoved.success);

// The inverses there: the lag as a mass on a spring anchored at 4096, held against a pull of 2.
constexpr design::OperatingPoint kFarHeld{.x = {4096.0, 0.0}, .u = {2.0}, .y = {4096.0}};
constexpr auto                   kFarForward = design::state_feedforward(kLag, kTs, kFarHeld);
constexpr auto                   kFarInverse = design::output_inverse<4>(kLag, kTs, kFarHeld);
static_assert(kFarForward.success && kFarInverse.success);

/** @brief The point @p op's x, u and y in the scalar @p T. */
template<typename T>
struct Point {
    ColVec<2, T> x;
    ColVec<1, T> u;
    ColVec<1, T> y;

    template<typename P>
    explicit Point(const P& op) : x(damp::as<T>(op.x)), u(damp::as<T>(op.u)), y(damp::as<T>(op.y)) {}
};

/** @brief @p v as a sensor or a setpoint hands it over: read back from memory the compiler cannot see through, so no arithmetic of the test's folds into the law's. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}


} // namespace

TEST_SUITE("Operating point: model inverses and linearizations") {
    TEST_CASE_TEMPLATE("The model inverses at a point far from 0: the maps run on the deviation, and the point is added once", T, float, double) {
        const Point<T> p{kFarHeld};
        const auto     forward = [&](auto& about, auto& hand) {
            for (int k = 0; k < 100; ++k) {
                const ColVec<2, T> x{handed_over(p.x(0) + static_cast<T>(0.05) + (static_cast<T>(0.01) * static_cast<T>(k))), static_cast<T>(0.2)};
                const ColVec<2, T> x_next{handed_over(p.x(0) + static_cast<T>(0.06) + (static_cast<T>(0.01) * static_cast<T>(k))), static_cast<T>(0.2)};
                const T            u = about.control(x, x_next);
                const T            u_hand = hand.control(ColVec{handed_over(x(0) - p.x(0)), x(1)}, ColVec{handed_over(x_next(0) - p.x(0)), x_next(1)}) + p.u(0);
                CHECK(within_ulps(u, u_hand, T{8}, p.u(0))); // 3000 ulps of u_op off where B⁺(A − I) multiplied x* and x_op apart
            }
        };
        {
            Law<kFarForward, T>  about;
            Law<kForwardHand, T> hand;
            forward(about, hand);
        }
        {
            typename Law<kFarForward, T>::Tunable  about;
            typename Law<kForwardHand, T>::Tunable hand;
            forward(about, hand);
        }
        {
            StateFeedforward about{damp::as<T>(kFarForward)};
            StateFeedforward hand{damp::as<T>(kForwardHand)};
            forward(about, hand);
        }

        const auto inverse = [&](auto& about, auto& hand) {
            using Preview = std::remove_cvref_t<decltype(about)>::Preview;
            for (int k = 0; k < 100; ++k) {
                Preview ahead{};
                Preview ahead_hand{};
                for (size_t j = 0; j < ahead.size(); ++j) {
                    const T y = handed_over(p.y(0) + static_cast<T>(0.05) + (static_cast<T>(0.01) * static_cast<T>(k + static_cast<int>(j))));
                    ahead[j] = ColVec{y};
                    ahead_hand[j] = ColVec{handed_over(y - p.y(0))};
                }
                const auto q = about.step(ahead);
                const auto q_hand = hand.step(ahead_hand);
                CHECK(within_ulps(q.x(0), q_hand.x(0) + p.x(0), T{1}));          // the point added once: an ulp of x_op
                CHECK(within_ulps(q.x(1), q_hand.x(1), T{16}, T{1}));            // its point is 0
                CHECK(within_ulps(q.u(0), q_hand.u(0) + p.u(0), T{16}, p.u(0))); // 3700 ulps of u_op off where U_h multiplied y* and y_op apart
            }
        };
        {
            Law<kFarInverse, T>  about;
            Law<kInverseHand, T> hand;
            inverse(about, hand);
        }
        {
            typename Law<kFarInverse, T>::Tunable  about;
            typename Law<kInverseHand, T>::Tunable hand;
            inverse(about, hand);
        }
        {
            OutputInverse about{damp::as<T>(kFarInverse)};
            OutputInverse hand{damp::as<T>(kInverseHand)};
            inverse(about, hand);
        }
    }

    TEST_CASE("The model inverses about a point: x*, u* and y* absolute, the Law, ::Tunable and ::Dense, float and double") {
        const auto check_forward = [](auto& about, auto& hand, auto one) {
            using T = decltype(one);
            const Point<T> p{kHeld};
            for (int k = 0; k < 20; ++k) {
                const T            s = static_cast<T>(0.01) * static_cast<T>(k);
                const ColVec<2, T> x{static_cast<T>(0.45) + s, static_cast<T>(0.2)};
                const ColVec<2, T> x_next{static_cast<T>(0.46) + s, static_cast<T>(0.2)};
                const T            u = about.control(x, x_next);
                const T            u_hand = hand.control(ColVec<2, T>(x - p.x), ColVec<2, T>(x_next - p.x)) + p.u(0);
                CHECK(within_ulps(u, u_hand, T{64}, T{1}));
            }
            const ColVec<2, T> at = p.x;
            CHECK(within_ulps(T(about.control(at, at)), p.u(0), T{16}, T{1})); // held at the point: its input
        };
        {
            Law<kForward, float>     about;
            Law<kForwardHand, float> hand;
            check_forward(about, hand, 1.0f);
        }
        {
            Law<kForward, double>::Tunable     about;
            Law<kForwardHand, double>::Tunable hand;
            check_forward(about, hand, 1.0);
        }
        {
            StateFeedforward about{kForward.as<float>()};
            StateFeedforward hand{kForwardHand.as<float>()};
            check_forward(about, hand, 1.0f);
        }

        const auto check_inverse = [](auto& about, auto& hand, auto one) {
            using T = decltype(one);
            using Preview = std::remove_cvref_t<decltype(about)>::Preview;
            const Point<T> p{kHeld};
            for (int k = 0; k < 30; ++k) {
                Preview ahead{};
                Preview ahead_hand{};
                for (size_t j = 0; j < ahead.size(); ++j) {
                    const T y = static_cast<T>(0.45) + (static_cast<T>(0.01) * static_cast<T>(k + static_cast<int>(j)));
                    ahead[j] = ColVec{y};
                    ahead_hand[j] = ColVec<1, T>{y - p.y(0)};
                }
                const auto q = about.step(ahead);
                const auto q_hand = hand.step(ahead_hand);
                CHECK(within_ulps(q.x, ColVec<2, T>(q_hand.x + p.x), T{256}, T{16})); // u* runs to 10: its terms' size
                CHECK(within_ulps(q.u, ColVec<1, T>(q_hand.u + p.u), T{256}, T{16}));
            }
            about.reset();
            hand.reset();
            Preview rest{};
            for (auto& r : rest) {
                r = p.y;
            }
            const auto q = about.step(rest);
            CHECK(within_ulps(q.x, p.x, T{64}, T{1})); // at rest at y_op: the point
            CHECK(within_ulps(q.u, p.u, T{64}, T{1}));
        };
        {
            Law<kInverse, float>     about;
            Law<kInverseHand, float> hand;
            check_inverse(about, hand, 1.0f);
        }
        {
            Law<kInverse, double>::Tunable     about;
            Law<kInverseHand, double>::Tunable hand;
            check_inverse(about, hand, 1.0);
        }
        {
            OutputInverse about{kInverse.as<double>()};
            OutputInverse hand{kInverseHand.as<double>()};
            check_inverse(about, hand, 1.0);
        }
    }

    TEST_CASE("set_gains(res) installs an inverse's redesign at a new point, its offset with it") {
        StateFeedforward ff{kForward};
        REQUIRE(ff.set_gains(kForwardMoved));
        CHECK(within_ulps(ff.control(kHeldMoved.x, kHeldMoved.x), kHeldMoved.u(0), 16.0, 1.0));
        OutputInverse inverse{kInverse};
        REQUIRE(inverse.set_gains(kInverseMoved));
        decltype(inverse)::Preview rest{};
        for (auto& r : rest) {
            r = kHeldMoved.y;
        }
        const auto q = inverse.step(rest);
        CHECK(within_ulps(q.x, kHeldMoved.x, 64.0, 1.0));
        CHECK(within_ulps(q.u, kHeldMoved.u, 64.0, 1.0));
    }

    TEST_CASE_TEMPLATE("set_operating_point moves an inverse's point: the inverse designed at the new point, its maps kept", T, float, double) {
        //! The point is the plant's, the delay states at u_op placed by the runtime; the Law, whose
        //! point is a constant of the type, and an inverse about no point have none.
        static_assert(!requires(Law<kForward, T> l) { l.set_operating_point(kHeldMoved); });
        static_assert(!requires(Law<kInverse, T> l) { l.set_operating_point(kHeldMoved); });
        static_assert(!requires(Law<kForwardHand, T>::Dense l) { l.set_operating_point(kHeldMoved); });
        static_assert(!requires(Law<kInverseHand, T>::Dense l) { l.set_operating_point(kHeldMoved); });

        const auto forward = [](auto moved, const auto& designed) {
            using X = ColVec<std::remove_cvref_t<decltype(designed.B_pinv)>::cols(), T>;
            REQUIRE(moved.set_operating_point(kHeldMoved));
            StateFeedforward at{damp::as<T>(designed)};
            for (int k = 0; k < 10; ++k) {
                X x{};
                X x_next{};
                x(0) = static_cast<T>(0.5) + (static_cast<T>(0.01) * static_cast<T>(k));
                x_next(0) = x(0) + static_cast<T>(0.01);
                CHECK(within_ulps(T(moved.control(x, x_next)), T(at.control(x, x_next)), T{16}, T{1}));
            }
            const auto             before = moved;
            design::OperatingPoint bad = kHeldMoved;
            bad.u(0) = damp::test::runtime_nan<double>();
            CHECK_FALSE(moved.set_operating_point(bad)); // refused, nothing changed
            const X at_point{};
            CHECK(T(moved.control(at_point, at_point)) == T(before.control(at_point, at_point)));
        };
        forward(StateFeedforward{damp::as<T>(kForward)}, kForwardMoved);
        forward(typename Law<kForward, T>::Tunable{}, kForwardMoved);
        forward(StateFeedforward{damp::as<T>(kForwardDelayed)}, kForwardDelayedMoved);

        const auto inverse = [](auto moved, const auto& designed) {
            using Inverse = std::remove_cvref_t<decltype(moved)>;
            REQUIRE(moved.set_operating_point(kHeldMoved));
            OutputInverse at{damp::as<T>(designed)};
            for (int k = 0; k < 10; ++k) {
                typename Inverse::Preview ahead{};
                for (size_t j = 0; j < ahead.size(); ++j) {
                    ahead[j] = ColVec<1, T>{static_cast<T>(0.6) + (static_cast<T>(0.01) * static_cast<T>(k + static_cast<int>(j)))};
                }
                const auto q = moved.step(ahead);
                const auto q_at = at.step(ahead);
                CHECK(within_ulps(q.x, q_at.x, T{64}, T{1}));
                CHECK(within_ulps(q.u, q_at.u, T{64}, T{1}));
            }
            design::OperatingPoint bad = kHeldMoved;
            bad.y(0) = damp::test::runtime_inf<double>();
            CHECK_FALSE(moved.set_operating_point(bad));
            typename decltype(moved)::Preview rest{};
            for (auto& y : rest) {
                y(0) = static_cast<T>(kHeldMoved.y(0));
            }
            CHECK(within_ulps(moved.step(rest).x, at.step(rest).x, T{64}, T{1})); // nothing changed
        };
        inverse(OutputInverse{damp::as<T>(kInverse)}, kInverseMoved);
        inverse(typename Law<kInverse, T>::Tunable{}, kInverseMoved);
        inverse(OutputInverse{damp::as<T>(kInverseDelayed)}, kInverseDelayedMoved);

        //! .x and .u left out are 0: the feedforward about u_op alone is the one designed there.
        static constexpr design::OperatingPoint kInputOnly{.x = {}, .u = {1.2}};
        StateFeedforward                        ff{damp::as<T>(kForward)};
        REQUIRE(ff.set_operating_point(kInputOnly));
        StateFeedforward   ff_at{damp::as<T>(design::state_feedforward(kLag, kTs, kInputOnly))};
        const ColVec<2, T> x{static_cast<T>(0.3), T{0}};
        CHECK(within_ulps(T(ff.control(x, x)), T(ff_at.control(x, x)), T{16}, T{1}));
    }

    TEST_CASE("The linearization as the plant is the StateSpace with its point as an option; a failed one is refused") {
        static constexpr auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - 2.0}; }; // the slope's pull of 2
        static constexpr auto h = [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x(0) + 0.2}; };
        static constexpr auto lin = design::linearize(f, h, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.0}});
        const auto            mpc = design::mpc<12, 4>(lin, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState);
        const auto            mhe = design::mhe<6>(lin, kTs, kNoise, kFloor);
        const auto            ff = design::state_feedforward(lin, kTs);
        const auto            inv = design::output_inverse<4>(lin, kTs);
        REQUIRE(mpc.success);
        REQUIRE(mhe.success);
        REQUIRE(ff.success);
        CHECK(inv.status == design::DesignStatus::singular); // the sampled double integrator's zero at −1, as on the StateSpace
        CHECK(within_ulps(mpc.operating_point.y, kPoint.y, 8.0));
        CHECK(within_ulps(mhe.operating_point.x, kPoint.x, 8.0));
        MPC a{mpc};
        MPC b{kMpc};
        for (int k = 0; k < 20; ++k) {
            const ColVec<2> x{0.4 + (0.02 * k), 0.0};
            CHECK(within_ulps(a.step(1.2, x), b.step(1.2, x), 1e9, 1.0)); // the Jacobians are central differences
        }

        const double nan = runtime_nan();
        const auto   failed = design::linearize(f, h, design::OperatingPoint{.x = {nan, 0.0}, .u = {2.0}});
        REQUIRE_FALSE(failed.success);
        CHECK(design::mpc<12, 4>(failed, kTs, kCost, design::TrackedOutputs{}).status == failed.status);
        CHECK(design::mhe<6>(failed, kTs, kNoise).status == failed.status);
        CHECK(design::state_feedforward(failed, kTs).status == failed.status);
        CHECK(design::output_inverse<4>(failed, kTs).status == failed.status);
        CHECK(design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, design::OperatingPoint{.x = {nan, 0.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::mhe<6>(kCart, kTs, kNoise, design::OperatingPoint{.x = {0.5, 0.0}, .u = {nan}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::state_feedforward(kLag, kTs, design::OperatingPoint{.x = {nan, 0.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::output_inverse<4>(kLag, kTs, design::OperatingPoint{.x = {0.4, 0.0}, .u = {0.8}, .y = {nan}}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("A linearization that is not at rest is refused by every design about its point; the one a trim found is taken", T, float, double) {
        using Status = design::DesignStatus;
        const T               ts = static_cast<T>(kTs);
        const auto            f = [](const ColVec<2, T>& x, const ColVec<1, T>& u) { return ColVec{x(1), u(0) - T{2}}; }; // the slope's pull of 2
        const auto            h = [](const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) { return ColVec{x(0) + static_cast<T>(0.2)}; };
        const design::LQRCost cost{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0};

        // Half a unit more than the pull: the cart accelerates there. The linearization succeeds and keeps it.
        const auto pushed = design::linearize(f, h, design::OperatingPoint{.x = {static_cast<T>(0.5), T{0}}, .u = {static_cast<T>(2.5)}});
        REQUIRE(pushed.success);
        CHECK(pushed.drift(0) == T{0});
        CHECK(pushed.drift(1) == static_cast<T>(0.5));
        CHECK_FALSE(pushed.at_rest());
        CHECK(design::state_feedback(pushed, ts, cost).status == Status::not_at_rest);
        CHECK(design::state_feedback(pushed, ts, cost, kNoise, design::TrackedOutputs{}).status == Status::not_at_rest);
        CHECK(design::observer(pushed, ts, design::ObserverPoles{0.5, 0.6}).status == Status::not_at_rest);
        CHECK(design::kalman(pushed, ts, kNoise).status == Status::not_at_rest);
        CHECK(design::mpc<12, 4>(pushed, ts, kCost, design::TrackedOutputs{}).status == Status::not_at_rest);
        CHECK(design::mhe<6>(pushed, ts, kNoise).status == Status::not_at_rest);
        CHECK(design::state_feedforward(pushed, ts).status == Status::not_at_rest);
        CHECK(design::output_inverse<4>(pushed, ts).status == Status::not_at_rest);

        // The same Jacobians as a StateSpace with the point as an option are the caller's statement that the model is the
        // deviation's about it: there is no model to ask, and the design is taken.
        CHECK(design::state_feedback(pushed.to_state_space(), ts, cost, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.5}}).success);
        CHECK(design::mpc<12, 4>(pushed.to_state_space(), ts, kCost, design::TrackedOutputs{}, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.5}}).success);

        // The trim from that guess finds the input that holds the cart, and every design takes the linearization there.
        const auto held = design::trim(f, design::OperatingPoint{.x = {static_cast<T>(0.5), T{0}}, .u = {static_cast<T>(2.5)}}, design::FixedStates{0});
        REQUIRE(held.success);
        const auto rest = design::linearize(f, h, held.operating_point);
        REQUIRE(rest.success);
        CHECK(rest.at_rest());
        CHECK(design::state_feedback(rest, ts, cost).success);
        CHECK(design::observer(rest, ts, design::ObserverPoles{0.5, 0.6}).success);
        CHECK(design::kalman(rest, ts, kNoise).success);
        CHECK(design::mpc<12, 4>(rest, ts, kCost, design::TrackedOutputs{}).success);
        CHECK(design::mhe<6>(rest, ts, kNoise).success);
        CHECK(design::state_feedforward(rest, ts).success);
        CHECK(design::output_inverse<4>(rest, ts).status == Status::singular); // its own refusal: the sampled double integrator's zero at −1

        // A trim with a StateDerivative is not at rest on purpose (the cart gathering speed at 0.5 a second), and the designs refuse it.
        const auto gathering = design::trim(f, design::OperatingPoint{.x = {static_cast<T>(0.5), T{0}}}, design::FixedStates{0}, design::StateDerivative{T{0}, static_cast<T>(0.5)});
        REQUIRE(gathering.success);
        const auto moving = design::linearize(f, h, gathering.operating_point);
        REQUIRE(moving.success);
        CHECK(design::state_feedback(moving, ts, cost).status == Status::not_at_rest);
        CHECK(design::mpc<12, 4>(moving, ts, kCost, design::TrackedOutputs{}).status == Status::not_at_rest);
    }

    TEST_CASE("A `constexpr` design on a linearization that is not at rest carries the status, which its Law's declaration would name") {
        static constexpr auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - 2.0}; };
        static constexpr auto pushed = design::linearize(f, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.5}});
        static_assert(pushed.success && !pushed.at_rest());
        static_assert(design::state_feedforward(pushed, kTs).status == design::DesignStatus::not_at_rest);
        static_assert(design::state_feedback(pushed, kTs, design::LQRCost{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0}).status == design::DesignStatus::not_at_rest);
        static constexpr auto at_rest = design::linearize(f, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.0}});
        static_assert(at_rest.at_rest() && design::state_feedforward(at_rest, kTs).success);
        CHECK(pushed.drift(1) == 0.5);
    }

    TEST_CASE("A model inverse without a point pays nothing for it: no storage, and the type it was") {
        static_assert(!decltype(kForwardHand)::kPoint && !decltype(kInverseHand)::kPoint);
        static_assert(sizeof(Law<kForward, float>) == sizeof(Law<kForwardHand, float>)); // the inverses' points: constants of the type
        static_assert(sizeof(Law<kInverse, float>) == sizeof(Law<kInverseHand, float>));
        static_assert(sizeof(Law<kForwardHand, float>::Dense) < sizeof(Law<kForward, float>::Dense));
        static_assert(sizeof(Law<kInverseHand, float>::Dense) < sizeof(Law<kInverse, float>::Dense));
        CHECK(kForwardHand.success);
    }
}
