// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Pay only for what you use (#221, #228): on a `constexpr` design's Law<kRes, T> and its Law,
// an option the design leaves out is structure. A limit it leaves out (ActuatorLimits, ActuatorRateLimits,
// a PID's or PR's AntiWindup::limits, an LQ law's IntegralAction::limits, StateLimits and
// DisturbanceLimits, an ESC's OptimumLimits) holds no RAM and no code; its getter reads it
// back unbounded, and a Law's set_limits refuses to add it, false and nothing changed. Law's
// limits are constants of the type, as its gains are: it has no set_limits. ::Dense holds every
// limit. The design of a Law and a Law is checked where they are declared, so valid() is
// true with no flag. So is a term at an exact 0: an ESC's low-pass at lowpass_omega = 0, a Smith
// predictor's stale gain for a delay of whole samples. checks/pay_for_use.cpp holds the code side.

#include <cmath>
#include <numbers>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/composition.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/handover.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/measurement_filter.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/detail/access.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "limit_checks.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kPi = std::numbers::pi;

constexpr design::ActuatorLimits<1>     kBox{.lower = {-1.0}, .upper = {1.0}};
constexpr design::ActuatorRateLimits<1> kRate{.lower = {-50.0}, .upper = {50.0}};

inline constexpr auto kPidBare = design::pid(design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001);
inline constexpr auto kPidBox = design::pid(design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001, kBox);
inline constexpr auto kPidAll = design::pid(design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001, kBox, kRate, design::IntegralLimits{.lower = -0.5, .upper = 0.5});
inline constexpr auto kPrBare = design::pr({.Kp = 1.0, .Ki = 50.0, .frequency = 50.0, .bandwidth = 5.0}, 1e-4);
inline constexpr auto kLeadLagBare = design::lead_lag({.phase_boost = 35.0, .crossover = 20.0, .dc_gain_boost = 10.0}, 1e-3);
inline constexpr auto kSmcBare = design::smc({.lambda = 10.0, .k = 5.0, .b0 = 1.0}, 0.01);
inline constexpr auto kStsmcBare = design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, 1e-3);
inline constexpr auto kAdrcBare = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 1e-3);
inline constexpr auto kEscBare = design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * kPi * 40.0, .gain = 60.0, .lowpass_omega = 2.0 * kPi * 8.0}, 1e-3);

constexpr StateSpace<2, 1, 1>   kCart{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr design::LQRCost<2, 1> kWeights{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0};
inline constexpr auto           kLqrBare = design::state_feedback(kCart, 0.01, kWeights);
inline constexpr auto           kLqrBox = design::state_feedback(kCart, 0.01, kWeights, kBox);
inline constexpr auto           kLqiBare = design::state_feedback(kCart, 0.01, kWeights, design::IntegralAction{.Q = 80.0});

constexpr design::KalmanNoise<2, 1>    kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-4}}};
constexpr design::DisturbanceLimits<1> kLoad{.lower = {-0.5}, .upper = {0.5}};
inline constexpr auto                  kLqgDistBare = design::state_feedback(kCart, 0.01, kWeights, kNoise, design::InputDisturbance{.walk = 1.0});
inline constexpr auto                  kLqgDistLoad = design::state_feedback(kCart, 0.01, kWeights, kNoise, design::InputDisturbance{.walk = 1.0}, kLoad);
inline constexpr auto                  kMpcDistBare = design::mpc<10, 3>(kCart, 0.01, design::MPCCost{}, kNoise, design::InputDisturbance{.walk = 1.0});
inline constexpr auto                  kMpcDistLoad = design::mpc<10, 3>(kCart, 0.01, design::MPCCost{}, kNoise, design::InputDisturbance{.walk = 1.0}, kLoad);
inline constexpr auto                  kMpcBare = design::mpc<10, 3>(kCart, 0.01, design::MPCCost{}, design::TrackedOutputs{});
inline constexpr auto                  kMpcBox = design::mpc<10, 3>(kCart, 0.01, design::MPCCost{}, design::TrackedOutputs{}, kBox);
inline constexpr auto                  kMpcSteps = design::mpc<10, 3>(kCart, 0.01, design::MPCCost{}, design::TrackedOutputs{}, kBox, design::IntegerInputs{0});
inline constexpr auto                  kMpcSoft = design::mpc<10, 3>(kCart, 0.01, design::MPCCost{}, design::TrackedOutputs{}, kBox, design::StateLimits{.states = {1}, .lower = {-0.4}, .upper = {0.4}});
inline constexpr auto                  kMheBare = design::mhe<4>(kCart, 0.1, kNoise, design::InputDisturbance{.walk = 1.0});
inline constexpr auto                  kMheLoad = design::mhe<4>(kCart, 0.1, kNoise, design::InputDisturbance{.walk = 1.0}, kLoad);
inline constexpr auto                  kEscBand = design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * kPi * 40.0, .gain = 60.0}, 1e-3, design::OptimumLimits{.lower = {0.2}, .upper = {0.8}});
inline constexpr auto                  kSmithWhole = design::smith_predictor(design::FOPDT{.K = 1.5, .tau = 2.0}, 0.1, design::InputDelay<12>{1.0}, design::SIMC{.tau_c = 1.0});
inline constexpr auto                  kSmithSplit = design::smith_predictor(design::FOPDT{.K = 1.5, .tau = 2.0}, 0.1, design::InputDelay<12>{1.05}, design::SIMC{.tau_c = 1.0});

// Each design bare, and with one option: what the option holds is held only where the design gives it.
constexpr design::OperatingPoint      kHeldAt{.x = {0.5, 0.0}, .u = {1.0}, .y = {0.7}};
constexpr design::MeasuredDisturbance kMeasured{.Bd = Matrix{{0.0}, {0.5}}};
constexpr design::InputDisturbance    kWalk{.walk = 1.0};
constexpr design::InputDelay<1>       kLateInput{0.005};
constexpr design::OutputDelay<1>      kLateReading{0.005};
constexpr design::Require             kMargin{.phase_margin = 30.0};

template<const auto&... Opts>
inline constexpr auto kPidOn = design::pid(design::FOPDT{.K = 0.1, .L = 0.02, .tau = 0.5}, 0.01, design::SIMC{.tau_c = 0.15}, Opts...);
template<const auto&... Opts>
inline constexpr auto kLqOn = design::state_feedback(kCart, 0.01, kWeights, Opts...);
template<const auto&... Opts>
inline constexpr auto kMpcOn = design::mpc<6, 2>(kCart, 0.01, design::MPCCost{.Qy = 10.0}, design::TrackedOutputs{}, Opts...);
template<const auto&... Opts>
inline constexpr auto kKalmanOn = design::kalman(kCart, 0.01, kNoise, Opts...);
template<const auto&... Opts>
inline constexpr auto kPlacedOn = design::observer(kCart, 0.01, design::ObserverPoles{0.8, 0.82}, Opts...);
template<const auto&... Opts>
inline constexpr auto kMheOn = design::mhe<3>(kCart, 0.01, kNoise, Opts...);

constexpr design::MeasurementFilter kReadingFilter{design::lowpass<1>({.cutoff = 10.0}, 0.01)};
constexpr design::OperatingPoint    kStepTestAt{.x = {}, .u = {1.0}, .y = {1.0}};
constexpr design::TrackedOutputs<>  kTracked{};
constexpr design::IntegralAction    kIntegral{.Q = 80.0};
constexpr design::Handover          kFade{.fade_time = 0.1};
constexpr design::StateLimits       kLean{.states = {1}, .outer = {0}, .lower = -0.3, .upper = 0.3};
constexpr design::StateLimits       kSpeed{.states = {1}, .lower = {-0.4}, .upper = {0.4}};
constexpr design::InitialEstimate   kStart{0.1, 0.0};
constexpr design::DareCost          kDare{};
constexpr design::HoldSteps         kHold{2, 4};
constexpr design::QPIterations      kIterations{20};
constexpr design::RecursiveArrival  kPropagated{};

/** @brief The option of @p With holds RAM on its ::Tunable, and on no store does the design without it hold more. */
template<const auto& Bare, const auto& With>
inline constexpr bool holds_its_own = sizeof(Law<Bare, float>) <= sizeof(Law<With, float>) && sizeof(typename Law<Bare, float>::Tunable) < sizeof(typename Law<With, float>::Tunable)
                                   && sizeof(typename Law<Bare, float>::Dense) <= sizeof(typename Law<With, float>::Dense);

/** @brief The option of @p With is read at design time alone, or changes a number the law holds anyway: the same RAM on every store. */
template<const auto& Bare, const auto& With>
inline constexpr bool holds_nothing = sizeof(Law<Bare, float>) == sizeof(Law<With, float>) && sizeof(typename Law<Bare, float>::Tunable) == sizeof(typename Law<With, float>::Tunable)
                                   && sizeof(typename Law<Bare, float>::Dense) == sizeof(typename Law<With, float>::Dense);

/** @brief The same on the recursive filter of a Kalman design. */
template<const auto& Bare, const auto& With>
inline constexpr bool recursive_holds_no_more = sizeof(typename Law<Bare, float>::Recursive) <= sizeof(typename Law<With, float>::Recursive);

/**
 * @brief A SISO law of a design that gives no limit: the getters read them unbounded, and set_limits has
 *        no place for one, which is refused at compile time (checks/refusals/)
 */
template<typename L>
void refuses_left_out(L& law) {
    const auto lim = law.actuator_limits();
    using T = std::remove_cvref_t<decltype(lim.upper[0])>;
    constexpr T max = damp::numeric_limits<T>::max();
    CHECK(lim.upper[0] == max);
    CHECK(lim.lower[0] == -max);
    static_assert(!detail::limits_held<L, design::ActuatorLimits<>> && !detail::limits_held<L, design::ActuatorRateLimits<>>);
}

/** @brief The ::Dense of the same design takes the limit its Law refuses. */
template<typename D>
void dense_takes(D dense) {
    REQUIRE(dense.set_limits(design::ActuatorLimits{.lower = -1.0, .upper = 1.0}));
    CHECK(static_cast<double>(dense.actuator_limits().upper[0]) == 1.0);
}

} // namespace

TEST_SUITE("Pay for what you use") {
    TEST_CASE("a limit a design leaves out holds no RAM on its Law and Law, and ::Dense holds every limit") {
        static_assert(sizeof(Law<kPidBare, float>::Tunable) < sizeof(Law<kPidBox, float>::Tunable));
        static_assert(sizeof(Law<kPidBox, float>::Tunable) < sizeof(Law<kPidAll, float>::Tunable));
        static_assert(sizeof(Law<kPidBare, float>) == sizeof(Law<kPidBox, float>)); // Law's limits are the type's: none in RAM
        static_assert(sizeof(Law<kPidAll, float>::Tunable) < sizeof(Law<kPidAll, float>::Dense));
        static_assert(sizeof(Law<kPidBare, float>::Dense) == sizeof(Law<kPidAll, float>::Dense)); // the dense runtime holds every limit
        static_assert(sizeof(Law<kLqrBare, float>::Tunable) < sizeof(Law<kLqrBox, float>::Tunable));
        static_assert(sizeof(Law<kLqrBare, float>) == sizeof(Law<kLqrBox, float>));
        //! The flag valid() reads takes no room on a checked design's law.
        static_assert(std::is_empty_v<detail::Validity<detail::Checked::where_declared>> && !std::is_empty_v<detail::Validity<detail::Checked::at_run_time>>);
        static_assert(!detail::Access::holds_limit<Law<kPidBare, float>, design::kind::ActuatorLimits> && !detail::Access::holds_limit<Law<kPidBare, float>, design::kind::ActuatorRateLimits>);
        static_assert(detail::Access::holds_limit<Law<kPidAll, float>, design::kind::ActuatorLimits> && detail::Access::holds_limit<Law<kPidAll, float>, design::kind::ActuatorRateLimits>);
        static_assert(detail::Access::holds_limit<Law<kPidBare, float>::Dense, design::kind::ActuatorLimits> && detail::Access::holds_limit<Law<kPidBare, float>::Dense, design::kind::ActuatorRateLimits>);
    }

    TEST_CASE("an option of a PID, an LQ law, an MPC, an MHE, or a filter holds RAM only where the design gives it") {
        static_assert(holds_its_own<kPidOn<>, kPidOn<kStepTestAt>>);
        static_assert(holds_its_own<kLqOn<>, kLqOn<kHeldAt>> && holds_its_own<kLqOn<>, kLqOn<kLateInput>> && holds_its_own<kLqOn<>, kLqOn<kMeasured>> && holds_its_own<kLqOn<>, kLqOn<kTracked>>);
        static_assert(holds_its_own<kLqOn<>, kLqOn<kRate>> && holds_its_own<kLqOn<>, kLqOn<kFade>> && holds_its_own<kLqOn<>, kLqOn<kLean>> && holds_its_own<kLqOn<kTracked>, kLqOn<kIntegral>>);
        static_assert(holds_its_own<kLqOn<>, kLqOn<kNoise>> && holds_its_own<kLqOn<kNoise>, kLqOn<kNoise, kLateReading>> && holds_its_own<kLqOn<kNoise, kTracked>, kLqOn<kNoise, kWalk>>);
        static_assert(holds_its_own<kMpcOn<>, kMpcOn<kHeldAt>> && holds_its_own<kMpcOn<>, kMpcOn<kLateInput>> && holds_its_own<kMpcOn<>, kMpcOn<kMeasured>> && holds_its_own<kMpcOn<>, kMpcOn<kHold>>);
        static_assert(holds_its_own<kMpcOn<>, kMpcOn<kNoise>> && holds_its_own<kMpcOn<kNoise>, kMpcOn<kNoise, kLateReading>> && holds_its_own<kMpcOn<kBox>, kMpcOn<kBox, kHeldAt>>);
        static_assert(holds_its_own<kMheOn<>, kMheOn<kHeldAt>> && holds_its_own<kMheOn<>, kMheOn<kLateInput>> && holds_its_own<kMheOn<>, kMheOn<kLateReading>> && holds_its_own<kMheOn<>, kMheOn<kMeasured>>);
        static_assert(holds_its_own<kMheOn<>, kMheOn<kWalk>> && holds_its_own<kMheOn<>, kMheOn<kSpeed>>);
        //! A RecursiveArrival holds its covariance, and without one no store does, ::Dense neither
        static_assert(holds_its_own<kMheOn<>, kMheOn<kPropagated>> && holds_its_own<kMheOn<kWalk>, kMheOn<kWalk, kPropagated>>);
        static_assert(sizeof(Law<kMheOn<>, float>) < sizeof(Law<kMheOn<kPropagated>, float>) && sizeof(Law<kMheOn<>, float>::Dense) < sizeof(Law<kMheOn<kPropagated>, float>::Dense));
        static_assert(holds_its_own<kKalmanOn<>, kKalmanOn<kHeldAt>> && holds_its_own<kKalmanOn<>, kKalmanOn<kLateInput>> && holds_its_own<kKalmanOn<>, kKalmanOn<kLateReading>>);
        static_assert(holds_its_own<kKalmanOn<>, kKalmanOn<kMeasured>> && holds_its_own<kKalmanOn<>, kKalmanOn<kWalk>> && holds_its_own<kKalmanOn<kWalk>, kKalmanOn<kWalk, kLoad>>);
        static_assert(recursive_holds_no_more<kKalmanOn<>, kKalmanOn<kHeldAt>> && recursive_holds_no_more<kKalmanOn<>, kKalmanOn<kLateReading>> && recursive_holds_no_more<kKalmanOn<>, kKalmanOn<kWalk>>);
        static_assert(holds_its_own<kPlacedOn<>, kPlacedOn<kHeldAt>> && holds_its_own<kPlacedOn<>, kPlacedOn<kLateInput>> && holds_its_own<kPlacedOn<>, kPlacedOn<kLateReading>>);
    }

    TEST_CASE("an option that only the design reads costs its law no RAM") {
        //! A MeasurementFilter is in the loop the gains are tuned on, and the firmware ticks it itself: the law does not hold it.
        static_assert(holds_nothing<kPidOn<>, kPidOn<kReadingFilter>> && holds_nothing<kPidOn<>, kPidOn<kLateInput>> && holds_nothing<kPidOn<>, kPidOn<kMargin>>);
        static_assert(holds_nothing<kLqOn<>, kLqOn<kMargin>> && holds_nothing<kMpcOn<>, kMpcOn<kMargin>> && holds_nothing<kMpcOn<>, kMpcOn<kDare>>);
        static_assert(holds_nothing<kMpcOn<kBox>, kMpcOn<kBox, kIterations>> && holds_nothing<kMheOn<kSpeed>, kMheOn<kSpeed, kIterations>>);
        //! A start is a constant of the Law, and a member of the others with the option or without, 0 there.
        static_assert(holds_nothing<kLqOn<kNoise>, kLqOn<kNoise, kStart>> && holds_nothing<kMpcOn<kNoise>, kMpcOn<kNoise, kStart>> && holds_nothing<kKalmanOn<>, kKalmanOn<kStart>>);
        static_assert(holds_nothing<kPlacedOn<>, kPlacedOn<kStart>> && holds_nothing<kMheOn<>, kMheOn<kStart>>);
    }

    TEST_CASE_TEMPLATE("every SISO law's Law refuses a limit its design left out, its Law sets none; ::Dense takes it", T, float, double) {
        static_assert(!HoldsLimits<Law<kPidBare, T>> && !HoldsLimits<Law<kPrBare, T>> && !HoldsLimits<Law<kLeadLagBare, T>>);
        static_assert(!HoldsLimits<Law<kSmcBare, T>> && !HoldsLimits<Law<kStsmcBare, T>> && !HoldsLimits<Law<kAdrcBare, T>>);
        static_assert(!HoldsLimits<Law<kEscBare, T>> && !HoldsLimits<Law<kSmithWhole, T>>);
        {
            typename Law<kPidBare, T>::Tunable law;
            Law<kPidBare, T>                   constant;
            refuses_left_out(law);
            CHECK(constant.actuator_limits().upper[0] == damp::numeric_limits<T>::max());
            CHECK(law.integral_limits().upper[0] == damp::numeric_limits<T>::max());
            static_assert(!detail::limits_held<typename Law<kPidBare, T>::Tunable, design::IntegralLimits<>>);
            CHECK(law.valid());
            CHECK(constant.valid());
            dense_takes(typename Law<kPidBare, T>::Dense{kPidBare});
        }
        {
            typename Law<kPrBare, T>::Tunable law;
            refuses_left_out(law);
            static_assert(!detail::limits_held<typename Law<kPrBare, T>::Tunable, design::IntegralLimits<>>);
            dense_takes(typename Law<kPrBare, T>::Dense{kPrBare});
        }
        {
            typename Law<kLeadLagBare, T>::Tunable law;
            refuses_left_out(law);
            dense_takes(typename Law<kLeadLagBare, T>::Dense{kLeadLagBare});
        }
        {
            typename Law<kSmcBare, T>::Tunable law;
            refuses_left_out(law);
            dense_takes(typename Law<kSmcBare, T>::Dense{kSmcBare});
        }
        {
            typename Law<kStsmcBare, T>::Tunable law;
            refuses_left_out(law);
            dense_takes(typename Law<kStsmcBare, T>::Dense{kStsmcBare});
        }
        {
            typename Law<kAdrcBare, T>::Tunable law;
            refuses_left_out(law);
            CHECK(law.valid());
            dense_takes(typename Law<kAdrcBare, T>::Dense{kAdrcBare});
        }
        {
            typename Law<kEscBare, T>::Tunable law;
            refuses_left_out(law);
            dense_takes(typename Law<kEscBare, T>::Dense{kEscBare});
        }
    }

    TEST_CASE_TEMPLATE("a limit the design gives is held and moved at run time on its Law, and a constant of the type on its Law", T, float, double) {
        typename Law<kPidAll, T>::Tunable law;
        Law<kPidAll, T>                   constant;
        CHECK(law.actuator_limits().upper[0] == T{1});
        CHECK(law.integral_limits().upper[0] == static_cast<T>(0.5));
        CHECK(law.actuator_rate_limits().upper[0] == T{50});
        CHECK(constant.actuator_limits().upper[0] == T{1});
        CHECK(constant.integral_limits().upper[0] == static_cast<T>(0.5));
        CHECK(constant.actuator_rate_limits().upper[0] == T{50});
        CHECK(within_ulps(detail::Access::actuator_move(constant).upper(0), detail::Access::actuator_move(law).upper(0), T{4}));
        REQUIRE(law.set_limits(design::ActuatorLimits{.lower = static_cast<T>(-0.25), .upper = static_cast<T>(0.25)}, design::ActuatorRateLimits{.lower = T{-1000}, .upper = T{1000}}));
        CHECK(law.step(T{10}, T{0}) == static_cast<T>(0.25));
        CHECK(within_ulps(constant.step(T{10}, T{0}), detail::Access::actuator_move(constant).upper(0), T{4})); // the design's move from 0: 50·T_s
    }

    TEST_CASE_TEMPLATE("a law with a limit left out runs the commands of its ::Dense", T, float, double) {
        //! The bare PID holds no clamp; its ::Dense clamps into unbounded boxes, which never bind.
        typename Law<kPidBare, T>::Tunable law;
        Law<kPidBare, T>                   constant;
        typename Law<kPidBare, T>::Dense   dense{kPidBare};
        for (int k = 0; k < 400; ++k) {
            const T r = static_cast<T>(damp::sin(0.02 * k));
            const T y = static_cast<T>(0.3 * damp::sin(0.05 * k));
            const T a = law.step(r, y);
            const T b = constant.step(r, y);
            const T c = dense.step(r, y);
            CHECK(within_ulps(a, c, T{64}, T{1}));
            CHECK(within_ulps(b, c, T{64}, T{1}));
        }
    }

    TEST_CASE_TEMPLATE("an LQ law's Law refuses the input and integrator limits its design left out, and its Law sets none", T, float, double) {
        typename Law<kLqrBare, T>::Tunable lqr;
        Law<kLqrBare, T>                   constant;
        typename Law<kLqiBare, T>::Tunable lqi;
        constexpr T                        max = damp::numeric_limits<T>::max();
        static_assert(ReadsLimits<Law<kLqrBare, T>> && !HoldsLimits<Law<kLqrBare, T>>);
        using Bare = typename Law<kLqrBare, T>::Tunable;
        CHECK(constant.actuator_limits().upper[0] == max);
        CHECK(lqr.valid());
        CHECK(constant.valid());
        refuses_left_out(lqr);
        dense_takes(typename Law<kLqrBare, T>::Dense{damp::as<T>(kLqrBare)});
        static_assert(!detail::limits_held<typename Law<kLqiBare, T>::Tunable, design::IntegralLimits<>>);
        CHECK(lqi.integral_limits().upper[0] == max);
        //! A StateLimits the design leaves out is a constant of the type: one given to its Law does not compile.
        static_assert(!detail::limits_held<Bare, design::StateLimits<1>> && detail::limits_held<typename Law<kLqrBare, T>::Dense, design::StateLimits<1>>);
        typename Law<kLqrBare, T>::Dense dense{damp::as<T>(kLqrBare)};
        CHECK(dense.set_limits(design::StateLimits{.states = {1}, .outer = {0}, .lower = static_cast<T>(-0.3), .upper = static_cast<T>(0.3)}));
        //! The Law with an ActuatorLimits moves it.
        typename Law<kLqrBox, T>::Tunable boxed;
        REQUIRE(boxed.set_limits(design::ActuatorLimits{.lower = static_cast<T>(-0.5), .upper = static_cast<T>(0.5)}));
        CHECK(boxed.actuator_limits().upper[0] == static_cast<T>(0.5));
    }

    TEST_CASE_TEMPLATE("a DisturbanceLimits is structure: d̂'s box held and clamped only where the design gives one", T, float, double) {
        //! An LQG with a disturbance model: the box on d̂ takes RAM on the Law only with a DisturbanceLimits, none on Law, and ::Dense holds one always.
        static_assert(sizeof(typename Law<kLqgDistBare, T>::Tunable) < sizeof(typename Law<kLqgDistLoad, T>::Tunable));
        static_assert(sizeof(Law<kLqgDistBare, T>) == sizeof(Law<kLqgDistLoad, T>));
        static_assert(sizeof(typename Law<kLqgDistBare, T>::Dense) == sizeof(typename Law<kLqgDistLoad, T>::Dense));
        CHECK(kLqgDistLoad.limits.disturbance.upper(0) == 0.5);
        CHECK(kLqgDistBare.limits.disturbance.upper(0) == damp::numeric_limits<double>::max());
        constexpr T                            max = damp::numeric_limits<T>::max();
        typename Law<kLqgDistBare, T>::Tunable bare;
        typename Law<kLqgDistLoad, T>::Tunable load;
        CHECK(bare.disturbance_limits().upper[0] == max);
        static_assert(!detail::limits_held<typename Law<kLqgDistBare, T>::Tunable, design::DisturbanceLimits<>>); // a box the design left out: no clamp to move
        const design::DisturbanceLimits      lim{.lower = T{-1}, .upper = T{1}};
        typename Law<kLqgDistBare, T>::Dense dense{damp::as<T>(kLqgDistBare)};
        CHECK(dense.set_limits(lim));
        CHECK(load.disturbance_limits().upper[0] == static_cast<T>(0.5));
        CHECK(load.set_limits(lim));
        CHECK(load.disturbance_limits().upper[0] == T{1});
        //! A load past the box: d̂ stops at it on the Law and on Law, and runs past it without one.
        Law<kLqgDistLoad, T>                   constant;
        typename Law<kLqgDistLoad, T>::Tunable held;
        CHECK(constant.disturbance_limits().upper[0] == static_cast<T>(0.5));
        ColVec<2, double> x{};
        for (int k = 0; k < 3000; ++k) {
            const ColVec<1, T> y{static_cast<T>(x(0))};
            const ColVec<1, T> u = constant.step(ColVec<1, T>{T{0}}, y);
            static_cast<void>(held.step(ColVec<1, T>{T{0}}, y));
            static_cast<void>(bare.step(ColVec<1, T>{T{0}}, y));
            const double v = static_cast<double>(u(0)) + 2.0; // a load of 2 on the input
            x = ColVec{x(0) + (0.01 * x(1)), x(1) + (0.01 * v)};
        }
        CHECK(constant.disturbance_estimate() <= static_cast<T>(0.5));
        CHECK(held.disturbance_estimate() <= static_cast<T>(0.5));
        CHECK(bare.disturbance_estimate() > static_cast<T>(0.5));
        //! An MPC with a disturbance model: the same on its Law, its ::Tunable (whose QP data stay members) and its ::Dense.
        static_assert(sizeof(typename Law<kMpcDistBare, T>::Tunable) < sizeof(typename Law<kMpcDistLoad, T>::Tunable));
        static_assert(sizeof(typename Law<kMpcDistBare, T>::Dense) == sizeof(typename Law<kMpcDistLoad, T>::Dense));
        CHECK(kMpcDistLoad.limits.disturbance.upper(0) == 0.5);
        static_assert(!detail::limits_held<typename Law<kMpcDistBare, T>::Tunable, design::DisturbanceLimits<>>); // set_limits with one does not compile
        typename Law<kMpcDistBare, T>::Tunable mpc;
        CHECK(mpc.disturbance_limits().upper[0] == max);
        typename Law<kMpcDistBare, T>::Dense mpc_dense{damp::as<T>(kMpcDistBare)};
        CHECK(mpc_dense.set_limits(design::DisturbanceLimits{.lower = T{-1}, .upper = T{1}}));
        typename Law<kMpcDistLoad, T>::Tunable mpc_load;
        CHECK(mpc_load.disturbance_limits().upper[0] == static_cast<T>(0.5));
    }

    TEST_CASE_TEMPLATE("an MPC's ActuatorLimits are structure on its Law, and the soft rows' slack on every spelling", T, float, double) {
        using Bare = Law<kMpcBare, T>;
        using Box = Law<kMpcBox, T>;
        static_assert(Bare::NI1 == 0 && Bare::NZ1 == 3);                             // no rows, and no slack: the QP is its unconstrained minimum
        static_assert(Box::NI1 == 3 && Box::NZ1 == 3 && Law<kMpcSoft, T>::NZ1 == 4); // u's rows; a StateLimits brings the slack
        static_assert(sizeof(Bare) < sizeof(Box) && sizeof(Box) < sizeof(Law<kMpcSoft, T>));
        static_assert(sizeof(typename Bare::Dense) == sizeof(typename Box::Dense) && std::is_same_v<typename Bare::Dense, typename Box::Dense>); // the dense runtime holds u's rows, for set_limits
        static_assert(Law<kMpcDistBare, T>::NI1 == 0 && Law<kMpcDistBare, T>::Tunable::NI1 == 0 && Law<kMpcDistBare, T>::Dense::NI1 == 3);
        static_assert(std::is_empty_v<decltype(kMpcBox.mpc.integer_inputs)> && !std::is_empty_v<decltype(kMpcSteps.mpc.integer_inputs)>); // without an IntegerInputs, no list held
        using Steps = Law<kMpcSteps, T>;
        static_assert(sizeof(Steps) >= sizeof(damp::detail::IntegerSearch<Steps::NZ1, Steps::NI1, 3, T>) + sizeof(T) * Steps::NZ1 * Steps::NZ1); // its branch and bound works in the law, beside the factor, not on the stack
        static_assert(!requires(Bare& l) { l.qp_solver(); } && requires(Box& l) { l.qp_solver(); });                                             // no QP to solve: the first move is a gain on its gradient
        Bare law;
        refuses_left_out(law);
        typename Law<kMpcDistBare, T>::Tunable filtered;
        refuses_left_out(filtered);
        typename Bare::Dense dense{damp::as<T>(kMpcBare)};
        dense_takes(dense);

        //! With no limit to meet the Law is the ::Dense, through a reset, a feedforward and a clamp downstream.
        ColVec<2, T> x{};
        for (int k = 0; k < 60; ++k) {
            const T r = (k < 30) ? T{1} : T{-0.5};
            const T u = (k % 7 == 3) ? law.step(r, x, static_cast<T>(0.1), x) : law.step(r, x);
            const T v = (k % 7 == 3) ? dense.step(r, x, static_cast<T>(0.1), x) : dense.step(r, x);
            CHECK(within_ulps(u, v, T{256}, T{20}));
            CHECK(law.last_qp_status() == QPStatus::Success);
            CHECK(law.last_slack() == T{0});
            CHECK(within_ulps(law.last_cost(), dense.last_cost(), T{1024}, damp::max(T{1}, damp::abs(dense.last_cost()))));
            const T applied = damp::clamp(u, T{-5}, T{5});
            law.back_calculate(applied);
            dense.back_calculate(applied);
            x = ColVec<2, T>{x(0) + (static_cast<T>(0.01) * x(1)), x(1) + (static_cast<T>(0.01) * applied)};
            if (k == 45) {
                law.reset();
                dense.reset();
            }
        }

        //! A state that is not finite moves nothing and says so, and the next tick runs.
        const T held = law.last_command();
        const T u = law.step(T{1}, ColVec<2, T>{runtime_nan<T>(), T{0}});
        CHECK(law.last_qp_status() == QPStatus::NonFinite);
        CHECK(u == held);
        CHECK(law.last_cost() == T{0});
        CHECK(damp::isfinite(law.step(T{1}, x)));
        CHECK(law.last_qp_status() == QPStatus::Success);
    }

    TEST_CASE_TEMPLATE("an MHE's DisturbanceLimits are structure on its Law", T, float, double) {
        using Bare = Law<kMheBare, T>;
        using Load = Law<kMheLoad, T>;
        static_assert(Bare::NI == 0 && Load::NI == 5);
        static_assert(sizeof(Bare) < sizeof(Load) && sizeof(typename Bare::Dense) == sizeof(typename Load::Dense));
        static_assert(sizeof(typename Bare::Tunable) < sizeof(typename Load::Tunable) && !std::is_same_v<typename Bare::Tunable, typename Bare::Dense>); // its structure too
        Bare law;
        Load held;
        static_assert(!detail::limits_held<Bare, design::DisturbanceLimits<>>); // set_limits with one does not compile
        CHECK(law.disturbance_limits().upper[0] == damp::numeric_limits<T>::max());
        CHECK(held.disturbance_limits().upper[0] == T{0.5});
        typename Bare::Dense dense{damp::as<T>(kMheBare)};
        //! With no limit to meet the Law is the ::Dense.
        for (int k = 0; k < 40; ++k) {
            const ColVec<1, T> y{static_cast<T>(0.001 * k * k)};
            const ColVec<1, T> u{static_cast<T>(0.1 * (k % 5))};
            CHECK(within_ulps(law.step(y, u), dense.step(y, u), T{4096}, T{1}));
            static_cast<void>(held.step(y, u));
            CHECK(damp::abs(held.disturbance_estimate()) <= T{0.5});
        }
        CHECK(dense.set_limits(design::DisturbanceLimits{.lower = T{-1}, .upper = T{1}}));
    }

    TEST_CASE_TEMPLATE("an ESC's OptimumLimits and its low-pass are structure", T, float, double) {
        //! kEscBand gives û a band and no low-pass (lowpass_omega = 0); kEscBare a low-pass and no band.
        static_assert(sizeof(Law<kEscBand, T>) < sizeof(Law<kEscBare, T>)); // no low-pass state
        static_assert(sizeof(typename Law<kEscBare, T>::Dense) == sizeof(typename Law<kEscBand, T>::Dense));
        typename Law<kEscBand, T>::Tunable law;
        Law<kEscBand, T>                   constant;
        typename Law<kEscBand, T>::Dense   dense{kEscBand};
        CHECK(law.optimum_limits().lower[0] == static_cast<T>(0.2));
        CHECK(constant.optimum_limits().upper[0] == static_cast<T>(0.8));
        CHECK(law.gains().lowpass_omega == T{0});
        auto g = law.gains();
        g.lowpass_omega = T{10};
        CHECK_FALSE(law.set_gains(g)); // a low-pass its design left out
        CHECK(dense.set_gains(g));
        typename Law<kEscBare, T>::Tunable bare;
        static_assert(!detail::limits_held<typename Law<kEscBare, T>::Tunable, design::OptimumLimits<>>); // a band its design left out
        //! A maximum at 2, outside the band: û stops at its upper end on every spelling.
        T ul = law.input();
        T uc = constant.input();
        T ud = dense.input();
        for (int k = 0; k < 4000; ++k) {
            ul = law.step(-(ul - T{2}) * (ul - T{2}));
            uc = constant.step(-(uc - T{2}) * (uc - T{2}));
            ud = dense.step(-(ud - T{2}) * (ud - T{2}));
        }
        CHECK(law.optimum() == static_cast<T>(0.8));
        CHECK(constant.optimum() == static_cast<T>(0.8));
        CHECK(dense.optimum() == static_cast<T>(0.8));
    }

    TEST_CASE_TEMPLATE("a Smith predictor's stale gain is structure: none for a delay of whole samples", T, float, double) {
        CHECK(kSmithWhole.b_stale == 0.0);
        CHECK(kSmithSplit.b_stale != 0.0);
        static_assert(sizeof(Law<kSmithWhole, double>::Tunable) < sizeof(Law<kSmithSplit, double>::Tunable)); // in float, x86-64's 8-byte size_t pads the gain away
        static_assert(sizeof(typename Law<kSmithWhole, T>::Dense) == sizeof(typename Law<kSmithSplit, T>::Dense));
        typename Law<kSmithWhole, T>::Tunable law;
        Law<kSmithWhole, T>                   constant;
        typename Law<kSmithWhole, T>::Dense   dense{kSmithWhole};
        CHECK(detail::Access::model_gains(law).stale == T{0});
        for (int k = 0; k < 200; ++k) {
            const T y = static_cast<T>(0.3 * damp::sin(0.05 * k));
            const T a = law.step(T{1}, y);
            const T b = constant.step(T{1}, y);
            const T c = dense.step(T{1}, y);
            CHECK(within_ulps(a, c, T{64}, T{1}));
            CHECK(within_ulps(b, c, T{64}, T{1}));
        }
    }

    TEST_CASE("a Cascade reads its inner law's move a tick, and over an inner law without limits checks none") {
        using PI = PIController<double>;
        static_assert(!detail::Access::holds_limit<Law<kPidBare, double>::Tunable, design::kind::ActuatorRateLimits> && !detail::Access::holds_limit<Law<kPidBare, double>::Tunable, design::kind::ActuatorLimits>);
        static_assert(detail::Access::holds_limit<PI, design::kind::ActuatorRateLimits> && detail::Access::holds_limit<PI, design::kind::ActuatorLimits>);
        //! The inner law's move a tick is the one formed where its limit was set.
        const PI slewed{design::pid(design::Parallel{.Kp = 10.0}, 0.01, design::ActuatorRateLimits{.lower = {-1.0}, .upper = {1.0}})};
        CHECK(within_ulps(detail::Access::actuator_move(slewed).upper(0), 0.01));
        CHECK(detail::Access::actuator_move(slewed).lower(0) == -detail::Access::actuator_move(slewed).upper(0));
        //! An outer PI over an inner Law with no limit: the cascade checks none, and nothing holds the outer law.
        const PI                                            outer{design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 0.01)};
        Cascade<PI, Law<kPidBare, double>::Tunable, double> free{outer, Law<kPidBare, double>::Tunable{}};
        for (int k = 0; k < 20; ++k) {
            static_cast<void>(free.step(1.0, 0.0, 0.0));
        }
        CHECK(free.outer().i_term() > 1.0); // 20 ticks of Kᵢ·T_s·1, never held
    }

    TEST_CASE("PIDController: a back_calculate after a measured tick that did not run gives nothing back") {
        auto pid = PIController<double>{design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, kBox)};
        static_cast<void>(pid.step(0.1, 0.0)); // inside the limits: the tick added Kᵢ·T_s·0.1 to the integral
        const double held = pid.i_term();
        REQUIRE(held > 0.0);
        static_cast<void>(pid.step(10.0, 0.0, -1.0)); // no period: the state holds
        pid.back_calculate(-1.0);
        CHECK(pid.i_term() == held);
    }
}
