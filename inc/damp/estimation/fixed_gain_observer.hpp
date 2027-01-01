// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fixed_gain_observer.hpp
 * @brief The fixed-gain state observer (FixedGainObserver), the runtime of every filter design, and
 *        its Law<kRes, T>
 *
 * FixedGainObserver is the fixed-gain observer: it holds a gain and the model, and runs any
 * design::observer result (observer.hpp): the steady-state Kalman gain of a KalmanNoise
 * (design::kalman, the filter DARE), a gain placed at ObserverPoles, or one given as an
 * ObserverGain, on the model the options build. It is the estimator inside LQG, LQGI, and an
 * MPC through a filter, with the disturbance anchor the offset-free laws use. For a covariance that
 * updates (R or C changing per reading, a reading at no fixed rate) use KalmanFilter (kalman_filter.hpp),
 * `Law<kRes, T>::Recursive` of a Kalman design.
 *
 * Every design result carries MATLAB®'s two gains: the predictor gain L and the innovation gain M
 * (MATLAB®'s Mx), with L = A M. The observer runs M in the current form:
 *
 *     x̂[k|k−1] = A x̂[k−1|k−1] + B u[k−1]                   (predict)
 *     x̂[k|k]   = x̂[k|k−1] + M (y[k] − C x̂[k|k−1] − D u)      (update)
 *
 * so the error after an update evolves as e[k|k] = (I − M C) A e[k−1|k−1], whose eigenvalues are
 * the design's error poles (ObserverResult::e).
 *
 * Example: observer for a double integrator (position measured, velocity estimated)
 * @code
 * #include "damp/estimation/observer.hpp"
 * #include "damp/systems/state_space.hpp"
 *
 * using namespace damp;
 *
 * constexpr StateSpace kSys{
 *     .A = Matrix{{1.0, 0.1}, {0.0, 1.0}}, // 10 Hz discrete double integrator
 *     .B = Matrix{{0.005}, {0.1}},
 *     .C = Matrix{{1.0, 0.0}}, // measure position only
 *     .Ts = 0.1,
 * };
 *
 * // Place the error poles inside the unit circle (faster than the plant).
 * constexpr auto kPlaced = design::observer(kSys, design::ObserverPoles{0.3, 0.4});
 * static constinit FixedGainObserver observer{kPlaced.as<float>()}; // deploy in float; a failed design does not compile
 *
 * // The steady-state Kalman gain of a noise instead, which also reports each reading's NIS
 * constexpr auto kKalman = design::kalman(kSys, design::KalmanNoise{.Q = Matrix{{0.0, 0.0}, {0.0, 1e-3}}, .R = 1e-2});
 * static constinit FixedGainObserver kf{kKalman.as<float>()};
 *
 * // Each tick, with the position read and the command applied over the last period
 * float tick(float position, float u_last) {
 *     const auto x_hat = observer.step(ColVec{position}, ColVec{u_last}); // or observer.predict(u); observer.update(y);
 *     kf.predict(ColVec{u_last});
 *     kf.update(ColVec{position}, {.max_nis = 6.63F}); // a glitch is rejected: kf.last_status() == UpdateStatus::rejected
 *     return x_hat(1);                                 // the speed
 * }
 * @endcode
 *
 * @see "An Introduction to Observers" (Luenberger, 1971), IEEE TAC
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 * @see observer.hpp: design::observer, the gain this observer runs; kalman_filter.hpp: KalmanFilter (the recursive filter)
 */

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export (disturbance_limits() returns a DisturbanceLimits)
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/kalman_filter.hpp"   // design::ObserverResult, the designs the observer runs; KalmanFilter, Law<kRes, T>::Recursive
#include "damp/estimation/observer_shape.hpp"  // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief Which of the fixed-gain observer's optional members an Off stands in for (Off, maybe). */
enum class ObserverSlot : uint8_t {
    observer_input,          ///< FixedGainObserver's held input (a design whose D is 0)
    observer_point,          ///< FixedGainObserver's operating point (a design about no point)
    observer_box,            ///< FixedGainObserver's box on d̂ (no disturbance model, a law's observer, or a `constexpr` design that bounds none)
    observer_box_about,      ///< FixedGainObserver's d̂ box less the anchor's d, which updates clamp into (no disturbance model, a law's observer, or no bound)
    observer_whitener,       ///< FixedGainObserver's whitener of the innovation (a gain placed or given, or a law's observer)
    observer_reading,        ///< FixedGainObserver's record that log_likelihood() has a reading (as observer_whitener)
    observer_gate,           ///< FixedGainObserver's own gate (a design without an InnovationGate)
    observer_start,          ///< FixedGainObserver's x̂₀, which reset() returns to (a Law's, whose x̂₀ is a constant of the type)
    observer_start_absolute, ///< FixedGainObserver's record that x̂₀ is an InitialEstimate's, which set_operating_point leaves in place (no point, or on constants)
};

/** @brief What a FixedGainObserver on members holds beyond its model, its gain, and its start: each part a bit (detail/parts.hpp). */
enum class ObserverParts : uint8_t {
    none = 0,           ///< The model, the gain, and the start alone
    box = 1U << 0,      ///< Its own box on d̂, which it clamps into (a law's observer leaves the box to the law; moot without disturbance states)
    whitener = 1U << 1, ///< The whitener of a Kalman design's innovation covariance, for nis() and an InnovationGate
    anchor = 1U << 2,   ///< The anchor its estimate is stored relative to, which an MPC or a composition moves to its target (an LQ law's filter holds none; moot without disturbance states)
    gate = 1U << 3,     ///< The gate each reading passes, a law's InnovationGate, beside the whitener it reads
};

/** @brief ObserverParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<ObserverParts> = true;

/** @brief The options a FixedGainObserver built from a model and a gain takes after them: the estimate it starts from. It holds no covariance. */
using fixed_gain_observer_options = option_set<kind::InitialEstimate>;

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::ObserverSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {

namespace detail {

/**
 * @brief Where a FixedGainObserver keeps its model and gain: in the object, dense, any value at run
 *        time (Law<kRes, T>::Dense's), and where its shape runs about an operating point, the point,
 *        members
 *
 * A store says only what the observer's shape and scalar do not: here, the parts it holds. The
 * observer reads the store `of<S, T>` on its own shape and scalar, as it reads every store
 * (a `constexpr` design's ObserverStore names itself there).
 *
 * @tparam Parts  What it holds beyond the model, the gain, and the start x̂₀, which a store on members always holds:
 *                its own box on d̂, a Kalman design's whitener, and the anchor (ObserverParts)
 */
template<ObserverParts Parts = ObserverParts::box | ObserverParts::anchor>
struct HeldObserver {
    /**
     * @brief The store on the observer's shape and scalar
     *
     * @tparam S The observer's sizes, and the plant of the point it runs about, as the design's type names it (design::ObserverResult)
     */
    template<ObserverShape S, typename T>
    struct of {
        static constexpr size_t NX = S.nx; ///< The observer's states
        static constexpr size_t NU = S.nu; ///< Inputs
        static constexpr size_t NY = S.ny; ///< Readings

        static constexpr bool       constant = false;               ///< The matrices are members
        static constexpr bool       point = S.about_point();        ///< The observer runs about an operating point, held as members
        static constexpr PointPlant plant = point_plant(S);         ///< The plant the point is of (zeros without one)
        static constexpr Checked    checked = Checked::at_run_time; ///< The design is checked at run time: valid() reports it
        static constexpr bool       feedthrough = true;             ///< D is held, any value: the observer holds the input for it
        static constexpr bool       disturbance_limited = true;     ///< A law on it holds a box on d̂, unbounded by default (set_limits)

        // the parts
        static constexpr ObserverParts parts = Parts;                                ///< What it holds beyond the model, the gain, and the start
        static constexpr bool          boxed = has(Parts, ObserverParts::box);       ///< The observer holds a box on d̂, unbounded by default (set_limits), and clamps into it
        static constexpr bool          fitted = has(Parts, ObserverParts::whitener); ///< The observer holds the whitener W, for nis() and an InnovationGate
        static constexpr bool          gated = has(Parts, ObserverParts::gate);      ///< The observer holds a gate, which every reading passes
        static constexpr bool          anchored = has(Parts, ObserverParts::anchor); ///< The observer stores its estimate relative to an anchor (with disturbance states)

        using Model = StateSpace<NX, NU, NY, T>; ///< A, B, C, D, and Ts
        using Gain = Matrix<NX, NY, T>;          ///< M
        using Whitener = Matrix<NY, NY, T>;      ///< W
        using GateLevel = HeldValue<T>;          ///< The gate's threshold

        template<size_t NXE>
        using PointX = ColVec<NXE, T>; ///< The point's x, on the model before d
        using PointU = ColVec<NU, T>;  ///< The point's u
        using PointY = ColVec<NY, T>;  ///< The point's y

        template<size_t N, typename U>
        using DisturbanceBox = HeldValue<Bounds<N, U>>; ///< The box on d̂, a member set_limits moves
    };
};

/** @brief The parts of a filter behind its design's gate, on a design whose @p Init holds one: the gate, and the whitener that it reads. */
template<FilterParts Init>
inline constexpr ObserverParts gate_parts = part_if(has(Init, FilterParts::gate), ObserverParts::gate | ObserverParts::whitener);

/** @brief What the FixedGainObserver of a design of the gain kind @p Spec holds on members: its own box, a Kalman design's whitener, the anchor, and the gate where the design has one. */
template<typename Spec, FilterParts Init>
inline constexpr ObserverParts design_observer_parts = ObserverParts::box | ObserverParts::anchor | gate_parts<Init>
                                                     | part_if(damp::is_same_v<Spec, design::kind::KalmanNoise>, ObserverParts::whitener);

/** @brief Whether @p R is a design whose model and gain a FixedGainObserver of the shape @p S runs (none, or a point of the same plant): none but an ObserverResult. */
template<typename R, ObserverShape S>
inline constexpr bool observer_result_for = false;

/** @brief design::observer's of its sizes, any kind, about a point of the observer's plant where it runs about one: its disturbance states, or any on an absolute observer (nd = 0). */
template<ObserverShape S, ObserverShape SR, typename U, typename Spec, FilterParts Init>
inline constexpr bool observer_result_for<design::ObserverResult<SR, U, Spec, Init>, S> = SR.nx == S.nx && SR.nu == S.nu && SR.ny == S.ny
                                                                                       && (S.nd == 0 || SR.nd == S.nd) && same_point(SR, S);

} // namespace detail

/**
 * @ingroup discrete_estimators
 * @brief Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error
 *        poles, or one you give.
 *
 * It runs any design of `design::kalman` or `design::observer`, and it is the estimator inside an LQG, an
 * LQGI, and an MPC with a filter. Each tick costs two matrix-vector products for the prediction and two for
 * the correction: at 10 states and 6 outputs, about 6 % of the multiply-accumulates of the recursive
 * KalmanFilter, with no square root. Use KalmanFilter where the noise or C changes from one reading to the
 * next, or where readings arrive at no fixed rate.
 *
 * @code
 * // A cart: x = [position, speed], u = force per unit mass, y = position
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * constexpr auto       kRes = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.0, 0.5), .R = 1e-6});
 * static constinit FixedGainObserver obs{kRes.as<float>()}; // a failed design does not compile
 *
 * // Each tick, for low latency: the reading, a law on the estimate, then the prediction with its command
 * float tick(float position) {
 *     obs.update(ColVec{position});
 *     const float u = (-4.0F * obs.state()[0]) - (3.0F * obs.state()[1]);
 *     obs.predict(ColVec{u});
 *     return u;
 * }
 * // Or both in one call, with the command applied over the last period:
 * // const auto x_hat = obs.step(ColVec{position}, ColVec{u_last});
 * @endcode
 *
 * `predict(u)` takes the input the plant receives over the period, and `update(y)` the reading at its end.
 * `step(y, u)` is both in one call. Call `predict` every tick, and `update` only when a reading arrives. A
 * sensor read every few ticks then works with the same gain, and the estimate follows the model between
 * readings.
 *
 * A reading that is not finite, or whose innovation is not, is refused, and so is any reading on an observer
 * that is not valid(). The estimate stays where `predict` left it, and `last_status()` says so. The last
 * innovation, `innovation()`, is the first signal to check on a filter: compare its variance with the
 * design's.
 *
 * @par NIS and gate
 * An observer of a Kalman design (design::kalman, or design::observer with a KalmanNoise) knows its innovation
 * covariance from the design, S = C·P·Cᵀ + H·R·Hᵀ, and holds the factor that whitens a reading with it, a
 * constant of the type on a Law. `nis()` reads each reading's normalized innovation squared νᵀ S⁻¹ ν, and
 * `log_likelihood()` its Gaussian log-likelihood. An InnovationGate after the reading,
 * `obs.update(y, {.max_nis = 6.63F})`, rejects a reading whose NIS passes it: `last_status()` is `rejected`,
 * and nothing else changes. A gain placed or given has no noise, so its observer has neither. An update
 * without a gate pays nothing for them: `nis()` and `log_likelihood()` whiten the last innovation when they
 * are read. A gain of your own, `set_gains(M)`, is refused on such an observer, since S follows the gain
 * through P: `set_gains(res)` installs a redesign with its S.
 *
 * A failed design, or a continuous model (Ts = 0), does not compile when constant-evaluated. At run time
 * `valid()` is false, the gain is zero, and the observer follows its model alone.
 *
 * @par Disturbance model
 * A design with a disturbance model has the disturbance's ND states last. `state_estimate()` reads the
 * model's states and `disturbance_estimate()` d. The observer stores the difference between the estimate and
 * an anchor, a steady state near which the plant runs, so that what it stores stays small however far the
 * plant is from zero. An MPC, or a target composed by hand, moves the anchor to its target (`anchor`), and
 * everything the observer reports is absolute. The filter inside an LQG holds no anchor: its law reads the
 * estimate as it is, about the operating point where its design took one. A DisturbanceLimits among the design's options bounds d: each update taken clamps it into the
 * box, which `disturbance_limits()` reads and `set_limits(opts...)` moves.
 *
 * @par Delays and measured disturbances
 * A design with an InputDelay holds the delayed inputs v(k−1) … v(k−N) among its states, after the plant's.
 * A design with a MeasuredDisturbance takes it as inputs after u: `predict` takes [u; d], with the d that the
 * plant receives over the period.
 *
 * @par Operating point
 * On a design about an operating point (a linearization as the plant, or an OperatingPoint option) the
 * observer takes and reports absolute values: readings, inputs, estimates, limits, and anchor. Inside it works
 * in deviations from the point, which keep their precision in float far from zero.
 * `set_operating_point(op)` moves the point and keeps the estimate, and an InitialEstimate's start, absolute.
 *
 * @par Start
 * The observer starts from the design's InitialEstimate x̂₀, else from 0, or the point on a design about
 * one, and `reset()` returns there. A dense observer and a `::Tunable` hold x̂₀ as a member, NX entries, so that
 * `set_gains(res)` installs a redesign's and `set_operating_point(op)` leaves it where it is, absolute, as the
 * estimate; on a `Law<kRes, T>` x̂₀ is a constant of the type. `reset(x0)` restarts it elsewhere.
 *
 * @par Constant model
 * `Law<kRes, T>` of a `constexpr` design is this observer with its model and gain as constants of the type,
 * and `Law<kRes, T>::Tunable` holds their nonzeros as members. An entry that is exactly zero in the design
 * has no code in either, such as those of a chain of integrators, a delay state, or a reading of one state.
 *
 * @par Algorithm
 * The observer runs the innovation gain M in the current form:
 * @f[
 *   \hat x \leftarrow A \hat x + B u, \qquad
 *   \hat x \leftarrow \hat x + M\,(y - C \hat x - D u) .
 * @f]
 * The error after an update evolves as @f$e[k|k] = (I - M C) A\, e[k-1|k-1]@f$, and the eigenvalues of that
 * matrix are the design's error poles, `ObserverResult::e`. The predictor gain is @f$L = A M@f$, and
 * @f$A - L C@f$ has the same eigenvalues.
 *
 * @tparam S     The observer's sizes (ObserverShape, its noise inputs left out): its states, the model's then the nd disturbance states, its inputs, a measured disturbance's after u, and its outputs.
 * @tparam T     Scalar type (default: float).
 * @tparam StoreKind Where the model and the gain are stored, less the shape and the scalar, which the observer gives it (`StoreKind::of<S, T>`): members by default, and HeldObserver<Parts> names what they hold beyond the model and the gain. `Law<kRes, T>` names the store that holds them as constants.
 *
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
 * @see "Optimal State Estimation" (Simon, 2006), §5.3 (steady-state Kalman filter)
 */
template<ObserverShape S, typename T = float, typename StoreKind = detail::HeldObserver<>>
class FixedGainObserver {
public:
    using Store = StoreKind::template of<S, T>; ///< Where the model and the gain are stored, on this shape and scalar

    static constexpr size_t NX = S.nx; ///< The observer's states: the model's, then the ND disturbance states
    static constexpr size_t NU = S.nu; ///< Inputs of the model, a measured disturbance's after u
    static constexpr size_t NY = S.ny; ///< Outputs of the model
    static constexpr size_t ND = S.nd; ///< Disturbance states among the NX, last

    static_assert(S == detail::fixed_gain_shape(S), "A FixedGainObserver reads no noise: leave nw and nv out of its shape.");
    static_assert(ND <= NX, "The disturbance states are among the observer's.");
    static constexpr size_t NXE = NX - ND; ///< The model's states before the disturbance: the plant's, then its delay states

    static constexpr bool kAnchored = ND > 0 && Store::anchored;  ///< The estimate is stored relative to an anchor, which anchor() moves: an MPC's filter and one alone, not an LQ law's
    static constexpr bool kDeviation = Store::point || kAnchored; ///< The stored state is a deviation: from the operating point, and from the anchor

    /**
     * @brief Names what step() and state() return: the estimate the observer holds, by const
     *        reference, or where it stores a deviation the absolute estimate, formed on the call.
     */
    using Estimate = damp::conditional_t<kDeviation, ColVec<NX, T>, const ColVec<NX, T>&>;

    static constexpr size_t NXP = Store::plant.states; ///< The plant's states, of the plant the operating point is of (0 without a point)
    static constexpr size_t NUP = Store::plant.inputs; ///< The plant's inputs, before a measured disturbance's

private:
    template<ObserverShape, typename, typename>
    friend class FixedGainObserver;

    friend struct detail::Access; // a law reads the stored deviation, a target anchors on its move from the point, and set_limits takes the limits as the observer stores them

    /** @brief The input the plant holds, where D reads it. */
    using HeldInput = detail::maybe<Store::feedthrough, ColVec<NU, T>, detail::ObserverSlot::observer_input>;

    static constexpr bool kBoxed = (ND > 0) && Store::boxed;                   ///< d̂ is clamped into the observer's own box after each update taken
    static constexpr bool kBoxHeld = kBoxed && !Store::constant;               ///< The box is a member, which set_limits moves
    static constexpr bool kFitted = Store::fitted;                             ///< The whitener of a Kalman design's innovation covariance is held: nis() and a gate
    static constexpr bool kReadKept = kFitted || (ND > 0 && !Store::constant); ///< Whether a reading was taken is remembered: for log_likelihood(), and for refit()
    static constexpr bool kStartHeld = !Store::constant;                       ///< x̂₀ is a member, on every store but a Law's constants
    static constexpr bool kStartMoves = kStartHeld && Store::point;            ///< The point moves under x̂₀: an InitialEstimate's stays absolute, and the point itself is the start without one

    using Box = detail::maybe<kBoxed, typename Store::template DisturbanceBox<ND, T>, detail::ObserverSlot::observer_box>; ///< The box on d̂, where one is held: a member, or a constant of the type

    /** @brief The box on d̂ less the anchor's d, which each update clamps the stored deviation into. */
    using BoxAbout = detail::maybe<kBoxed, Bounds<ND, T>, detail::ObserverSlot::observer_box_about>;

    /** @brief W: a member, or constants of the type. */
    using Whitener = detail::maybe<kFitted, typename Store::Whitener, detail::ObserverSlot::observer_whitener>;

    /** @brief The threshold of the design's gate: a member, or a constant of the type. */
    using GateLevel = detail::maybe<Store::gated, typename Store::GateLevel, detail::ObserverSlot::observer_gate>;

    /** @brief Whether a reading was taken or rejected since the observer was built or reset. */
    using Weighed = detail::maybe<kReadKept, bool, detail::ObserverSlot::observer_reading>;

    /** @brief x̂₀ as stored, where a member. */
    using Start = detail::maybe<kStartHeld, ColVec<NX, T>, detail::ObserverSlot::observer_start>;

    /** @brief Whether x̂₀ is an InitialEstimate's, where the point moves. */
    using StartAbsolute = detail::maybe<kStartMoves, bool, detail::ObserverSlot::observer_start_absolute>;

    /** @brief The operating point as the store holds it: members, or constants of the type whose zeros are no code. */
    using HeldPoint = detail::HeldFilterPoint<Store, NXE, NU, NY, T>;

    using Point = detail::maybe<Store::point, HeldPoint, detail::ObserverSlot::observer_point>; ///< The operating point, where the design took one

    struct Anchor {
        ColVec<NXE, T> x{};     ///< x_a: the steady-state target the estimate is relative to
        ColVec<NU, T>  u{};     ///< u_a: its input
        ColVec<ND, T>  d{};     ///< d_a: the disturbance it holds under
        ColVec<NXE, T> drift{}; ///< A x* + B u* − x*: the reference point's motion over a period (zero at a setpoint)
    };
    struct NoAnchor {};

    /** @brief The anchor a = [x_a; d_a], read in place by a masked product in its two pieces: no buffer to build. */
    struct AnchorPoint {
        const Anchor* anchor{}; ///< The anchor

        /** @brief Entry @p C of a. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            if constexpr (C < NXE) {
                return anchor->x(C);
            } else {
                return anchor->d(C - NXE);
            }
        }
    };

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store::Model sys_{};                   ///< The observer's model, [x; d]
    [[no_unique_address]] Store::Gain  M_{};                     ///< The innovation gain (zero when !valid_)
    ColVec<NX, T>                      x_{};                     ///< Estimate as stored: a deviation from the operating point about one, and from the anchor where it holds one
    ColVec<NY, T>                      innov_{};                 ///< The innovation y − C x̂ − D u of the last reading taken or rejected
    [[no_unique_address]] HeldInput    u_prev_{initial_input()}; ///< The input the plant holds, for the feedthrough: none where the design's D is 0

    /** @brief The anchor of the deviations (kAnchored). */
    [[no_unique_address]] damp::conditional_t<kAnchored, Anchor, NoAnchor> anchor_{};

    [[no_unique_address]] Point   point_{};                       ///< The operating point the deviations are about (a design that took one)
    UpdateStatus                  last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    [[no_unique_address]] Weighed weighed_{};                     ///< innov_ is a reading's (kReadKept)

    /** @brief Built from a successful discrete design or model; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::checked> valid_{Store::constant};

    [[no_unique_address]] Box           box_{};            ///< The box on d̂ (a dense observer with disturbance states, or a `constexpr` design's ::Tunable whose DisturbanceLimits bounds d̂)
    [[no_unique_address]] BoxAbout      box_about_{};      ///< The box on d̂ less the anchor's d, which each update clamps into (where a box is held, a `constexpr` design's Law too)
    [[no_unique_address]] Whitener      W_{};              ///< W, lower triangular, ‖W ν‖² the NIS (an observer of a Kalman design)
    [[no_unique_address]] GateLevel     gate_{};           ///< The largest NIS a reading may have (an observer whose design took an InnovationGate)
    [[no_unique_address]] Start         x0_{};             ///< x̂₀ as stored, which reset() returns to (a dense observer of a design with an InitialEstimate)
    [[no_unique_address]] StartAbsolute start_absolute_{}; ///< x̂₀ is an InitialEstimate's, which set_operating_point leaves where it is (where the point moves)

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an observer with no design, which is not `valid()` until it is assigned one; a `Law<kRes, T>` is valid. */
    constexpr FixedGainObserver() = default;

    /**
     * @brief Constructs the observer from its design, in any scalar, at the design's start.
     *
     * The estimate starts from the design's InitialEstimate, else 0, or the point on a design about one, and
     * reset() returns there. A design with a disturbance
     * model gives an observer of its ND disturbance states, or, on an observer whose shape leaves nd out,
     * states like any other. A failed design does not compile when constant-evaluated, and the error names its
     * status. At run time `valid()` is false and the gain is 0.
     *
     * @param result The design, from `design::kalman` or `design::observer`.
     */
    template<ObserverShape SR, typename U, typename Spec, detail::FilterParts Init>
        requires(SR.nx == NX && SR.nu == NU && SR.ny == NY)
    constexpr FixedGainObserver(const design::ObserverResult<SR, U, Spec, Init>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(usable(result.success, result.status, result.sys.Ts)) {
        static_assert(ND == 0 || SR.nd == ND, "The anchor's disturbance states are the design's.");
        if constexpr (kStartHeld) {
            x0_ = damp::as<T>(detail::start_estimate_of(result));
        }
        if constexpr (kStartMoves) {
            start_absolute_ = has(Init, detail::FilterParts::estimate);
        }
        x_ = start_estimate(); // the anchor is 0
        static_assert(
            detail::same_point(SR, S),
            "This observer runs about a point exactly when its design took one, of the same plant: let it deduce, FixedGainObserver obs{res}, or name Law<kRes, T>."
        );
        static_assert(
            !kFitted || design::ObserverResult<SR, U, Spec>::kKalman,
            "An observer that reports the NIS runs a Kalman design, whose noise gives the innovation's covariance: let it deduce, FixedGainObserver obs{res}."
        );
        take(result.sys, result.M);
        if constexpr (Store::point && !Store::constant) {
            point_ = HeldPoint(damp::as<T>(result.operating_point));
            u_prev_ = start_input(); // the input held before any predict: the point's
        }
        if constexpr (kBoxHeld && SR.nd == ND) {
            const auto box = damp::as<T>(result.limits.disturbance);
            if (box.valid()) {
                box_.set(box); // a design's box is one; a result filled by hand keeps the unbounded one
            }
        }
        shift_box();
        if constexpr (kFitted && !Store::constant) {
            const auto W = whitener_of(result); // a successful design has one in its scalar (design::kalman refuses an S that does not factor); in T it may overflow
            valid_ = valid_ && detail::design_runs(W.has_value(), design::DesignStatus::invalid_parameter);
            if (W) {
                W_ = *W;
            }
        }
        take_gate(result);
    }

    /**
     * @brief Constructs the observer from a discrete model and an innovation gain of your own.
     *
     * A continuous model (Ts = 0) does not compile when constant-evaluated. At run time `valid()` is false and
     * the gain is 0. The constructor does not check that the gain is stabilizing: `design::observer` with an
     * ObserverGain does.
     *
     * @param model The discrete model.
     * @param M     The innovation gain, x̂ ← x̂ + M·(y − C·x̂ − D·u), which is MATLAB®'s Mx. The predictor gain is A·M.
     * @param opts  An InitialEstimate, the estimate the observer starts from and reset() returns to, one entry per state (left out, 0): on an
     *              observer with neither an operating point nor disturbance states. One with an entry that is not finite is refused as a continuous model is.
     */
    template<size_t NW, size_t NV, typename... Opts>
        requires(!Store::constant && (sizeof...(Opts) == 0 || (!Store::point && ND == 0)))
    constexpr FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>& model, const Matrix<NX, NY, T>& M, const Opts&... opts)
        : valid_(usable(true, design::DesignStatus::ok, model.Ts)) {
        if constexpr (detail::check_filter_options<detail::fixed_gain_observer_options, NX, Opts...>()) {
            if constexpr (sizeof...(Opts) > 0) {
                x0_ = detail::initial_estimate<NX, T>(opts...);
                x_ = detail::initial_estimate<NX, T>(opts...);
                valid_ = valid_ && detail::start_finite(x_);
            }
            take(model, M);
        }
    }

    /** @brief Constructs the same observer, with its state, in another scalar, or from a Law<kRes, T> onto members. */
    template<typename U, typename Other>
        requires(damp::is_same_v<StoreKind, detail::HeldObserver<Store::parts>> && (!kFitted || FixedGainObserver<S, U, Other>::Store::fitted)
                 && FixedGainObserver<S, U, Other>::kAnchored == kAnchored)
    constexpr FixedGainObserver(const FixedGainObserver<S, U, Other>& other) // NOLINT(google-explicit-constructor): a scalar conversion
        : sys_(damp::as<T>(other.model())),
          M_(damp::as<T>(other.gains())),
          x_(damp::as<T>(other.x_)),
          innov_(damp::as<T>(other.innov_)),
          u_prev_(damp::as<T>(other.held_input())),
          last_status_(other.last_status_),
          valid_(other.valid_) {
        if constexpr (FixedGainObserver<S, U, Other>::Store::point) {
            point_ = HeldPoint(damp::as<T>(other.point_.on_model()));
        }
        if constexpr (kStartHeld) {
            x0_ = damp::as<T>(other.start_estimate());
        }
        if constexpr (kStartMoves) {
            start_absolute_ = other.start_is_absolute();
        }
        if constexpr (kAnchored) {
            anchor_.x = damp::as<T>(other.anchor_.x);
            anchor_.u = damp::as<T>(other.anchor_.u);
            anchor_.d = damp::as<T>(other.anchor_.d);
            anchor_.drift = damp::as<T>(other.anchor_.drift);
        }
        if constexpr (kBoxHeld) {
            box_.set(damp::as<T>(other.held_box()));
        }
        shift_box();
        if constexpr (kFitted) {
            W_ = damp::as<T>(detail::dense_of(other.W_));
        }
        if constexpr (Store::gated && FixedGainObserver<S, U, Other>::Store::gated) {
            gate_.set(static_cast<T>(other.gate_.value()));
        }
        if constexpr (kReadKept) {
            weighed_ = other.has_read();
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Propagates the estimate over one period with the input the plant receives over it.
     *
     * The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is
     * refused until a reset. Check it first, with damp::isfinite, where it can be.
     *
     * @param u The input applied, with a measured disturbance after it.
     */
    constexpr void predict(const ColVec<NU, T>& u) {
        if constexpr (Store::feedthrough) {
            u_prev_ = u;
        }
        ColVec<NX, T> next = (sys_.A * x_) + (sys_.B * deviation(u));
        if constexpr (kAnchored) {
            detail::add_entries<0, NXE>(next, anchor_.drift); // the reference point's motion over the period, in the same pass
        }
        x_ = next;
    }

    /**
     * @brief Corrects the estimate with a reading, whose feedthrough takes the input of the last predict.
     *
     * A reading that is not finite, or any reading on an observer that is not valid(), is refused: the estimate
     * and the innovation stay as they were, and `last_status()` says so. A law's filter whose design took an
     * InnovationGate rejects a reading past it, as `update(y, gate)` does.
     *
     * @param y The reading.
     */
    constexpr void update(const ColVec<NY, T>& y) { correct(y, held_input(), own_gate()); }

    /**
     * @brief Corrects the estimate with a reading, unless its NIS passes the gate's threshold.
     *
     * A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS that
     * failed. A gate whose threshold is not finite and positive refuses the reading. Only an observer of a Kalman
     * design takes a gate, as only its noise gives the innovation's covariance.
     *
     * @param y    The reading.
     * @param gate The largest NIS taken, a χ² quantile for NY entries: `{.max_nis = 9.21F}` for two.
     */
    constexpr void update(const ColVec<NY, T>& y, const design::InnovationGate<T>& gate)
        requires(kFitted)
    {
        correct(y, held_input(), gate);
    }

    /**
     * @brief Corrects the estimate with a reading, whose feedthrough takes the input you give.
     *
     * An input that is not finite is refused as a reading that is not finite is.
     *
     * @param y The reading.
     * @param u The input the plant holds when the reading is taken.
     */
    constexpr void update(const ColVec<NY, T>& y, const ColVec<NU, T>& u) { correct(y, u, own_gate()); }

    /**
     * @brief Corrects the estimate with a reading, whose feedthrough takes the input you give, unless its NIS
     *        passes the gate's threshold.
     *
     * @param y    The reading.
     * @param u    The input the plant holds when the reading is taken.
     * @param gate The largest NIS taken, a χ² quantile for NY entries.
     */
    constexpr void update(const ColVec<NY, T>& y, const ColVec<NU, T>& u, const design::InnovationGate<T>& gate)
        requires(kFitted)
    {
        correct(y, u, gate);
    }

    /**
     * @brief Runs one tick, given the reading first and then the last input: predicts with the input, then corrects with the reading.
     *
     * With one input and one output, the two swapped compile too, so mind the order.
     *
     * @param y The reading taken now.
     * @param u The input applied over the period before it.
     * @return The estimate, as `state()` gives it.
     */
    constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u) {
        predict(u);
        update(y, u);
        return state();
    }

    /**
     * @brief Runs one tick with the reading behind a gate: predicts with the last input, then corrects with the
     *        reading unless its NIS passes the gate's threshold.
     *
     * When the gate rejects the reading the prediction stands, and `last_status()` is `rejected`. Only an observer of a
     * Kalman design takes a gate.
     *
     * @param y    The reading taken now.
     * @param u    The input applied over the period before it.
     * @param gate The largest NIS taken, a χ² quantile for NY degrees of freedom, as `update(y, gate)` takes it.
     * @return The estimate, as `state()` gives it.
     */
    constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u, const design::InnovationGate<T>& gate)
        requires(kFitted)
    {
        predict(u);
        update(y, u, gate);
        return state();
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits the disturbance estimate is clamped into after each update: the design's DisturbanceLimits, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const
        requires(ND > 0)
    {
        return detail::limit_option<design::DisturbanceLimits<ND, T>>(limits());
    }

    /**
     * @brief Changes the limits the disturbance estimate is clamped into, from the next update taken on.
     *
     * It takes a `DisturbanceLimits`, one entry per disturbance state at each end given; an end left out is
     * unbounded. To move one end, change it on what `disturbance_limits()` returns, and pass it back.
     * An observer without disturbance states has no such limits, and a `constexpr` design's ::Tunable holds
     * none where the design gave no DisturbanceLimits: this does not compile on either. Nor does it on the
     * design's Law, whose box is a constant of the type, or on a law's `estimator`, whose limits are the law's.
     *
     * @return True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf, or a lower
     *         end above its upper one.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(!Store::constant && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::observer_limit_kinds>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /**
     * @brief Returns the estimate of the observer's states, the ND disturbance states last, in absolute units.
     *
     * With an operating point or a disturbance model it is formed on the call and returned by value.
     * Otherwise it is returned by reference.
     *
     * @note Compare with MATLAB®'s mpcstate, whose Plant states are in engineering units with the model's Nominal offsets added, and with MHE::state().
     */
    [[nodiscard]] constexpr Estimate state() const {
        if constexpr (ND > 0 && kDeviation) {
            return detail::stacked(state_estimate(), ColVec<ND, T>(disturbance_estimate()));
        } else if constexpr (Store::point) {
            return state_estimate();
        } else {
            return x_;
        }
    }

    /** @brief Returns the estimate of the model's states, without the ND disturbance states, in absolute units. */
    constexpr ColVec<NXE, T> state_estimate() const {
        ColVec<NXE, T> xe = mat::segment<NXE>(x_, 0);
        if constexpr (kAnchored) {
            xe += anchor_.x;
        }
        if constexpr (Store::point) {
            xe = detail::plus_column(xe, point_.x);
        }
        return xe;
    }

    /**
     * @brief Returns the estimate of the disturbance: a number where the model has one, else a ColVec, with no entries when ND = 0.
     *
     * With an `InputDisturbance` it is in the units of u and adds to u.
     */
    [[nodiscard]] constexpr detail::reported_t<ND, T> disturbance_estimate() const {
        ColVec<ND, T> d{};
        if constexpr (ND > 0) {
            d = mat::segment<ND>(x_, NXE);
            if constexpr (kAnchored) {
                d += anchor_.d;
            }
        }
        if constexpr (ND == 1) {
            return d[0];
        } else {
            return d;
        }
    }

    /** @brief Returns the observer's discrete model, dense. */
    [[nodiscard]] constexpr StateSpace<NX, NU, NY, T> model() const {
        if constexpr (Store::constant) {
            return Store::model;
        } else if constexpr (damp::is_same_v<typename Store::Model, StateSpace<NX, NU, NY, T>>) {
            return sys_;
        } else {
            return sys_.dense();
        }
    }

    /** @brief Returns the model's sample time [s], the period of a `predict`. */
    [[nodiscard]] constexpr T sample_time() const {
        if constexpr (Store::constant) {
            return Store::model.Ts;
        } else {
            return sys_.Ts;
        }
    }

    /**
     * @brief Returns the innovation y − C·x̂ − D·u of the last reading taken or rejected.
     *
     * It is 0 before the first. A reading its gate rejects leaves its own here, the one that failed, and a
     * refused reading leaves it as it was.
     */
    [[nodiscard]] constexpr const ColVec<NY, T>& innovation() const { return innov_; }

    /**
     * @brief Returns the normalized innovation squared of the last reading taken or rejected, νᵀ S⁻¹ ν with
     *        S = C P Cᵀ + H R Hᵀ the design's innovation covariance (0 before any reading).
     *
     * For a model and a noise that fit the plant it is χ² with NY degrees of freedom: its mean over many readings
     * is NY. Only an observer of a Kalman design has one. It is formed on the call, from the whitener and
     * `innovation()`, so an update without a gate forms none of it.
     */
    [[nodiscard]] constexpr T nis() const
        requires(kFitted)
    {
        return nis_of(innov_); // 0 before any reading, as the innovation is
    }

    /** @brief Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π) (0 before any reading), formed on the call. */
    [[nodiscard]] constexpr T log_likelihood() const
        requires(kFitted)
    {
        if (!weighed_) {
            return T{0};
        }
        const auto& W = detail::dense_of(W_);
        T           inv_spread{1}; // 1/√det S, the product of W's diagonal
        for (size_t i = 0; i < NY; ++i) {
            inv_spread *= W(i, i);
        }
        return detail::InnovationFit<T>{.nis = nis(), .inv_spread = inv_spread, .entries = static_cast<T>(NY)}.log_likelihood();
    }

    /** @brief Returns whether the last update took its reading (`ok`) or refused it (`refused`), with the estimate left as the last predict gave it. */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Returns true when the observer was built from a successful design, or from a discrete model and a gain. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Overwrites the estimate, as `state()` reports it, with the innovation, the last input, and the
     *        anchor kept.
     *
     * Use it after a tick to clamp the estimate to a physical range or to wrap an angle. To restart the
     * observer, use `reset(x0)`.
     *
     * @param x The estimate, as `state()` reports it.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool set_state(const ColVec<NX, T>& x) {
        const ColVec<NX, T> held = stored(x);
        if (!detail::entries_finite(held)) {
            return false;
        }
        x_ = held;
        return true;
    }

    /**
     * @brief Overwrites entry `i` of the estimate, as `state()` reports it.
     *
     * @param i The entry's index.
     * @param x Its value.
     * @return True when it is in force. False, with nothing changed, for a value that is not finite and for an
     *         index past the state.
     */
    [[nodiscard]] constexpr bool set_state(size_t i, T x) {
        if (i >= NX) {
            return false;
        }
        const T held = x - offset_of(i);
        if (!damp::isfinite(held)) {
            return false;
        }
        x_[i] = held;
        return true;
    }

    /**
     * @brief Returns the observer to its start, with the model, the gain, and the anchor kept.
     *
     * The estimate returns to the design's InitialEstimate, else to 0, or the operating point, and d̂ to its
     * x̂₀ entries, else 0, as `reset(x0)` places them. The last input (0, or the point's u), the innovation,
     * the last status, and the last NIS are forgotten.
     */
    constexpr void reset() {
        if constexpr (kAnchored) {
            x_ = ColVec<NX, T>(start_estimate() - detail::stacked(anchor_.x, anchor_.d));
        } else {
            x_ = start_estimate();
        }
        forget();
    }

    /**
     * @brief Restarts the observer from an estimate, with the model, the gain, the anchor, and the start kept.
     *
     * The last input, the innovation and the last status are forgotten. A later reset() returns to the
     * design's start, not to this one.
     *
     * @param x0 The estimate of the model's states, as `state_estimate()` reports it.
     * @param d0 The estimate of the disturbance, as `disturbance_estimate()` reports it (default: 0).
     * @return True when the observer restarted. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NXE, T>& x0, const ColVec<ND, T>& d0 = {}) {
        if (!set_state(detail::stacked(x0, d0))) {
            return false;
        }
        forget();
        return true;
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the innovation gain M in force (MATLAB®'s Mx), dense. The predictor gain is A·M. */
    constexpr Matrix<NX, NY, T> gains() const { return detail::dense_of(M_); }

    /**
     * @brief Replaces the innovation gain, such as one for another noise or other poles on the same model.
     *
     * The estimate stays. `Law<kRes, T>` has no `set_gains`, since its gain is a constant of the type. An
     * observer that reports the NIS refuses every gain: the innovation covariance S = C P Cᵀ + H R Hᵀ it whitens
     * readings with depends on the gain through P, so a gain of its own would leave nis() and a gate reading the
     * old design's S. Install a redesign with `set_gains(res)`, which brings its S.
     *
     * @param M The innovation gain.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite, on an
     *         observer of a Kalman design (one that reports the NIS), and, on a `constexpr` design's `::Tunable`,
     *         for a nonzero where the design's gain is exactly 0 (such as the row of a delay state).
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const Matrix<NX, NY, T>& M)
        requires(!Store::constant)
    {
        if (kFitted || !detail::store_admits<typename Store::Gain>(M)) {
            return false; // a Kalman design's S follows its gain: set_gains(res)
        }
        M_ = typename Store::Gain(M);
        return true;
    }

    /**
     * @brief Installs another design of the same sizes, in any scalar, with its model and its gain.
     *
     * Use it for a plant identified again or a noise tuned again at run time. The estimate, the anchor, and the
     * last input stay, and so does the box on the disturbance estimate: `set_limits` moves it. An observer that
     * was not valid() starts on the design, as the constructor does, its box included.
     *
     * On an observer that reports the NIS, the design is of the Kalman kind, and its noise and covariance give
     * the NIS from then on.
     *
     * @param result The design, from `design::kalman` or `design::observer`.
     * @return True when it is in force. False, with nothing changed, for a failed design, one for another
     *         `sample_time()` than a running observer's, an entry that is not finite, and, on a `constexpr`
     *         design's `::Tunable`, for a nonzero where its design has an exact 0.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename R>
        requires(!Store::constant && detail::observer_result_for<R, S> && (!kFitted || R::kKalman))
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        if (!result.success || !damp::finite_positive(result.sys.Ts)) {
            return false;
        }
        const StateSpace<NX, NU, NY, T> model = plant_of(result.sys);
        const Matrix<NX, NY, T>         gain = damp::as<T>(result.M);
        if (!model_admits(model) || !detail::store_admits<typename Store::Gain>(gain)) {
            return false;
        }
        const auto W = whitener_of(result); // formed, not installed: take_point may still refuse
        if (!W) {
            return false;
        }
        if constexpr (Store::point) {
            if (!detail::point_finite(damp::as<T>(result.operating_point))) {
                return false; // the last check of the design: nothing is installed before it
            }
        }
        if (const detail::Redesign redesign = detail::redesign_on(*this, result); redesign != detail::Redesign::retunes) {
            return redesign == detail::Redesign::started;
        }
        if constexpr (Store::point) {
            static_cast<void>(take_point(damp::as<T>(result.operating_point))); // the design's, on its model: the same plant's (observer_result_for), and finite
        }
        if constexpr (kFitted) {
            W_ = *W;
        }
        take_gate(result);
        if constexpr (kStartHeld) {
            x0_ = damp::as<T>(detail::start_estimate_of(result)); // the redesign's x̂₀, which reset() returns to
        }
        if constexpr (kStartMoves) {
            start_absolute_ = has(R::kStart, detail::FilterParts::estimate);
        }
        carry_anchor(model);
        sys_ = model_store(model);
        M_ = typename Store::Gain(gain);
        return true;
    }

    // ---- operating point ----------------------------------------------------------------

    /**
     * @brief Returns the operating point the observer runs about: the plant's states, inputs, and outputs there.
     *
     * It is the point the design took, or the last `set_operating_point`. It has the plant's sizes, without
     * the delay states and the measured disturbance that the observer's model adds.
     */
    [[nodiscard]] constexpr design::OperatingPoint<NXP, NUP, NY, T> operating_point() const
        requires Store::point
    {
        return detail::plant_point<NXP, NUP>(point_.on_model());
    }

    /**
     * @brief Moves the operating point of the observer's model, with the estimate kept.
     *
     * The readings and the inputs from then on are about the new point. It is the plant's point, as
     * `design::linearize` and `design::trim` hold it: the observer places it on its own model, u in each input
     * delay state, y in each late reading's, and 0 for a measured disturbance. `.x` or `.u` left out is 0. The
     * observer reads `.y`, so a point without it does not compile, and neither does a `.x` or a `.u` of another
     * size than the plant's.
     *
     * With a disturbance model the anchor keeps its difference from the point, and so moves with it until the
     * next `anchor`.
     *
     * The function is absent on a design without a point, and on `Law<kRes, T>`, whose point is a constant of
     * the type.
     *
     * @param op The new point, in any scalar.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(Store::point && !Store::constant)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        if constexpr (!detail::plant_point_fits<design::OperatingPoint<GX, GU, GY, U>, Store::plant, NY>()) {
            return false; // refused at compile time above
        } else {
            return take_point(detail::filter_point<NXE, NU>(damp::as<T>(op), Store::plant));
        }
    }

    /**
     * @brief Moves the anchor that the observer stores its estimate relative to, with the estimate kept.
     *
     * A law with a disturbance model calls this with its steady-state target. The anchor's disturbance
     * becomes the current estimate of d. With a planned trajectory the target is taken about a reference
     * point, whose own motion over the period goes into the next `predict`, so it need not be a trajectory of
     * the model.
     *
     * @param x_t   State of the anchor, the target's, absolute about an operating point.
     * @param u_t   Input of the anchor, the target's, absolute about an operating point.
     * @param x_ref State of the reference point, a difference from the target (default: 0, a setpoint).
     * @param u_ref Input of the reference point, a difference from the target (default: 0).
     */
    constexpr void anchor(
        const ColVec<NXE, T>& x_t,
        const ColVec<NU, T>&  u_t,
        const ColVec<NXE, T>& x_ref = ColVec<NXE, T>{},
        const ColVec<NU, T>&  u_ref = ColVec<NU, T>{}
    )
        requires kAnchored
    {
        // A state and an input given absolute carry the point's rounding: in float at x_op = 4096 the anchor is
        // held to 2.4e-4, and a law's gain multiplies the deviation from it. A target about the same point hands
        // its move from the point over as it is (SteadyStateTarget::anchor, through anchor_from_point), which
        // rounds nothing.
        if constexpr (Store::point) {
            move_anchor(detail::formed(detail::minus_column(x_t, point_.x))); // the deviation by the anchor's change, in one pass
            anchor_.u = detail::formed(detail::minus_column(u_t, point_.u));
        } else {
            move_anchor(x_t); // the deviation by the anchor's change, in one pass
            anchor_.u = u_t;
        }
        anchor_.drift = ColVec<NXE, T>((detail::leading_times<NXE, NXE>(sys_.A, x_ref) + detail::leading_times<NXE, NU>(sys_.B, u_ref)) - x_ref);
    }

    /** @brief Returns the anchor's state, absolute about an operating point (with a disturbance model). */
    [[nodiscard]] constexpr decltype(auto) anchor_state() const
        requires kAnchored
    {
        if constexpr (Store::point) {
            return detail::plus_column(anchor_.x, point_.x);
        } else {
            return (anchor_.x);
        }
    }

    /** @brief Returns the anchor's input, absolute about an operating point (with a disturbance model). */
    [[nodiscard]] constexpr decltype(auto) anchor_input() const
        requires kAnchored
    {
        if constexpr (Store::point) {
            return detail::plus_column(anchor_.u, point_.u);
        } else {
            return (anchor_.u);
        }
    }

    /** @brief Returns the anchor's disturbance (with a disturbance model). */
    [[nodiscard]] constexpr const ColVec<ND, T>& anchor_disturbance() const
        requires kAnchored
    {
        return anchor_.d;
    }

private:
    // ---- installing a design ------------------------------------------------------------

    /** @brief A model without its noise inputs, in the observer's scalar. */
    template<typename U, size_t NW, size_t NV>
    [[nodiscard]] static constexpr StateSpace<NX, NU, NY, T> plant_of(const StateSpace<NX, NU, NY, U, NW, NV>& s) {
        return {.A = damp::as<T>(s.A), .B = damp::as<T>(s.B), .C = damp::as<T>(s.C), .D = damp::as<T>(s.D), .Ts = static_cast<T>(s.Ts)};
    }

    /** @brief Whether a gain runs: a successful design on a discrete model. Otherwise it does not compile when constant-evaluated (the error names the status). */
    template<typename U>
    [[nodiscard]] static constexpr bool usable(bool success, design::DesignStatus status, U Ts) {
        const bool ok = success && damp::finite_positive(Ts);
        if (!ok && damp::is_constant_evaluated()) {
            // constant-evaluated (constinit / constexpr): a failed or continuous design does not compile
            detail::refuse_failed_design(success ? design::DesignStatus::invalid_sample_time : status);
        }
        return ok;
    }

    /** @brief Whether every entry of @p model has a place in the model's store: finite, and on a masked store zero off its masks. */
    [[nodiscard]] static constexpr bool model_admits(const StateSpace<NX, NU, NY, T>& model) {
        using M = Store::Model;
        return detail::store_admits<damp::remove_cvref_t<decltype(damp::declval<M&>().A)>>(model.A)
            && detail::store_admits<damp::remove_cvref_t<decltype(damp::declval<M&>().B)>>(model.B)
            && detail::store_admits<damp::remove_cvref_t<decltype(damp::declval<M&>().C)>>(model.C)
            && detail::store_admits<damp::remove_cvref_t<decltype(damp::declval<M&>().D)>>(model.D);
    }

    /** @brief @p model in the model's store: itself, or its nonzeros on a masked store (which model_admits checks it fits). */
    [[nodiscard]] static constexpr Store::Model model_store(const StateSpace<NX, NU, NY, T>& model)
        requires(!Store::constant)
    {
        if constexpr (damp::is_same_v<typename Store::Model, StateSpace<NX, NU, NY, T>>) {
            return model;
        } else {
            return typename Store::Model(model);
        }
    }

    /**
     * @brief A design's model and gain into the stores (nothing on a constant store, whose are the
     *        type's): on dense members the model always and the gain when the design runs; on a
     *        masked store both only when they fit its masks. An entry that is not finite, or one off
     *        the masks, leaves the observer invalid and does not compile when constant-evaluated
     */
    template<typename U, size_t NW, size_t NV>
    constexpr void take(const StateSpace<NX, NU, NY, U, NW, NV>& sys, const Matrix<NX, NY, U>& M) {
        if constexpr (!Store::constant) {
            const StateSpace<NX, NU, NY, T> model = plant_of(sys);
            const Matrix<NX, NY, T>         gain = damp::as<T>(M);
            const bool                      fits = model_admits(model) && detail::store_admits<typename Store::Gain>(gain);
            valid_ = valid_ && detail::design_runs(fits, design::DesignStatus::invalid_parameter); // a matrix not finite in T, or one the Law's store has no place for
            if constexpr (detail::is_pattern_matrix<typename Store::Gain>) {
                if (fits) {
                    sys_ = model_store(model);
                }
            } else {
                sys_ = model_store(model); // moved in: a copy assignment's self-test compares addresses, which g++ cannot evaluate on a `constinit` observer under construction
            }
            if (valid_) {
                M_ = typename Store::Gain(gain);
            }
        } else {
            static_cast<void>(sys);
            static_cast<void>(M);
        }
    }

    /**
     * @brief Whether the stores have a place for a scheduled blend (Scheduled, through detail::Access):
     *        @p model and @p M finite and on a masked store's pattern, and where the observer reports
     *        the NIS, the whitener @p W too (an observer that reports none takes an empty one)
     */
    template<size_t NW>
    [[nodiscard]] constexpr bool schedule_admits(const StateSpace<NX, NU, NY, T>& model, const Matrix<NX, NY, T>& M, const Matrix<NW, NW, T>& W) const
        requires(!Store::constant)
    {
        bool fits = model_admits(model) && detail::store_admits<typename Store::Gain>(M);
        if constexpr (kFitted) {
            static_assert(NW == NY, "A scheduled filter that reports the NIS blends its whitener too.");
            fits = fits && detail::store_admits<typename Store::Whitener>(W);
        } else {
            static_cast<void>(W);
        }
        return fits;
    }

    /**
     * @brief Installs a scheduled blend, all or none: the model, the gain, and where the observer
     *        reports the NIS, the whitener. The estimate, the anchor, the point, and the start stay:
     *        only the next prediction and correction change. False, nothing changed, where
     *        schedule_admits is false
     */
    template<size_t NW>
    [[nodiscard]] constexpr bool take_schedule(const StateSpace<NX, NU, NY, T>& model, const Matrix<NX, NY, T>& M, const Matrix<NW, NW, T>& W)
        requires(!Store::constant)
    {
        if (!schedule_admits(model, M, W)) {
            return false;
        }
        if constexpr (kFitted) {
            W_ = Whitener(W);
        }
        carry_anchor(model);
        sys_ = model_store(model);
        M_ = typename Store::Gain(M);
        return true;
    }

    /**
     * @brief Moves the estimate, ahead of a table's switch to the model @p next about the plant's point
     *        @p at (Scheduled, through detail::Access), so that the next model predicts what this one does
     *        under the input @p u it holds: the same motion x̂⁺ − x̂, and the same readings ŷ
     *
     * d̂ is what the model in force leaves out of the plant, so it fits that model alone. Kept across a
     * switch, it moves a loop at rest: a lag of gain 1 at y = 1 under u = 0.526 reads d̂ = 0.474, and a
     * model of gain 3 holds y there under the same u with d̂ = −0.193. The [x̂; d̂]′ of the next model
     * solves
     *
     * @f[
     *   \begin{bmatrix} A' - I & B_d' \\ C' & C_d' \end{bmatrix} \begin{bmatrix} \hat x \\ \hat d \end{bmatrix}' =
     *   \begin{bmatrix} \hat x^+ - \hat x - B' u \\ \hat y - D' u \end{bmatrix}
     * @f]
     *
     * whose matrix has full column rank on every design with a disturbance model, the condition under
     * which a filter estimates d at all (design's augment_detectable). Where a d̂′ alone gives the motion,
     * as at the input of a plant whose gain moves, x̂ stays. It moves too with a disturbance on a reading,
     * with one on a delayed input, whose delay states hold u + d, and where a state that is not read rests
     * elsewhere on the next model. With fewer disturbances than readings the equations outnumber the
     * unknowns, and where nothing meets them all this is their least squares, in the model's units.
     *
     * Each difference of the two models is formed first, so between equal ones the estimate keeps its bits.
     * An estimate that no reading has corrected (has_read) stays too: it is the start the application gave,
     * nothing this model has read, and at start-up the first switch comes before the first reading.
     *
     * @param next     The next model.
     * @param u        The input the next predict holds, a measured disturbance after it.
     * @param inverse  The pseudoinverse of that matrix (schedule_tables.hpp's motion_inverse), of the next model.
     * @param at       The next model's point, the plant's (about one).
     *
     * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
     */
    constexpr void refit(
        const StateSpace<NX, NU, NY, T>&               next,
        const ColVec<NU, T>&                           u,
        const Matrix<NX, NXE + NY, T>&                 inverse,
        const design::OperatingPoint<NXP, NUP, NY, T>& at = {}
    )
        requires(ND > 0 && !Store::constant)
    {
        if (!has_read()) {
            return;
        }
        const StateSpace<NX, NU, NY, T> now = model();
        ColVec<NX, T>                   z = x_; // [x̂; d̂], and u after it, as this model reads them: from its point
        ColVec<NU, T>                   v = u;
        if constexpr (kAnchored) {
            z += detail::stacked(anchor_.x, anchor_.d);
        }
        if constexpr (Store::point) {
            v = detail::formed(detail::minus_column(u, point_.u));
        }
        ColVec<NXE, T> motion = detail::leading<NXE>(ColVec<NX, T>(((now.A - next.A) * z) + ((now.B - next.B) * v)));
        ColVec<NY, T>  reading = ((now.C - next.C) * z) + ((now.D - next.D) * v);
        if constexpr (Store::point) { // and how far the next model's point is from this one's
            const auto           to = detail::filter_point<NXE, NU>(at, Store::plant);
            const auto           from = point_.on_model();
            const ColVec<NXE, T> dx = detail::formed(ColVec<NXE, T>(to.x - from.x));
            const ColVec<NU, T>  du = detail::formed(ColVec<NU, T>(to.u - from.u));
            const ColVec<NX, T>  dz = detail::stacked(dx, ColVec<ND, T>{});
            motion += detail::leading<NXE>(ColVec<NX, T>((next.A * dz) + (next.B * du))) - dx;
            reading += detail::formed(ColVec<NY, T>(from.y - to.y)) + (next.C * dz) + (next.D * du);
        }
        x_ += inverse * detail::stacked(motion, reading);
    }

    /**
     * @brief Whether a reading was taken or rejected since the start or a reset; true on a store that does not
     *        remember it, which no switch moves. The estimate does not say so: at rest on a plant that is the
     *        model, d̂ and the innovation can both be exactly 0.
     */
    [[nodiscard]] constexpr bool has_read() const {
        if constexpr (kReadKept) {
            return weighed_;
        } else {
            return true;
        }
    }

    /**
     * @brief The anchor's motion over a period on the next model @p model, before it replaces this one.
     *
     * The deviation's prediction leaves out what the anchor's own terms add, A·[x_a; d_a] + B·u_a − x_a,
     * which is the drift held, 0 for a steady state of the model. A steady state of this model is not one
     * of the next, so the drift takes the difference of the two models at the anchor: without it the next
     * predict would move the estimate by that much. The same model adds an exact 0.
     */
    constexpr void carry_anchor(const StateSpace<NX, NU, NY, T>& next) {
        if constexpr (kAnchored) {
            const StateSpace<NX, NU, NY, T> now = model();
            const ColVec<NX, T>             a = detail::stacked(anchor_.x, anchor_.d);
            const Matrix<NX, NX, T>         dA = next.A - now.A;
            const Matrix<NX, NU, T>         dB = next.B - now.B;
            anchor_.drift += detail::leading<NXE>(ColVec<NX, T>((dA * a) + (dB * anchor_.u)));
        } else {
            static_cast<void>(next);
        }
    }

    /**
     * @brief The whitener of a Kalman design's innovation covariance (innovation_whitener) in W's
     *        store, formed in the design's scalar: empty where S does not factor, or W is not finite
     *        in T or has no place in a masked store. An observer that reports no NIS holds none: an
     *        empty one, always there.
     */
    template<typename R>
    [[nodiscard]] static constexpr damp::optional<Whitener> whitener_of(const R& result) {
        if constexpr (kFitted) {
            const auto W = detail::innovation_whitener(result.sys.C, result.P, result.sys.H, result.R);
            if (!W) {
                return damp::nullopt;
            }
            const Matrix<NY, NY, T> Wt = damp::as<T>(*W);
            if (!detail::store_admits<typename Store::Whitener>(Wt)) {
                return damp::nullopt; // not finite in T, or off a masked store's pattern
            }
            return Whitener(Wt);
        } else {
            static_cast<void>(result);
            return Whitener{};
        }
    }

    /**
     * @brief The input the plant holds before any predict: the operating point's u about one, so
     *        its deviation is 0 (none where D is 0 and none is held). A constant store's is a
     *        constant of the type, the held input's initializer.
     */
    [[nodiscard]] constexpr HeldInput start_input() const {
        if constexpr (Store::feedthrough && Store::point) {
            return detail::plus_column(ColVec<NU, T>{}, point_.u);
        } else {
            return HeldInput{};
        }
    }

    /** @brief start_input() of a constant store, where point_ is the type's and needs no object: the held input's initializer. */
    [[nodiscard]] static constexpr HeldInput initial_input() {
        if constexpr (Store::feedthrough && Store::point && Store::constant) {
            return detail::plus_column(ColVec<NU, T>{}, typename Store::PointU{});
        } else {
            return HeldInput{};
        }
    }

    /** @brief Whether the start is an InitialEstimate's, absolute, which set_operating_point leaves where it is; else the start is the point. */
    [[nodiscard]] constexpr bool start_is_absolute() const {
        if constexpr (kStartMoves) {
            return start_absolute_;
        } else if constexpr (Store::constant) {
            return Store::start_absolute;
        } else {
            return false;
        }
    }

    /** @brief The estimate the observer starts from and reset() returns to, as stored less the anchor: the design's x̂₀ less the point, else 0. */
    constexpr ColVec<NX, T> start_estimate() const {
        if constexpr (kStartHeld) {
            return x0_;
        } else {
            return Store::kX0;
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /** @brief ‖W ν‖², the NIS of the innovation @p nu: W a member, or constants of the type whose zeros are no code. */
    [[nodiscard]] constexpr T nis_of(const ColVec<NY, T>& nu) const {
        const ColVec<NY, T> whitened = W_ * nu;
        T                   nis{0};
        for (size_t i = 0; i < NY; ++i) {
            nis += whitened[i] * whitened[i];
        }
        return nis;
    }

    /** @brief Forgets the last input, the innovation, the last status, and with them the NIS, as every reset does. */
    constexpr void forget() {
        innov_ = ColVec<NY, T>{};
        u_prev_ = start_input();
        last_status_ = UpdateStatus::ok;
        if constexpr (kReadKept) {
            weighed_ = false;
        }
    }

    /**
     * @brief The box on d̂ in force, less the anchor's d (bounds_less), into the box each update clamps the
     *        stored deviation into: where the box or the anchor is set, never on the tick
     */
    constexpr void shift_box() {
        if constexpr (kBoxed && kAnchored) {
            box_about_ = detail::bounds_less(held_box(), anchor_.d);
        } else if constexpr (kBoxed) {
            box_about_ = held_box(); // stored as it is
        }
    }

    /** @brief The stored deviation of d̂ clamped into @p about, a box less the anchor's d: an estimate inside it is not touched. */
    constexpr void clamp_disturbance(const Bounds<ND, T>& about)
        requires(ND > 0)
    {
        mat::segment<ND>(x_, NXE) = about.saturate(ColVec<ND, T>(mat::segment<ND>(x_, NXE)));
    }

    /**
     * @brief The disturbance estimate clamped into @p lim, the box of the law that runs this filter (detail::Access),
     *        with the anchor kept: shifted by the anchor's d here, an estimate inside it left to the bit
     */
    constexpr void limit_disturbance(const Bounds<ND, T>& lim)
        requires(ND > 0)
    {
        if constexpr (kAnchored) {
            clamp_disturbance(detail::bounds_less(lim, anchor_.d));
        } else {
            clamp_disturbance(lim); // stored as it is
        }
    }

    /** @brief The gate of the design, which a reading without its own passes: detail::NoGate on a design without one. */
    [[nodiscard]] constexpr auto own_gate() const {
        if constexpr (Store::gated) {
            return design::InnovationGate<T>{.max_nis = gate_.value()};
        } else {
            return detail::NoGate{};
        }
    }

    /** @brief Takes the gate of the design @p result, on an observer that holds one as a member. */
    template<typename R>
    constexpr void take_gate(const R& result) {
        if constexpr (Store::gated && !Store::constant) {
            static_assert(has(R::kStart, detail::FilterParts::gate), "This law's filter is behind a gate: give the redesign an InnovationGate too.");
            gate_.set(static_cast<T>(result.max_nis));
        } else {
            static_cast<void>(result);
        }
    }

    /**
     * @brief The measurement update, behind @p gate (detail::NoGate or an InnovationGate), then the
     *        clamp of d̂ into its box when the reading was taken
     *
     * The update runs here, not in a callable the compiler could leave out of line. With a disturbance
     * model the anchor is read in place, and the finite test is one branch for the whole innovation
     * (detail::entries_finite). Behind a gate, an observer of a Kalman design forms the NIS ‖W ν‖²
     * from the same innovation before it corrects, which is all the gate reads; without one it records
     * only that the reading was taken, and nis() whitens the innovation when it is read. The clamp of
     * d̂ is of the stored deviation, into the box held less the anchor's d (shift_box).
     */
    template<typename Gate>
    constexpr void correct(const ColVec<NY, T>& y, const ColVec<NU, T>& u, const Gate& gate) {
        constexpr bool kGated = !damp::is_same_v<Gate, detail::NoGate>;
        {
            detail::EstimateFence<ColVec<NX, T>> fence{x_}; // the innovation and the correction read one stored x̂
            ColVec<NX, T>&                       xhat = fence.estimate();
            const ColVec<NY, T>                  innovation = innovation_at(xhat, y, u);
            bool                                 usable = valid_ && detail::entries_finite(innovation);
            if constexpr (kGated) {
                usable = usable && damp::finite_positive(gate.max_nis); // a gate that takes nothing, or every reading
            }
            if (!usable) {
                last_status_ = UpdateStatus::refused; // the estimate stays where predict left it
                return;
            }
            innov_ = innovation; // a rejected reading's too: what nis() whitens
            if constexpr (kGated) {
                if (!(nis_of(innovation) <= gate.max_nis)) {
                    weighed_ = true;
                    last_status_ = UpdateStatus::rejected; // nothing of the estimate written
                    return;
                }
            }
            xhat += M_ * innovation;
            last_status_ = UpdateStatus::ok;
            if constexpr (kReadKept) {
                weighed_ = true; // the byte beside last_status_, which the compiler may store with it
            }
        }
        if constexpr (kBoxed) {
            clamp_disturbance(box_about_); // after the fence, on the estimate it wrote back
        }
    }

    /** @brief The input the plant holds, for the feedthrough: 0 where the design's D is 0 and none is held. */
    constexpr ColVec<NU, T> held_input() const {
        if constexpr (Store::feedthrough) {
            return u_prev_;
        } else {
            return ColVec<NU, T>{};
        }
    }

    /** @brief An input in the observer's units: a deviation from the operating point's u, and from u_a where it holds an anchor. */
    constexpr ColVec<NU, T> deviation(const ColVec<NU, T>& u) const {
        if constexpr (Store::point && kAnchored) {
            return ColVec<NU, T>(detail::formed(detail::minus_column(u, point_.u)) - anchor_.u);
        } else if constexpr (Store::point) {
            return detail::formed(detail::minus_column(u, point_.u)); // u − u_op first, as the reading's
        } else if constexpr (kAnchored) {
            return ColVec<NU, T>(u - anchor_.u);
        } else {
            return u;
        }
    }

    /**
     * @brief The innovation y − C x̂ − D u at @p xhat; with an anchor in deviations, the reading's from
     *        the anchor's first, y − C a − D u_a, a = [x_a; d_a] read in place, then less C x̂ + D (u − u_a):
     *        y and C a are the large terms, close, and their difference is formed before the small
     *        deviation's, as the deviation observer's precision asks. No D where the design's D is 0.
     */
    constexpr ColVec<NY, T> innovation_at(const ColVec<NX, T>& xhat, const ColVec<NY, T>& y, const ColVec<NU, T>& u) const {
        ColVec<NY, T> innovation = y;
        if constexpr (Store::point) {
            // the reading's deviation from the point, first: the two large terms, which fast-math would regroup with C·x̂
            innovation = detail::formed(detail::minus_column(innovation, point_.y));
        }
        if constexpr (kAnchored) {
            innovation -= detail::store_times(sys_.C, AnchorPoint{&anchor_});
            if constexpr (Store::feedthrough) {
                innovation -= sys_.D * anchor_.u;
            }
        }
        innovation -= sys_.C * xhat;
        if constexpr (Store::feedthrough) {
            innovation -= sys_.D * deviation(u);
        } else {
            static_cast<void>(u);
        }
        return innovation;
    }

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief Whether the observer holds a limit of the option kind @p Kind: the box on d̂, a member. */
    template<typename Kind>
    static constexpr bool holds_limit = kBoxHeld && damp::is_same_v<Kind, design::kind::DisturbanceLimits>;

    /** @brief The limits in force as the observer stores them (detail::Access): unbounded where it holds none. */
    [[nodiscard]] constexpr detail::ObserverLimits<ND, T> limits() const { return {held_box()}; }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::ObserverLimits<ND, T>& lim)
        requires kBoxHeld
    {
        if (!lim.valid()) {
            return false;
        }
        box_.set(lim.disturbance);
        shift_box();
        return true;
    }

    /** @brief The box on d̂ in force: the member, a `constexpr` design's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<ND, T> held_box() const {
        if constexpr (kBoxed) {
            return box_.value();
        } else {
            return Bounds<ND, T>{};
        }
    }

    // ---- the state ----------------------------------------------------------------------

    /** @brief An absolute state @p x_abs, [x; d], as the observer stores it: less the operating point's x about one, then less the anchor where it holds one; itself with neither. */
    constexpr ColVec<NX, T> stored(const ColVec<NX, T>& x_abs) const {
        if constexpr (!kDeviation) {
            return x_abs;
        } else {
            ColVec<NXE, T> from = detail::leading<NXE>(x_abs);
            if constexpr (Store::point) {
                from = detail::minus_column(from, point_.x);
            }
            ColVec<NX, T> out = x_abs;
            if constexpr (kAnchored) {
                mat::segment<NXE>(out, 0) = ColVec<NXE, T>(from - anchor_.x);
                mat::segment<ND>(out, NXE) = ColVec<ND, T>(mat::segment<ND>(x_abs, NXE) - anchor_.d);
            } else {
                mat::segment<NXE>(out, 0) = from; // d̂ has no point
            }
            return out;
        }
    }

    /**
     * @brief Returns the estimate as the observer stores it, a deviation from the operating point and from the
     *        anchor where it has them.
     *
     * It is for a law that runs on the deviation. Read `state()`, `state_estimate()`, or
     * `disturbance_estimate()` instead, which are absolute.
     */
    [[nodiscard]] constexpr const ColVec<NX, T>& at_command() const { return x_; }

    // ---- the operating point ------------------------------------------------------------

    /**
     * @brief Moves the anchor as `anchor` does, given its difference from the operating point.
     *
     * A steady-state target about the same point has this difference already, and it is taken with no
     * rounding. Without an operating point it is the same as `anchor`.
     *
     * @param x_move State of the anchor less the point's.
     * @param u_move Input of the anchor less the point's.
     * @param x_ref  State of the reference point, a difference from the target (default: 0, a setpoint).
     * @param u_ref  Input of the reference point, a difference from the target (default: 0).
     */
    constexpr void anchor_from_point(
        const ColVec<NXE, T>& x_move,
        const ColVec<NU, T>&  u_move,
        const ColVec<NXE, T>& x_ref = ColVec<NXE, T>{},
        const ColVec<NU, T>&  u_ref = ColVec<NU, T>{}
    )
        requires kAnchored
    {
        move_anchor(x_move); // the deviation by the anchor's change, in one pass
        anchor_.u = u_move;
        anchor_.drift = ColVec<NXE, T>((detail::leading_times<NXE, NXE>(sys_.A, x_ref) + detail::leading_times<NXE, NU>(sys_.B, u_ref)) - x_ref);
    }

    /**
     * @brief The point @p p, on the observer's model, installed with the estimate kept where it is:
     *        the stored deviation moves by the point's change. False, nothing changed, for an entry
     *        that is not finite.
     */
    [[nodiscard]] constexpr bool take_point(const design::OperatingPoint<NXE, NU, NY, T>& p)
        requires(Store::point && !Store::constant)
    {
        if (!detail::point_finite(p)) {
            return false;
        }
        for (size_t i = 0; i < NXE; ++i) {
            x_(i) += detail::formed(point_.x(i) - p.x(i)); // the absolute estimate stays: the move formed first, or fast-math takes x̂ to absolute units and back
        }
        if (start_absolute_) {
            for (size_t i = 0; i < NXE; ++i) {
                x0_(i) += detail::formed(point_.x(i) - p.x(i)); // and so does an InitialEstimate's x̂₀, which reset() returns to; without one the start is the point
            }
        }
        point_ = HeldPoint(p);
        return true;
    }

    /** @brief What the stored entry @p i is a deviation from: the anchor's and the operating point's on the model before d, the anchor's d after (0 with neither). */
    [[nodiscard]] constexpr T offset_of(size_t i) const {
        T offset{0};
        if constexpr (kAnchored) {
            offset = (i < NXE) ? anchor_.x(i) : anchor_.d(i - NXE);
        }
        if constexpr (Store::point) {
            if (i < NXE) {
                offset += detail::dense_of(point_.x)(i, 0);
            }
        }
        return offset;
    }

    /** @brief The anchor moved to @p x_t under the current d̂: x̂'s leading entries by the anchor's change and its disturbance's to 0, each in one pass. */
    constexpr void move_anchor(const ColVec<NXE, T>& x_t)
        requires kAnchored
    {
        if constexpr (NX <= detail::kConstantIndexEntries) {
            shift_states(x_t, damp::make_index_sequence<NXE>{});
            take_disturbance(damp::make_index_sequence<ND>{});
        } else {
            for (size_t i = 0; i < NXE; ++i) {
                x_(i) += anchor_.x(i) - x_t(i);
                anchor_.x(i) = x_t(i);
            }
            for (size_t i = 0; i < ND; ++i) {
                anchor_.d(i) += x_(NXE + i);
                x_(NXE + i) = T{0};
            }
        }
        shift_box(); // the anchor's d moved: the box about it with it
    }

    /** @brief x̂ᵢ += x_a,ᵢ − x_t,ᵢ and x_a,ᵢ = x_t,ᵢ, for the states @p I. */
    template<size_t... I>
    constexpr void shift_states(const ColVec<NXE, T>& x_t, damp::index_sequence<I...> /*states*/) {
        ((x_(I) += anchor_.x(I) - x_t(I), anchor_.x(I) = x_t(I)), ...);
    }

    /** @brief d_a,ᵢ = d̂ᵢ, the deviation's d̂ᵢ to 0, for the disturbance states @p I. */
    template<size_t... I>
    constexpr void take_disturbance(damp::index_sequence<I...> /*disturbances*/) {
        ((anchor_.d(I) += x_(NXE + I), x_(NXE + I) = T{0}), ...);
    }
};

namespace detail {

/**
 * @brief Whether the runtime of the design @p R stores its filter's estimate relative to an anchor: an observer's
 *        own design, which a composition anchors on its target, and an MPC's; an LQ law's filter holds none, and
 *        its law reads the estimate as it is (state_feedback_types.hpp says so)
 */
template<typename R>
inline constexpr bool law_anchors_filter = true;

/** @brief The filter's design in @p r: a law's `.estimator`, or an observer's design itself. */
template<typename R>
[[nodiscard]] constexpr const auto& filter_of(const R& r) {
    if constexpr (requires { r.estimator; }) {
        return r.estimator;
    } else {
        return r;
    }
}

/**
 * @brief An observer design's matrices in the runtime's scalar: what the stores of its
 *        Law<kRes, T> and Law<kRes, T>::Tunable take their structure from (their exact zeros) and,
 *        for the constant one, their values
 *
 * @tparam Res A design with static storage, `constexpr`: an observer's (ObserverResult, any kind)
 *             or a law's, its `.estimator`
 * @tparam T   The runtime scalar
 */
template<const auto& Res, typename T>
struct ObserverMatrices {
    static constexpr auto design = damp::as<T>(Res);                           ///< The design, in the runtime's scalar
    static constexpr auto filter = filter_of(design);                          ///< The observer's half of it
    static constexpr auto kA = filter.sys.A;                                   ///< A
    static constexpr auto kB = filter.sys.B;                                   ///< B
    static constexpr auto kC = filter.sys.C;                                   ///< C
    static constexpr auto kD = filter.sys.D;                                   ///< D
    static constexpr auto kM = filter.M;                                       ///< M
    static constexpr bool feedthrough = nonzero_pattern<kD>.value_count() > 0; ///< D has a nonzero: the observer holds the input for it
    static constexpr bool disturbance_limited = [] {
        if constexpr (requires { design.limits.disturbance; }) {
            return bounds_anything(design.limits.disturbance);
        } else {
            return false;
        }
    }(); ///< A law on it holds a box on d̂: its design gave a DisturbanceLimits that bounds something
    static constexpr bool       point = damp::remove_cvref_t<decltype(filter)>::kPoint; ///< The design runs about an operating point
    static constexpr PointPlant plant = damp::remove_cvref_t<decltype(filter)>::kPlant; ///< The plant the point is of (zeros without one)
    static constexpr size_t     NX = decltype(kA)::rows();                              ///< States
    static constexpr size_t     NU = decltype(kB)::cols();                              ///< Inputs
    static constexpr size_t     NY = decltype(kC)::rows();                              ///< Outputs
    using Plant = StateSpace<NX, NU, NY, T>;                                            ///< The model as model() reports it

    /** @brief The operating point's columns: x on the model before d, u, and y (empty without a point). */
    static constexpr auto kPoint = [] {
        if constexpr (point) {
            return filter.operating_point;
        } else {
            return design::OperatingPoint<0, 0, 0, T>{};
        }
    }();
    using PointType = damp::remove_cvref_t<decltype(kPoint)>;             ///< The point's type
    static constexpr Matrix<PointType::states, 1, T>  kPointX = kPoint.x; ///< x_op
    static constexpr Matrix<PointType::inputs, 1, T>  kPointU = kPoint.u; ///< u_op
    static constexpr Matrix<PointType::outputs, 1, T> kPointY = kPoint.y; ///< y_op
};

/**
 * @brief The store of the FixedGainObserver on a `constexpr` design's nonzeros: its A, B, C, D, and M,
 *        constants of the type in a Law<kRes, T>, members in its ::Tunable, every product masked by
 *        the design's zeros
 *
 * A chain of integrators, a block-diagonal plant, a delay state's row of A and M (no reading
 * reaches it), a measurement of a single state, and a D = 0 are no code and no storage. ::Tunable's
 * set_gains(M) and set_gains(res) replace the values within that structure.
 *
 * @tparam Res   The observer's design, or the design of a law that holds it (ObserverMatrices)
 * @tparam T     The runtime scalar
 * @tparam Where Where the matrices live: members (::Tunable), or constants of the type (Law<kRes, T>)
 */
template<const auto& Res, typename T, Storage Where>
struct ObserverStore : ObserverMatrices<Res, T> {
    using Matrices = ObserverMatrices<Res, T>; ///< The design's matrices

    /** @brief The store on the observer's shape and scalar: itself, since it names its design, whose shape and scalar the observer's are. */
    template<ObserverShape, typename>
    using of = ObserverStore;

    static constexpr bool    constant = Where == Storage::constants;                 ///< The matrices are constants of the type
    static constexpr Checked checked = Checked::where_declared;                      ///< The design was checked where the Law is declared: valid() is true
    static constexpr bool    standalone = !requires { Matrices::design.estimator; }; ///< The observer's own design, not a law's filter
    static constexpr bool    boxed = standalone && Matrices::disturbance_limited;    ///< Its DisturbanceLimits bounds d̂: the observer holds the box and clamps into it

    /** @brief The estimate is stored relative to an anchor (law_anchors_filter): not an LQ law's filter. */
    static constexpr bool anchored = law_anchors_filter<damp::remove_cvref_t<decltype(Res)>>;
    static constexpr auto kBox = [] {
        if constexpr (boxed) {
            return Matrices::design.limits.disturbance;
        } else {
            return Bounds<0, T>{};
        }
    }(); ///< The design's box on d̂ (empty where it holds none)
    static constexpr bool gated = has(damp::remove_cvref_t<decltype(Matrices::filter)>::kStart, FilterParts::gate); ///< Its design took an InnovationGate, which every reading passes
    static constexpr bool fitted = [] {
        if constexpr (standalone) {
            return damp::remove_cvref_t<decltype(Res)>::kKalman;
        } else {
            return gated;
        }
    }(); ///< A Kalman design's own observer, or a law's behind its gate: it holds the whitener W, for nis() and a gate

    /** @brief x̂₀ is an InitialEstimate's. */
    static constexpr bool start_absolute = has(damp::remove_cvref_t<decltype(Matrices::filter)>::kStart, FilterParts::estimate);

    static constexpr ColVec<Matrices::NX, T> kX0 = start_estimate_of(Matrices::filter); ///< x̂₀ less the point, as stored (0 without an InitialEstimate)

    /**
     * @brief The whitener of the design's innovation covariance (innovation_whitener), formed in the design's own
     *        scalar: the identity on a design without one, and on a failed design, which the Law refuses by its status
     */
    static constexpr Matrix<Matrices::NY, Matrices::NY, T> kW = [] {
        if constexpr (fitted) {
            const auto& own = filter_of(Res); // in the design's scalar
            const auto  W = innovation_whitener(own.sys.C, own.P, own.sys.H, own.R);
            return W ? damp::as<T>(*W) : Matrix<Matrices::NY, Matrices::NY, T>::identity();
        } else {
            return Matrix<Matrices::NY, Matrices::NY, T>::identity();
        }
    }();
    static_assert(
        mat::all_of(kW, [](T v) { return damp::isfinite(v); }),
        "Law<kRes, T>: the whitener of the Kalman design's innovation covariance, which nis() and a gate read, is not finite in the runtime's scalar, "
        "S = C P Cᵀ + H R Hᵀ too small or too ill-conditioned for it: deploy in double, or rescale the readings."
    );

    /** @brief A, B, C, and D on the design's nonzeros, and Ts, by the names the observer reads them under: members. */
    struct MemberModel {
        [[no_unique_address]] MaskedOf<Matrices::kA> A{};  ///< A
        [[no_unique_address]] MaskedOf<Matrices::kB> B{};  ///< B
        [[no_unique_address]] MaskedOf<Matrices::kC> C{};  ///< C
        [[no_unique_address]] MaskedOf<Matrices::kD> D{};  ///< D
        T                                            Ts{}; ///< [s] The sample time

        constexpr MemberModel() = default;

        /** @brief From a dense model that fits the masks (FixedGainObserver checks it first). */
        constexpr explicit MemberModel(const Matrices::Plant& s) : A(s.A), B(s.B), C(s.C), D(s.D), Ts(s.Ts) {}

        /** @brief The model, dense. */
        [[nodiscard]] constexpr Matrices::Plant dense() const { return {.A = A.dense(), .B = B.dense(), .C = C.dense(), .D = D.dense(), .Ts = Ts}; }
    };

    /** @brief A, B, C, and D, by the same names: constants of the type. */
    struct ConstantModel {
        static constexpr ConstMatrix<Matrices::kA> A{}; ///< A
        static constexpr ConstMatrix<Matrices::kB> B{}; ///< B
        static constexpr ConstMatrix<Matrices::kC> C{}; ///< C
        static constexpr ConstMatrix<Matrices::kD> D{}; ///< D
    };

    using Model = damp::conditional_t<constant, ConstantModel, MemberModel>; ///< A, B, C, and D

    /** @brief The box on d̂: a constant of the type, or a member set_limits moves. */
    template<size_t N, typename U>
    using DisturbanceBox = damp::conditional_t<constant, TypeConstant<kBox>, HeldValue<Bounds<N, U>>>;

    using Gain = OnDesign<Matrices::kM, Where>; ///< M
    using Whitener = OnDesign<kW, Where>;       ///< W, lower triangular: its zeros no code

    static constexpr T kMaxNis = [] {
        if constexpr (gated) {
            return Matrices::filter.max_nis;
        } else {
            return T{0};
        }
    }(); ///< The design's threshold (0 without a gate)
    using GateLevel = damp::conditional_t<constant, TypeConstant<kMaxNis>, HeldValue<T>>; ///< The gate's threshold: a constant of the type, or a member a redesign moves

    /** @brief The point's x on the model before d: a constant, its zeros no code, or a member, which set_operating_point moves. */
    template<size_t N>
    using PointX = damp::conditional_t<constant, ConstMatrix<Matrices::kPointX>, ColVec<N, T>>;

    /** @brief The point's u. */
    using PointU = damp::conditional_t<constant, ConstMatrix<Matrices::kPointU>, ColVec<Matrices::NU, T>>;

    /** @brief The point's y. */
    using PointY = damp::conditional_t<constant, ConstMatrix<Matrices::kPointY>, ColVec<Matrices::NY, T>>;

    static constexpr Matrices::Plant model{.A = Matrices::kA, .B = Matrices::kB, .C = Matrices::kC, .D = Matrices::kD, .Ts = Matrices::filter.sys.Ts}; ///< What model() reads on constants
};

/**
 * @brief The runtime of the filter design @p Filter on its nonzeros, @p Res the design it is read
 *        from: its own, or that of the law that holds it, whose DisturbanceLimits bound its d̂. A
 *        law without a filter (NoEstimator) has that.
 */
template<const auto& Res, typename T, typename Filter, Storage Where>
struct filter_on_design {
    using type = Filter; ///< No filter
};

/** @brief design::observer, any kind: the FixedGainObserver and its disturbance. */
template<const auto& Res, typename T, ObserverShape S, typename U, typename Spec, FilterParts Init, Storage Where>
struct filter_on_design<Res, T, design::ObserverResult<S, U, Spec, Init>, Where> {
    using type = FixedGainObserver<fixed_gain_shape(S), T, ObserverStore<Res, T, Where>>; ///< On the design's nonzeros
};

/**
 * @brief Law<kRes, T>::Recursive of a filter whose gain was placed or given: refused wherever it is
 *        used, since the recursive filter propagates a noise that design has none of
 */
template<const auto& Res>
struct NoRecursiveFilter {
    static_assert(
        sizeof(design_t<Res>) == 0,
        "Law<kRes, T>::Recursive is the recursive KalmanFilter, which propagates the noise (Q, R). This design's gain was placed or given, so it has no noise: "
        "design the filter with a KalmanNoise, design::observer(plant, Ts, design::KalmanNoise{.Q = ..., .R = ...}, ...) or its alias design::kalman(...), to run it recursively."
    );
};

/** @brief The recursive filter a design also runs as, named Law<kRes, T>::Recursive: none but an observer design's. */
template<const auto& Res, typename T, Storage Where, typename R = detail::design_t<Res>>
struct recursive_filter_of {};

/**
 * @brief design::observer of a gain placed or given: Recursive names NoRecursiveFilter, which does
 *        not compile where it is used, so `Law<kRes, T>::Recursive` says why rather than that it is
 *        missing. A test of whether a design has the recursive filter reads its kind
 *        (ObserverResult::kKalman), since the name is there for every kind.
 */
template<const auto& Res, typename T, Storage Where, ObserverShape S, typename U, typename Spec, FilterParts Init>
struct recursive_filter_of<Res, T, Where, design::ObserverResult<S, U, Spec, Init>> {
    /** @brief Refused where it is used: a gain placed or given has no noise to propagate. */
    using Recursive = NoRecursiveFilter<Res>;
};

/**
 * @brief design::kalman: the KalmanFilter of the same model and noise, on the design's constants
 *        when it is `constexpr`
 *
 * The recursive filter has no set_gains (its gain comes from P every tick) and nothing that sets
 * its model, so on a `constexpr` design its model and noise are constants of the type on
 * Law<kRes, T> and Law<kRes, T>::Tunable alike, the model's products masked by the design's
 * zeros; its covariance is dense.
 */
template<const auto& Res, typename T, Storage Where, ObserverShape S, typename U, FilterParts Init>
struct recursive_filter_of<Res, T, Where, design::KalmanResult<S, U, Init>> {
    /** @brief The recursive filter of the same design, about its operating point where it took one: P propagates every tick, from the design's P₀, a constant of the type on constants. */
    using Recursive = damp::conditional_t<Where == Storage::constants, KalmanFilter<S, T, ConstantKalman<Res, T>>, KalmanFilter<S, T, HeldKalman>>;
};

/**
 * @brief An observer design (design::observer, design::kalman) deploys as FixedGainObserver on the
 *        nonzeros of its A, B, C, D, and M. ::Tunable retunes them within that structure with
 *        set_gains(M) and set_gains(res). `Recursive`, on the Law and ::Tunable, is a Kalman
 *        design's recursive filter (recursive_filter_of): the name is there for every kind, so a
 *        test of the kind reads `decltype(kRes)::kKalman`.
 */
template<ObserverShape S, typename U, typename Spec, FilterParts Init>
struct law_family<design::ObserverResult<S, U, Spec, Init>> {
    /** @brief On dense members, with its box, and for a Kalman design its NIS. */
    template<const auto& Res, typename T>
    using dense = FixedGainObserver<fixed_gain_shape(S), T, HeldObserver<design_observer_parts<Spec, Init>>>;

    template<const auto& Res, typename T>
    using tunable = filter_on_design<Res, T, design_t<Res>, Storage::members>::type; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = filter_on_design<Res, T, design_t<Res>, Storage::constants>::type; ///< On the design's nonzeros, as constants of the type
    template<const auto& Res, typename T>
    using extras = recursive_filter_of<Res, T, constant_design<Res> ? Storage::constants : Storage::members>; ///< Recursive
};

} // namespace detail

/** @brief Deduce the runtime from its design, any kind, keeping the result's scalar and disturbance states: FixedGainObserver obs{design::observer(sys, spec)}; */
template<ObserverShape S, typename T, typename Spec, detail::FilterParts Init>
FixedGainObserver(const design::ObserverResult<S, T, Spec, Init>&)
    -> FixedGainObserver<detail::fixed_gain_shape(S), T, detail::HeldObserver<detail::design_observer_parts<Spec, Init>>>;

/** @brief From the model and an innovation gain, with the estimate it starts from or not: FixedGainObserver obs{sys, M, design::InitialEstimate{x0}}; */
template<StateSpaceModel Sys, typename... Opts>
FixedGainObserver(const Sys&, const Matrix<Sys::states, Sys::outputs, typename Sys::scalar>&, const Opts&...)
    -> FixedGainObserver<ObserverShape{.nx = Sys::states, .nu = Sys::inputs, .ny = Sys::outputs}, typename Sys::scalar>;

} // namespace damp
