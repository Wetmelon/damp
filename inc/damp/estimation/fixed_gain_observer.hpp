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
 * ObserverGain, on the model the options build. It is the estimator inside LQG, LQGI and an
 * MPC through a filter, with the disturbance anchor the offset-free laws use. For a covariance that
 * updates (R or C changing per reading, a reading at no fixed rate) use KalmanFilter (kalman.hpp),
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
 * constexpr StateSpace sys{
 *     .A = Matrix{{1.0, 0.1}, {0.0, 1.0}},   // 10 Hz discrete double integrator
 *     .B = Matrix{{0.005}, {0.1}},
 *     .C = Matrix{{1.0, 0.0}},               // measure position only
 *     .Ts = 0.1
 * };
 *
 * // Place the error poles inside the unit circle (faster than the plant).
 * constexpr auto result = design::observer(sys, design::ObserverPoles{0.3, 0.4});
 * static constinit FixedGainObserver observer{result.as<float>()};  // deploy in float; a failed design does not compile
 * // In the loop: auto xhat = observer.step(y, u);  // or observer.predict(u); observer.update(y);
 *
 * // The steady-state Kalman gain instead (a plant with noise inputs G, H):
 * // static constinit FixedGainObserver kf{design::observer(noisy_sys, design::KalmanNoise{.Q = Qn, .R = Rn}).as<float>()};
 * @endcode
 *
 * @see "An Introduction to Observers" (Luenberger, 1971), IEEE TAC
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 * @see observer.hpp: design::observer, the gain this observer runs; kalman.hpp: KalmanFilter (the recursive filter)
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/masked_gains.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/kalman.hpp"          // design::ObserverResult, the designs the observer runs; KalmanFilter, Law<kRes, T>::Recursive
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/**
 * @brief Where a FixedGainObserver keeps its model and gain: in the object, dense, any value at run
 *        time (Law<kRes, T>::Dense's), and with @p Point the operating point it runs about, members
 *
 * @tparam Point The point parameter: `false` for an observer about none, else the PointPlant the
 *               point is of, as the design's type names it (design::ObserverResult)
 */
template<size_t NX, size_t NU, size_t NY, typename T, auto Point = false>
struct HeldObserver {
    static constexpr bool       constant = false;             ///< The matrices are members
    static constexpr bool       point = about_point<Point>;   ///< The observer runs about an operating point, held as members
    static constexpr auto       about = Point;                ///< The point parameter itself
    static constexpr PointPlant plant = plant_about<Point>(); ///< The plant the point is of (zeros without one)
    static constexpr bool       checked = false;              ///< The design is checked at run time: valid() reports it
    static constexpr bool       feedthrough = true;           ///< D is held, any value: the observer holds the input for it
    static constexpr bool       disturbance_limited = true;   ///< A law on it holds a box on d̂, unbounded by default (set_limits)
    using Model = StateSpace<NX, NU, NY, T>;                  ///< A, B, C, D and Ts
    using Gain = Matrix<NX, NY, T>;                           ///< M
    template<size_t NXE>
    using PointX = ColVec<NXE, T>; ///< The point's x, on the model before d
    using PointU = ColVec<NU, T>;  ///< The point's u
    using PointY = ColVec<NY, T>;  ///< The point's y
};

/** @brief Whether @p R is a design whose model and gain a FixedGainObserver of these sizes runs, about the point parameter @p About (none, or a point of the same plant): none but an ObserverResult. */
template<typename R, size_t NX, size_t NU, size_t NY, size_t ND, auto About>
inline constexpr bool observer_result_for = false;

/** @brief design::observer's of its sizes, any kind, about a point of the observer's plant where it runs about one: its disturbance states, or any on an absolute observer (ND = 0). */
template<size_t NX, size_t NU, size_t NY, size_t ND, auto About, typename U, size_t NW, size_t NV, size_t NDR, typename Spec, auto OP>
inline constexpr bool observer_result_for<design::ObserverResult<NX, NU, NY, U, NW, NV, NDR, Spec, OP>, NX, NU, NY, ND, About> = (ND == 0 || NDR == ND) && same_about<OP, About>();

} // namespace detail

/**
 * @ingroup discrete_estimators
 * @brief The fixed-gain state observer: the innovation gain M held, the current form, and the
 *        optional disturbance anchor
 *
 * Built from design::observer, whatever its gain spec (the steady-state Kalman gain of
 * design::kalman, a gain placed at ObserverPoles or one given as an ObserverGain), or from the
 * model and a gain. Every result carries the innovation gain M (MATLAB®'s Mx) and the predictor
 * gain L = A M (MATLAB®'s L); the observer runs M. It is the estimator inside LQG, LQGI and
 * an MPC through a filter. A fixed Kalman gain costs about 2–13 % of the recursive filter's
 * multiply-accumulates per tick (2.4 % at 10 states, 6 outputs), with no per-tick solve; for a
 * covariance that updates (R or C changing per reading, a reading at no fixed rate) use
 * KalmanFilter.
 *
 * The tick is the current form:
 *
 * - predict(u): @f$ \hat x \leftarrow A \hat x + B u @f$, u the input the plant received over the
 *   last period;
 * - update(y[, u]): @f$ \hat x \leftarrow \hat x + M (y - C \hat x - D u) @f$, the feedthrough on
 *   the held input unless @p u is given; last_status() says whether the reading was taken;
 * - step(y, u): predict(u), then update(y, u) (StateEstimator).
 *
 * predict() runs every tick and update() only when a reading arrives, so a sensor read at a fraction
 * of the tick rate takes predict() alone between readings: the estimate moves on the model, its
 * states together, and the next update corrects them together through M. A reading that cannot be
 * used, a NaN or ±Inf in it or in the innovation, or any reading on an observer that is not
 * valid(), is refused: the estimate stays where predict left it and last_status() is refused.
 *
 * The error after an update evolves as @f$ e[k|k] = (I - M C) A\, e[k-1|k-1] @f$: its eigenvalues
 * are the design's error poles, ObserverResult::e (for a placed gain, the poles it placed for
 * A − L C: A M = L makes the two similar).
 *
 * The model is [x; d]: x the law's model (NXE states) and d the ND disturbance states.
 *
 * @p Store says where the model and gain live: dense members by default; on a `constexpr`
 * design's Law<kRes, T>::Tunable the nonzeros of the design's A, B, C, D and M as members
 * (detail::MaskedObserver), and on its Law<kRes, T> as constants of the type
 * (detail::ConstantObserver). Every product with them is masked by the design's zeros
 * (detail::sparse_mul), so an entry that is exactly 0 is no code under any floating-point flags: a
 * chain of integrators, a block-diagonal plant, a delay state, a measurement of one state.
 *
 * The gain retunes with set_gains(M), and a redesign of the same shape installs with
 * set_gains(res), its model and gain: each refused (false, nothing changed) for an entry that is
 * not finite, and on a masked store for a nonzero where the design has an exact 0. The estimate and
 * the anchor stay.
 *
 * - ND = 0: the observer stores the state itself (its deviation from the operating point about
 *   one), and the input the plant holds (for the feedthrough).
 * - ND > 0: the observer holds @f$ [\hat x - x_a;\; \hat d - d_a] @f$, deviations from an anchor
 *   @f$ (x_a, u_a, d_a) @f$: measurements enter as @f$ y - C x_a - C_d d_a - D u_a @f$ and inputs
 *   as @f$ u - u_a @f$, so the state it stores, and whatever a law forms from it, stay small
 *   however far the plant sits from zero. @ref anchor moves the anchor (SteadyStateTarget::anchor
 *   moves it to the target): it shifts the deviation by the anchor's change, exactly. state(),
 *   step()'s return, state_estimate() and disturbance_estimate() add the anchor back: they are
 *   the estimate, never the deviation, which at_command() reads for the laws. Between
 *   anchors the deviation carries the reference point's own motion over the period,
 *   @f$ A x^* + B u^* - x^* @f$, so a reference need not be a trajectory of the model; at a
 *   setpoint that term is zero and the deviation observer is the absolute one in exact arithmetic.
 * - An input delay is in the model discretize(plant, Ts, design::InputDelay<N>{θ}) returns: its delay states
 *   v(k−1) … v(k−N) are states like any other, the first loaded through B.
 * - A design with a MeasuredDisturbance takes it as inputs after u (NU counts both): predict([u; d]),
 *   the d the plant held over the period, and an anchor's input is [u_a; d_a].
 *
 * On a design about an operating point (design::observer on a linearization, or with an
 * OperatingPoint option) the model is the deviation's, and everything the observer takes and
 * reports is absolute: the reading and the input, state(), step()'s return, state_estimate(),
 * set_state(x), reset(x0) and limit_disturbance, and anchor(), anchor_state() and anchor_input(),
 * as a target about the same point gives them. Inside it stores the deviation from the point (and
 * from the anchor), which at_command() reads in place for the laws: y − y_op and u − u_op are each
 * formed once (detail::formed), before fast-math can regroup them with C·x̂, and x_op is added
 * back only where the estimate is read out. So state() and step() return by value where the
 * stored state is a deviation (a point, or ND > 0), and by const reference otherwise. The input
 * held for the feedthrough starts at u_op. set_operating_point(op) takes the plant's point and
 * keeps the estimate where it is. A `constexpr` design's Law holds the point as constants of the
 * type, its zeros no code; without a point the observer has none and runs as before.
 *
 * The last innovation is kept for innovation() on every store: the update forms it anyway to
 * correct x̂, so keeping it is one store per reading and NY scalars of RAM, and it is the first
 * signal to check on a filter (a log, a residual threshold, R against its variance).
 *
 * A failed or continuous (Ts = 0) design, or a continuous model, does not compile when
 * constant-evaluated; at run time it installs M = 0 (an open-loop predictor) and valid() is false.
 *
 * @tparam NX Observer states: the law's model, then ND disturbance states
 * @tparam NU Inputs
 * @tparam NY Outputs
 * @tparam T  Scalar type (default: float for embedded deployment)
 * @tparam ND Disturbance states among the NX (0: none)
 *
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
 * @see "Optimal State Estimation" (Simon, 2006), §5.3 (steady-state Kalman filter)
 */
template<size_t NX, size_t NU, size_t NY, typename T = float, size_t ND = 0, typename Store = detail::HeldObserver<NX, NU, NY, T>>
class FixedGainObserver {
public:
    static_assert(ND <= NX, "The disturbance states are among the observer's.");
    static constexpr size_t NXE = NX - ND; ///< The law's model: the states before the disturbance

    constexpr FixedGainObserver() = default;

    /**
     * @brief From design::observer (any scalar, any kind of gain spec: the steady-state Kalman gain
     *        of design::kalman, a gain placed or given): the innovation gain M, held.
     *
     * ND = 0 accepts a design that augments a disturbance and runs it as an absolute observer on
     * [x; d]; ND > 0 is that design's anchor. A failed design does not compile when
     * constant-evaluated; at run time it installs M = 0 and valid() = false.
     */
    template<typename U, size_t NW, size_t NV, size_t NDR, typename Spec, auto OP>
    constexpr FixedGainObserver(const design::ObserverResult<NX, NU, NY, U, NW, NV, NDR, Spec, OP>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(usable(result.success, result.status, result.sys.Ts)) {
        static_assert(ND == 0 || NDR == ND, "The anchor's disturbance states are the design's.");
        static_assert(detail::same_about<OP, Store::about>(), "This observer runs about a point exactly when its design took one, of the same plant: let it deduce, FixedGainObserver obs{res}, or name Law<kRes, T>.");
        take(result.sys, result.M);
        if constexpr (Store::point && !Store::constant) {
            point_ = HeldPoint(result.operating_point.template as<T>());
            u_prev_ = start_input(); // the input held before any predict: the point's
        }
    }

    /**
     * @brief From the model and an innovation gain from any source, with the initial estimate x̂₀.
     *
     * @p M is MATLAB®'s Mx, the innovation gain: x̂ ← x̂ + M (y − C x̂ − D u). The predictor gain is
     * L = A M. A continuous model (Ts = 0) does not compile when constant-evaluated; at run time it
     * installs M = 0 and valid() = false.
     */
    template<size_t NW, size_t NV>
        requires(!Store::constant)
    constexpr FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>& model, const Matrix<NX, NY, T>& M, const ColVec<NX, T>& x0 = ColVec<NX, T>{})
        : x_(x0), valid_(usable(true, design::DesignStatus::ok, model.Ts)) {
        take(model, M);
    }

    /** @brief The same observer, with its state, in another scalar, or off a `constexpr` design's Law<kRes, T> or its ::Tunable onto dense members. */
    template<typename U, typename S>
        requires(damp::is_same_v<Store, detail::HeldObserver<NX, NU, NY, T, S::about>>)
    constexpr FixedGainObserver(const FixedGainObserver<NX, NU, NY, U, ND, S>& other) // NOLINT(google-explicit-constructor): a scalar conversion
        : sys_(other.model().template as<T>()),
          M_(other.gains().template as<T>()),
          x_(other.x_.template as<T>()),
          innov_(other.innov_.template as<T>()),
          u_prev_(other.held_input().template as<T>()),
          last_status_(other.last_status_),
          valid_(other.valid_) {
        if constexpr (S::point) {
            point_ = HeldPoint(other.point_.on_model().template as<T>());
        }
        if constexpr (ND > 0) {
            anchor_.x = other.anchor_.x.template as<T>();
            anchor_.u = other.anchor_.u.template as<T>();
            anchor_.d = other.anchor_.d.template as<T>();
            anchor_.drift = other.anchor_.drift.template as<T>();
        }
    }

    /** @brief Time update with the input the plant received over the last period (absolute units): x̂ ← A x̂ + B u. */
    constexpr void predict(const ColVec<NU, T>& u_applied) {
        if constexpr (Store::feedthrough) {
            u_prev_ = u_applied;
        }
        ColVec<NX, T> next = (sys_.A * x_) + (sys_.B * deviation(u_applied));
        if constexpr (ND > 0) {
            detail::add_entries<0, NXE>(next, anchor_.drift); // the reference point's motion over the period, in the same pass
        }
        x_ = next;
    }

    /** @brief Measurement update with @p y (absolute units); the feedthrough takes the input the plant holds now. last_status() says whether it was taken. */
    constexpr void update(const ColVec<NY, T>& y) { update(y, held_input()); }

    /**
     * @brief Measurement update with an explicit feedthrough input (absolute units):
     *        x̂ ← x̂ + M (y − C x̂ − D u), on one stored x̂ (detail::EstimateFence).
     *
     * Refused, the estimate and the innovation left as they were, on an observer that is not
     * valid() and for an innovation that is not finite (a NaN or ±Inf in the reading or in u):
     * last_status() says which happened. The update runs here, not in a callable the compiler
     * could leave out of line; with a disturbance model the anchor is read in place, and the
     * finite test is one branch for the whole innovation (detail::entries_finite).
     */
    constexpr void update(const ColVec<NY, T>& y, const ColVec<NU, T>& u) {
        detail::EstimateFence<ColVec<NX, T>> fence{x_}; // the innovation and the correction read one stored x̂
        ColVec<NX, T>&                       xhat = fence.estimate();
        const ColVec<NY, T>                  innovation = innovation_at(xhat, y, u);
        if (!valid_ || !detail::entries_finite(innovation)) {
            last_status_ = UpdateStatus::refused; // the estimate stays where predict left it
            return;
        }
        innov_ = innovation;
        xhat += M_ * innovation;
        last_status_ = UpdateStatus::ok;
    }

    static constexpr bool kDeviation = Store::point || ND > 0;                             ///< The stored state is a deviation: from the operating point, and from the anchor
    using Estimate = damp::conditional_t<kDeviation, ColVec<NX, T>, const ColVec<NX, T>&>; ///< What step() and state() return: the estimate the observer holds, by const reference, or where it stores a deviation the absolute estimate, formed on the call

    /**
     * @brief Fused tick: predict with @p u, correct with @p y, return the estimate.
     *
     * One call is one complete observer tick (StateEstimator).
     *
     * @param y Measurement taken now (absolute units)
     * @param u Input applied over the previous interval (absolute units)
     * @return The updated estimate, state(): [x̂; d̂] in absolute units
     */
    constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u) {
        predict(u);
        update(y, u);
        return state();
    }

    /**
     * @brief Move the anchor to (@p x_t, @p u_t) under the current d̂, the reference point
     *        (@p x_ref, @p u_ref) the target is taken about (zero at a setpoint)
     *
     * The deviation shifts by the anchor's change, exactly, and the disturbance deviation returns
     * to zero. The reference point's motion A x* + B u* − x* is carried into the next predict.
     * About an operating point @p x_t and @p u_t are absolute, and the observer holds them less the
     * point; @p x_ref and @p u_ref are a difference from the target, no point in them.
     *
     * A state and an input given absolute carry the point's rounding: in float at x_op = 4096 the
     * anchor is held to 2.4e-4, and a law's gain multiplies the deviation from it. A target about
     * the same point hands its move from the point over as it is (SteadyStateTarget::anchor,
     * through anchor_from_point), which rounds nothing.
     */
    constexpr void anchor(
        const ColVec<NXE, T>& x_t,
        const ColVec<NU, T>&  u_t,
        const ColVec<NXE, T>& x_ref = ColVec<NXE, T>{},
        const ColVec<NU, T>&  u_ref = ColVec<NU, T>{}
    )
        requires(ND > 0)
    {
        if constexpr (Store::point) {
            move_anchor(detail::formed(detail::minus_column(x_t, point_.x))); // the deviation by the anchor's change, in one pass
            anchor_.u = detail::formed(detail::minus_column(u_t, point_.u));
        } else {
            move_anchor(x_t); // the deviation by the anchor's change, in one pass
            anchor_.u = u_t;
        }
        anchor_.drift = ColVec<NXE, T>((detail::leading_times<NXE, NXE>(sys_.A, x_ref) + detail::leading_times<NXE, NU>(sys_.B, u_ref)) - x_ref);
    }

    /**
     * @brief anchor() with the anchor given as its move from the operating point, (@p x_move,
     *        @p u_move) = (x_t − x_op, u_t − u_op): what a steady-state target about the same point
     *        gives (SteadyStateTarget::shift), held as it is. Without a point it is anchor().
     *
     * The observer stores its anchor less the point, so a target's move from the point is the
     * anchor itself, to the last bit: x_op is never added to it and taken off again. A target hands
     * it over here (SteadyStateTarget::anchor), and anchor_state() and anchor_input() still report
     * the anchor absolute.
     */
    constexpr void anchor_from_point(
        const ColVec<NXE, T>& x_move,
        const ColVec<NU, T>&  u_move,
        const ColVec<NXE, T>& x_ref = ColVec<NXE, T>{},
        const ColVec<NU, T>&  u_ref = ColVec<NU, T>{}
    )
        requires(ND > 0)
    {
        move_anchor(x_move); // the deviation by the anchor's change, in one pass
        anchor_.u = u_move;
        anchor_.drift = ColVec<NXE, T>((detail::leading_times<NXE, NXE>(sys_.A, x_ref) + detail::leading_times<NXE, NU>(sys_.B, u_ref)) - x_ref);
    }

    /**
     * @brief The state as the observer stores it, [x; d], read in place: what the command decided
     *        now acts on. A deviation from the operating point about one, and from the anchor when
     *        ND > 0; the estimate itself with neither.
     *
     * The one name the stored deviation is read under: the laws read it here (an LQ law's K
     * multiplies it, an MPC's QP starts from it), with no copy and no point added and taken off
     * again. User code reads state(), state_estimate() and disturbance_estimate(), absolute.
     */
    [[nodiscard]] constexpr const ColVec<NX, T>& at_command() const { return x_; }

    /**
     * @brief The estimate [x̂; d̂] in absolute units: state_estimate(), then disturbance_estimate()
     *
     * Where the observer stores a deviation (about an operating point, or from the anchor when
     * ND > 0) the point and the anchor are added on the call and the estimate returns by value;
     * otherwise it is the stored state, by const reference.
     * @note Compare with MATLAB®'s mpcstate, whose Plant states are in engineering units with the model's Nominal offsets added, and with MHE::state().
     */
    [[nodiscard]] constexpr Estimate state() const {
        if constexpr (ND > 0) {
            return detail::stacked(state_estimate(), disturbance_estimate());
        } else if constexpr (Store::point) {
            return state_estimate();
        } else {
            return x_;
        }
    }

    /** @brief The estimate of the law's model x (absolute: the anchor plus the deviation when ND > 0, and the operating point's x about one). */
    [[nodiscard]] constexpr ColVec<NXE, T> state_estimate() const {
        ColVec<NXE, T> xe = x_.template segment<NXE>(0);
        if constexpr (ND > 0) {
            xe += anchor_.x;
        }
        if constexpr (Store::point) {
            xe = detail::plus_column(xe, point_.x);
        }
        return xe;
    }

    static constexpr size_t NXP = Store::plant.states; ///< The plant's states, of the plant the operating point is of (0 without a point)
    static constexpr size_t NUP = Store::plant.inputs; ///< The plant's inputs, before a measured disturbance's

    /**
     * @brief The operating point the observer runs about, the plant's: x_op on the plant's states,
     *        u_op on its inputs, and y_op
     *
     * The point the design took and set_operating_point takes, whatever the observer's model adds
     * to the plant (input delay states, a late reading's, a measured disturbance's input): the
     * observer holds it on its model, u_op in each input delay state, y_op in each late reading's
     * and 0 for a measured disturbance's input.
     */
    [[nodiscard]] constexpr design::OperatingPoint<NXP, NUP, NY, T> operating_point() const
        requires Store::point
    {
        return detail::plant_point<NXP, NUP>(point_.on_model());
    }

    /**
     * @brief Move the operating point to @p op, the plant's (any scalar): the readings and inputs
     *        the observer takes from then on are about it, and the estimate stays where it is (the
     *        stored deviation moves by the point's change)
     *
     * @p op is the point the design took, the plant's x, u and y, as design::linearize and
     * design::trim hold it and operating_point() returns it: the observer places it on its own
     * model (u_op in each input delay state, y_op in each late reading's, 0 for a measured
     * disturbance's input: detail::filter_point). .x or .u left out is 0; the observer reads the
     * point's y, its readings' offset, so one without .y does not compile, and neither does a .x
     * or a .u of another size than the plant's. A law that holds the observer passes it the
     * plant's point as it took it.
     *
     * With a disturbance model the anchor keeps its offset from the point, a steady state of the
     * deviation model about any point, so its absolute value moves with the point until the next
     * anchor() (a law's next control) moves it to the target.
     *
     * Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr`
     * design's Law, whose point is a constant of the type, and on a design without a point.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(Store::point && !Store::constant)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        if constexpr (!detail::plant_point_fits<design::OperatingPoint<GX, GU, GY, U>, Store::plant, NY>()) {
            return false; // refused at compile time above
        } else {
            return take_point(detail::filter_point<NXE, NU>(op.template as<T>(), Store::plant));
        }
    }

    /** @brief The estimated disturbance d̂ (absolute); no entries when ND = 0. */
    [[nodiscard]] constexpr ColVec<ND, T> disturbance_estimate() const {
        ColVec<ND, T> d{};
        if constexpr (ND > 0) {
            d = x_.template segment<ND>(NXE);
            d += anchor_.d;
        }
        return d;
    }

    /** @brief x_a: the target the deviation is relative to (ND > 0), absolute about an operating point. */
    [[nodiscard]] constexpr decltype(auto) anchor_state() const
        requires(ND > 0)
    {
        if constexpr (Store::point) {
            return detail::plus_column(anchor_.x, point_.x);
        } else {
            return (anchor_.x);
        }
    }

    /** @brief u_a: the anchor's input (ND > 0), absolute about an operating point. */
    [[nodiscard]] constexpr decltype(auto) anchor_input() const
        requires(ND > 0)
    {
        if constexpr (Store::point) {
            return detail::plus_column(anchor_.u, point_.u);
        } else {
            return (anchor_.u);
        }
    }

    /** @brief d_a: the disturbance the anchor holds under (ND > 0). */
    [[nodiscard]] constexpr const ColVec<ND, T>& anchor_disturbance() const
        requires(ND > 0)
    {
        return anchor_.d;
    }

    /** @brief The observer's model (A, B, C, D and Ts), dense. */
    [[nodiscard]] constexpr StateSpace<NX, NU, NY, T> model() const {
        if constexpr (Store::constant) {
            return Store::model;
        } else if constexpr (damp::is_same_v<typename Store::Model, StateSpace<NX, NU, NY, T>>) {
            return sys_;
        } else {
            return sys_.dense();
        }
    }

    /** @brief The innovation gain M (MATLAB®'s Mx), dense; the predictor gain is A M. */
    [[nodiscard]] constexpr Matrix<NX, NY, T> gains() const { return detail::dense_of(M_); }

    /** @brief The last innovation y − C x̂ − D u the update took, the same in absolute units and in the deviations it is formed from: as it was before a refused one, 0 before the first. */
    [[nodiscard]] constexpr const ColVec<NY, T>& innovation() const { return innov_; }

    /** @brief What the last measurement update did: taken, or refused (an observer that is not valid(), a reading or an input that is not finite), the estimate then as predict left it. */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief True if built from a successful discrete design, or a discrete model and its gain. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Overwrite the state estimate with @p x_new, [x̂; d̂] as state() reports it, in
     *        absolute units (constraint enforcement).
     *
     * Use after a tick to clamp the estimate to a physically meaningful range, wrap an angle, or
     * zero a non-physical state before the next predict propagates from it. Unlike reset(x0),
     * this is for per-tick constraint projection, not re-initialization: the innovation, the
     * held input and the anchor stay.
     */
    constexpr void set_state(const ColVec<NX, T>& x_new) { x_ = stored(x_new); }

    /** @brief Overwrite entry @p i of the estimate, as state() reports it (absolute units); an index past the state changes nothing. */
    constexpr void set_state(size_t i, T value) {
        if (i < NX) {
            x_[i] = value - offset_of(i);
        }
    }

    /** @brief Clamp the disturbance estimate d̂ (absolute) into `lim`: its deviation moves, the anchor stays (the point has no d). */
    constexpr void limit_disturbance(const Bounds<ND, T>& lim)
        requires(ND > 0)
    {
        x_.template segment<ND>(NXE) = ColVec<ND, T>(lim.saturate(disturbance_estimate()) - anchor_.d);
    }

    /**
     * @brief Replace the innovation gain M: a new noise or new poles on the same model
     *
     * Refused (false, nothing changed) when an entry of @p M_new is not finite, and on a
     * `constexpr` design's Law<kRes, T>, whose M holds the design's nonzeros only, when @p M_new
     * needs a nonzero where the design's M is exactly 0 (a delay state's row: no reading reaches
     * it). Law<kRes, T> has no set_gains.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const Matrix<NX, NY, T>& M_new)
        requires(!Store::constant)
    {
        if (!detail::store_admits<typename Store::Gain>(M_new)) {
            return false;
        }
        M_ = typename Store::Gain(M_new);
        return true;
    }

    /**
     * @brief Install a redesign of the same shape: the model and the innovation gain of
     *        @p result, design::observer's of any kind (any scalar)
     *
     * For a plant re-identified, or a noise retuned, at run time. The estimate, the anchor and the
     * held input stay. Refused (false, nothing changed) for a failed or continuous design, an entry
     * that is not finite, and on a `constexpr` design's Law<kRes, T> a nonzero where its design has
     * an exact 0. An observer that was not valid() is valid after one it takes, and about a point
     * starts as the constructor starts it: the estimate at the point, the held input u_op.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename R>
        requires(!Store::constant && detail::observer_result_for<R, NX, NU, NY, ND, Store::about>)
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        if (!result.success || !damp::finite_positive(result.sys.Ts)) {
            return false;
        }
        const StateSpace<NX, NU, NY, T> model = plant_of(result.sys);
        const Matrix<NX, NY, T>         gain = result.M.template as<T>();
        if (!model_admits(model) || !detail::store_admits<typename Store::Gain>(gain)) {
            return false;
        }
        if constexpr (Store::point) {
            if (!take_point(result.operating_point.template as<T>())) { // the design's, on its model: the same plant's (observer_result_for)
                return false;                                           // the rest is untouched yet
            }
            if (!valid_) {
                x_ = ColVec<NX, T>{}; // an observer with no design before starts as the constructor starts it: at the point
                u_prev_ = start_input();
            }
        }
        sys_ = model_store(model);
        M_ = typename Store::Gain(gain);
        valid_ = true;
        return true;
    }

    /** @brief Forget the applied input (the point's u about one, as before any predict) and the last status; the estimate and its anchor are left in place. */
    constexpr void reset() {
        u_prev_ = start_input();
        last_status_ = UpdateStatus::ok;
    }

    /**
     * @brief Restart the estimate at @p x0 on the law's model and @p d0 on the disturbance (ND > 0),
     *        absolute as state_estimate() and disturbance_estimate() report them, and clear the
     *        innovation and the held input. The model, M and the anchor stay.
     */
    constexpr void reset(const ColVec<NXE, T>& x0, const ColVec<ND, T>& d0 = {}) {
        x_ = stored(detail::stacked(x0, d0));
        innov_ = ColVec<NY, T>{};
        u_prev_ = start_input();
        last_status_ = UpdateStatus::ok;
    }

private:
    template<size_t, size_t, size_t, typename, size_t, typename>
    friend class FixedGainObserver;

    using HeldInput = detail::maybe<Store::feedthrough, ColVec<NU, T>, detail::OffSlot::observer_input>; ///< The input the plant holds, where D reads it

    using HeldPoint = detail::HeldFilterPoint<Store, NXE, NU, NY, T>;                      ///< The operating point as the store holds it: members, or constants of the type whose zeros are no code
    using Point = detail::maybe<Store::point, HeldPoint, detail::OffSlot::observer_point>; ///< The operating point, where the design took one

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
            x_(i) += point_.x(i) - p.x(i); // the absolute estimate stays
        }
        point_ = HeldPoint(p);
        return true;
    }

    /** @brief What the stored entry @p i is a deviation from: the anchor's and the operating point's on the model before d, the anchor's d after (0 with neither). */
    [[nodiscard]] constexpr T offset_of(size_t i) const {
        T offset{0};
        if constexpr (ND > 0) {
            offset = (i < NXE) ? anchor_.x(i) : anchor_.d(i - NXE);
        }
        if constexpr (Store::point) {
            if (i < NXE) {
                offset += detail::dense_of(point_.x)(i, 0);
            }
        }
        return offset;
    }

    /** @brief An absolute state @p x_abs, [x; d], as the observer stores it: less the operating point's x about one, then less the anchor when ND > 0; itself with neither. */
    [[nodiscard]] constexpr ColVec<NX, T> stored(const ColVec<NX, T>& x_abs) const {
        if constexpr (!kDeviation) {
            return x_abs;
        } else {
            ColVec<NXE, T> from = detail::leading<NXE>(x_abs);
            if constexpr (Store::point) {
                from = detail::minus_column(from, point_.x);
            }
            ColVec<NX, T> out = x_abs;
            if constexpr (ND > 0) {
                out.template segment<NXE>(0) = ColVec<NXE, T>(from - anchor_.x);
                out.template segment<ND>(NXE) = ColVec<ND, T>(x_abs.template segment<ND>(NXE) - anchor_.d);
            } else {
                out = from;
            }
            return out;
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

    /** @brief The input the plant holds, for the feedthrough: 0 where the design's D is 0 and none is held. */
    [[nodiscard]] constexpr ColVec<NU, T> held_input() const {
        if constexpr (Store::feedthrough) {
            return u_prev_;
        } else {
            return ColVec<NU, T>{};
        }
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
     *        masked store both only when they fit its masks, which leaves the observer invalid
     *        otherwise and does not compile when constant-evaluated
     */
    template<typename U, size_t NW, size_t NV>
    constexpr void take(const StateSpace<NX, NU, NY, U, NW, NV>& sys, const Matrix<NX, NY, U>& M) {
        if constexpr (!Store::constant) {
            const StateSpace<NX, NU, NY, T> model = plant_of(sys);
            const Matrix<NX, NY, T>         gain = M.template as<T>();
            if constexpr (detail::is_pattern_matrix<typename Store::Gain>) {
                const bool fits = model_admits(model) && Store::Gain::fits(gain);
                if (valid_ && !fits && damp::is_constant_evaluated()) {
                    detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a matrix the Law's store has no place for
                }
                valid_ = valid_ && fits;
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

    struct Anchor {
        ColVec<NXE, T> x{};     ///< x_a: the steady-state target the estimate is relative to
        ColVec<NU, T>  u{};     ///< u_a: its input
        ColVec<ND, T>  d{};     ///< d_a: the disturbance it holds under
        ColVec<NXE, T> drift{}; ///< A x* + B u* − x*: the reference point's motion over a period (zero at a setpoint)
    };
    struct NoAnchor {};

    [[no_unique_address]] Store::Model                                    sys_{};                         ///< The observer's model, [x; d]
    [[no_unique_address]] Store::Gain                                     M_{};                           ///< The innovation gain (zero when !valid_)
    ColVec<NX, T>                                                         x_{};                           ///< Estimate as stored: a deviation from the operating point about one, and from the anchor when ND > 0
    ColVec<NY, T>                                                         innov_{};                       ///< The last innovation y − C x̂ − D u the update took
    [[no_unique_address]] HeldInput                                       u_prev_{initial_input()};       ///< The input the plant holds, for the feedthrough: none where the design's D is 0
    [[no_unique_address]] damp::conditional_t<(ND > 0), Anchor, NoAnchor> anchor_{};                      ///< The anchor of the deviations (ND > 0)
    [[no_unique_address]] Point                                           point_{};                       ///< The operating point the deviations are about (a design that took one)
    UpdateStatus                                                          last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    [[no_unique_address]] detail::Validity<Store::checked>                valid_{Store::constant};        ///< Built from a successful discrete design or model; always true, in no storage, on a `constexpr` design's Law and ::Tunable

    /** @brief A model without its noise inputs, in the observer's scalar. */
    template<typename U, size_t NW, size_t NV>
    [[nodiscard]] static constexpr StateSpace<NX, NU, NY, T> plant_of(const StateSpace<NX, NU, NY, U, NW, NV>& s) {
        return {.A = s.A.template as<T>(), .B = s.B.template as<T>(), .C = s.C.template as<T>(), .D = s.D.template as<T>(), .Ts = static_cast<T>(s.Ts)};
    }

    /** @brief Whether a gain runs: a successful design on a discrete model. Otherwise it does not compile when constant-evaluated (the error names the status). */
    template<typename U>
    [[nodiscard]] static constexpr bool usable(bool success, design::DesignStatus status, U Ts) {
        const bool ok = success && damp::finite_positive(Ts);
        if (!ok && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(success ? design::DesignStatus::invalid_sample_time : status); // constant-evaluated (constinit / constexpr): a failed or continuous design does not compile
        }
        return ok;
    }

    /** @brief An input in the observer's units: a deviation from the operating point's u, and from u_a when ND > 0. */
    [[nodiscard]] constexpr ColVec<NU, T> deviation(const ColVec<NU, T>& u) const {
        if constexpr (Store::point && ND > 0) {
            return ColVec<NU, T>(detail::formed(detail::minus_column(u, point_.u)) - anchor_.u);
        } else if constexpr (Store::point) {
            return detail::formed(detail::minus_column(u, point_.u)); // u − u_op first, as the reading's
        } else if constexpr (ND > 0) {
            return ColVec<NU, T>(u - anchor_.u);
        } else {
            return u;
        }
    }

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

    /**
     * @brief The innovation y − C x̂ − D u at @p xhat; with ND > 0 in deviations, the reading's from
     *        the anchor's first, y − C a − D u_a, a = [x_a; d_a] read in place, then less C x̂ + D (u − u_a):
     *        y and C a are the large terms, close, and their difference is formed before the small
     *        deviation's, as the deviation observer's precision asks. No D where the design's D is 0.
     */
    [[nodiscard]] constexpr ColVec<NY, T> innovation_at(const ColVec<NX, T>& xhat, const ColVec<NY, T>& y, const ColVec<NU, T>& u) const {
        ColVec<NY, T> innovation = y;
        if constexpr (Store::point) {
            innovation = detail::formed(detail::minus_column(innovation, point_.y)); // the reading's deviation from the point, first: the two large terms, which fast-math would regroup with C·x̂
        }
        if constexpr (ND > 0) {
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

    /** @brief The anchor moved to @p x_t under the current d̂: x̂'s leading entries by the anchor's change and its disturbance's to 0, each in one pass. */
    constexpr void move_anchor(const ColVec<NXE, T>& x_t)
        requires(ND > 0)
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
 * @brief An observer design's matrices in the runtime's scalar: what the stores of its
 *        Law<kRes, T> and Law<kRes, T>::Tunable take their structure from (their exact zeros) and,
 *        for the constant one, their values
 *
 * @tparam Res A design with static storage, `constexpr`: an observer's (ObserverResult, any kind)
 *             or a law's, its `.observer`
 * @tparam T   The runtime scalar
 */
template<const auto& Res, typename T>
struct ObserverMatrices {
    static constexpr auto design = Res.template as<T>(); ///< The design, in the runtime's scalar
    static constexpr auto filter = [] {
        if constexpr (requires { design.observer; }) {
            return design.observer;
        } else {
            return design;
        }
    }(); ///< The observer's half of it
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
    static constexpr auto       about = damp::remove_cvref_t<decltype(filter)>::kAbout; ///< The design's point parameter: false, or the plant the point is of
    static constexpr PointPlant plant = damp::remove_cvref_t<decltype(filter)>::kPlant; ///< The plant the point is of (zeros without one)
    static constexpr size_t     NX = decltype(kA)::rows();                              ///< States
    static constexpr size_t     NU = decltype(kB)::cols();                              ///< Inputs
    static constexpr size_t     NY = decltype(kC)::rows();                              ///< Outputs
    using Plant = StateSpace<NX, NU, NY, T>;                                            ///< The model as model() reports it

    /** @brief The operating point's columns: x on the model before d, u and y (empty without a point). */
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
 * @brief The store of the FixedGainObserver in a `constexpr` design's Law<kRes, T>::Tunable: the nonzeros of
 *        the design's A, B, C, D and M as members, every product masked by the design's zeros
 *
 * A chain of integrators, a block-diagonal plant, a delay state's row of A and M (no reading
 * reaches it), a measurement of a single state and a D = 0 are no code and no storage. set_gains(M) and
 * set_gains(res) replace the values within that structure.
 *
 * @tparam NXE The states before the disturbance
 */
template<const auto& Res, typename T, size_t NXE>
struct MaskedObserver : ObserverMatrices<Res, T> {
    using Matrices = ObserverMatrices<Res, T>; ///< The design's matrices
    static constexpr bool constant = false;    ///< The values are members
    static constexpr bool checked = true;      ///< The design was checked where the Law is declared: valid() is true

    /** @brief A, B, C and D on the design's nonzeros, and Ts, by the names the observer reads them under. */
    struct Model {
        [[no_unique_address]] MaskedOf<Matrices::kA> A{};  ///< A
        [[no_unique_address]] MaskedOf<Matrices::kB> B{};  ///< B
        [[no_unique_address]] MaskedOf<Matrices::kC> C{};  ///< C
        [[no_unique_address]] MaskedOf<Matrices::kD> D{};  ///< D
        T                                            Ts{}; ///< [s] The sample time

        constexpr Model() = default;

        /** @brief From a dense model that fits the masks (FixedGainObserver checks it first). */
        constexpr explicit Model(const Matrices::Plant& s) : A(s.A), B(s.B), C(s.C), D(s.D), Ts(s.Ts) {}

        /** @brief The model, dense. */
        [[nodiscard]] constexpr Matrices::Plant dense() const { return {.A = A.to_matrix(), .B = B.to_matrix(), .C = C.to_matrix(), .D = D.to_matrix(), .Ts = Ts}; }
    };
    using Gain = MaskedOf<Matrices::kM>; ///< M
    template<size_t N>
    using PointX = ColVec<N, T>;            ///< The point's x on the model before d: a member, which set_operating_point moves
    using PointU = ColVec<Matrices::NU, T>; ///< The point's u
    using PointY = ColVec<Matrices::NY, T>; ///< The point's y
};

/**
 * @brief The store of the FixedGainObserver in a `constexpr` design's Law<kRes, T>: the
 *        same structure, the nonzeros constants of the type
 *
 * @tparam NXE The states before the disturbance
 */
template<const auto& Res, typename T, size_t NXE>
struct ConstantObserver : ObserverMatrices<Res, T> {
    using Matrices = ObserverMatrices<Res, T>; ///< The design's matrices
    static constexpr bool constant = true;     ///< The matrices are constants of the type
    static constexpr bool checked = true;      ///< The design was checked where the Law is declared: valid() is true

    /** @brief A, B, C and D, by the names the observer reads them under. */
    struct Model {
        static constexpr ConstantMasked<Matrices::kA> A{}; ///< A
        static constexpr ConstantMasked<Matrices::kB> B{}; ///< B
        static constexpr ConstantMasked<Matrices::kC> C{}; ///< C
        static constexpr ConstantMasked<Matrices::kD> D{}; ///< D
    };
    using Gain = ConstantMasked<Matrices::kM>; ///< M
    template<size_t>
    using PointX = ConstantMasked<Matrices::kPointX>; ///< The point's x on the model before d: constants of the type, its zeros no code
    using PointU = ConstantMasked<Matrices::kPointU>; ///< The point's u
    using PointY = ConstantMasked<Matrices::kPointY>; ///< The point's y

    static constexpr Matrices::Plant model{.A = Matrices::kA, .B = Matrices::kB, .C = Matrices::kC, .D = Matrices::kD, .Ts = Matrices::filter.sys.Ts}; ///< What model() reads
};

/** @brief The runtime an observer design runs as: none for anything else. */
template<const auto& Res, typename T, typename R = detail::design_t<Res>>
struct observer_runtime {};

/** @brief design::observer, any kind: the observer and its disturbance, on dense members or on the design's nonzeros. */
template<const auto& Res, typename T, size_t NX, size_t NU, size_t NY, typename U, size_t NW, size_t NV, size_t ND, typename Spec, auto OP>
struct observer_runtime<Res, T, design::ObserverResult<NX, NU, NY, U, NW, NV, ND, Spec, OP>> {
    using type = FixedGainObserver<NX, NU, NY, T, ND, HeldObserver<NX, NU, NY, T, OP>>;           ///< On dense members
    using masked = FixedGainObserver<NX, NU, NY, T, ND, MaskedObserver<Res, T, NX - ND>>;         ///< On the design's nonzeros, as members
    using on_constants = FixedGainObserver<NX, NU, NY, T, ND, ConstantObserver<Res, T, NX - ND>>; ///< On the design's nonzeros, as constants of the type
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
template<const auto& Res, typename T, bool OnConstants, typename R = detail::design_t<Res>>
struct recursive_filter_of {};

/**
 * @brief design::observer of a gain placed or given: Recursive names NoRecursiveFilter, which does
 *        not compile where it is used, so `Law<kRes, T>::Recursive` says why rather than that it is
 *        missing. A test of whether a design has the recursive filter reads its kind
 *        (ObserverResult::kKalman), since the name is there for every kind.
 */
template<const auto& Res, typename T, bool OnConstants, size_t NX, size_t NU, size_t NY, typename U, size_t NW, size_t NV, size_t ND, typename Spec, auto OP>
struct recursive_filter_of<Res, T, OnConstants, design::ObserverResult<NX, NU, NY, U, NW, NV, ND, Spec, OP>> {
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
template<const auto& Res, typename T, bool OnConstants, size_t NX, size_t NU, size_t NY, typename U, size_t NW, size_t NV, size_t ND, auto OP>
struct recursive_filter_of<Res, T, OnConstants, design::KalmanResult<NX, NU, NY, U, NW, NV, ND, OP>> {
    /** @brief The recursive filter of the same design, about its operating point where it took one: P propagates every tick, from the design's steady state on constants. */
    using Recursive = damp::conditional_t<OnConstants, KalmanFilter<NX, NU, NY, T, NW, NV, ND, ConstantKalman<Res, T>>, KalmanFilter<NX, NU, NY, T, NW, NV, ND, HeldKalman<NX, NU, NY, T, NW, NV, OP>>>;
};

/** @brief An observer design: a result that has a runtime in observer_runtime. */
template<const auto& Res, typename T>
concept observer_design = requires { typename observer_runtime<Res, T>::type; };

/** @brief Law<kRes, T> of a `constexpr` observer design, its base: the observer on the design's constants, and its recursive filter. */
template<const auto& Res, typename T>
struct ConstantObserverLaw : ConstantLaw<Res, typename observer_runtime<Res, T>::on_constants>, recursive_filter_of<Res, T, true> {
    using ConstantLaw<Res, typename observer_runtime<Res, T>::on_constants>::operator=;
};

/** @brief Law<kRes, T>::Tunable of a `constexpr` observer design: the observer on the design's nonzeros as members, and its recursive filter. */
template<const auto& Res, typename T>
struct TunableObserverLaw : TunableLaw<Res, typename observer_runtime<Res, T>::masked>, recursive_filter_of<Res, T, true> {
    using TunableLaw<Res, typename observer_runtime<Res, T>::masked>::operator=;
};

} // namespace detail

/**
 * @brief Law<kRes, T> of an observer design (design::observer, design::kalman) made at start-up: refused where it is constructed, with a message
 *        that names `Law<kRes, T>::Dense`, the runtime it runs as
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`. Its `::Recursive` is the KalmanFilter on members.
 */
template<const auto& Res, typename T>
    requires detail::observer_design<Res, T>
struct Law<Res, T> : detail::StartUpLaw<Res, typename detail::observer_runtime<Res, T>::type>, detail::recursive_filter_of<Res, T, false> {};

/**
 * @brief Law<kRes, T> of a `constexpr` observer design: the FixedGainObserver on the nonzeros of the
 *        design's A, B, C, D and M, as constants of the type
 *
 * Every product is masked by the design's zeros, so a zero is no code and no storage under any
 * floating-point flags, and the nonzeros are in flash, folded into the tick: no RAM for them and no
 * set_gains. A failed or continuous design does not compile wherever the Law is declared, and
 * nothing is assigned to it.
 *
 * Beside it, `Law<kRes, T>::Tunable` holds the same nonzeros as members, which set_gains(M) and
 * set_gains(res) retune within that structure, refused (false, nothing changed) for a nonzero where
 * the design has an exact 0 or an entry that is not finite; and `Law<kRes, T>::Dense` is the
 * FixedGainObserver on dense members, which any design of the shape fits. On a design with a
 * KalmanNoise (design::kalman's), `Law<kRes, T>::Recursive` (and `::Tunable::Recursive`) is the
 * KalmanFilter of the same model and noise, on the design's constants; on a gain placed or given it
 * does not compile, and says why (detail::NoRecursiveFilter). The name is there for every kind, so
 * `requires { typename Law<kRes, T>::Recursive; }` is true on any: a test of the kind reads
 * `decltype(kRes)::kKalman`.
 */
template<const auto& Res, typename T>
    requires(detail::observer_design<Res, T> && detail::constant_design<Res>)
struct Law<Res, T> : detail::ConstantObserverLaw<Res, T> {
    using Tunable = detail::TunableObserverLaw<Res, T>;   ///< The same structure, its values members: set_gains and set_limits within it
    using Dense = detail::observer_runtime<Res, T>::type; ///< The observer on dense members: the type of a member a redesign assigns

    static_assert(detail::constant_design_runs<Res.success, Res.status, (Res.sys.Ts > 0)>()); // a failed or continuous design does not compile: the error names its status

    using detail::ConstantObserverLaw<Res, T>::operator=;
};

/** @brief Deduce the runtime from its design, any kind, keeping the result's scalar and disturbance states: FixedGainObserver obs{design::observer(sys, spec)}; */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Spec, auto OP>
FixedGainObserver(const design::ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec, OP>&) -> FixedGainObserver<NX, NU, NY, T, ND, detail::HeldObserver<NX, NU, NY, T, OP>>;

/** @brief From the model and an innovation gain: FixedGainObserver obs{sys, M}; */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>&, const Matrix<NX, NY, T>&) -> FixedGainObserver<NX, NU, NY, T>;

/** @brief From the model, an innovation gain and the initial estimate: FixedGainObserver obs{sys, M, x0}; */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>&, const Matrix<NX, NY, T>&, const ColVec<NX, T>&) -> FixedGainObserver<NX, NU, NY, T>;

} // namespace damp
