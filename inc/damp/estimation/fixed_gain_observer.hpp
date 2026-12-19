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
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/kalman_filter.hpp"   // design::ObserverResult, the designs the observer runs; KalmanFilter, Law<kRes, T>::Recursive
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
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
    observer_box_about,      ///< FixedGainObserver's box on d̂ less the anchor's d, which each update clamps into (no disturbance model, a law's observer, or a design that bounds none)
    observer_whitener,       ///< FixedGainObserver's whitener of the innovation (a gain placed or given, or a law's observer)
    observer_reading,        ///< FixedGainObserver's record of the reading nis() reads (as observer_whitener)
    observer_rejected,       ///< FixedGainObserver's NIS of the reading a gate rejected (as observer_whitener)
    observer_start,          ///< FixedGainObserver's x̂₀, which reset() returns to (a Law's, whose x̂₀ is a constant of the type)
    observer_start_absolute, ///< FixedGainObserver's record that x̂₀ is an InitialEstimate's, which set_operating_point leaves where it is (an observer about no point, or on constants)
};

/** @brief What a FixedGainObserver on members holds beyond its model, its gain, and its start: each part a bit (detail/parts.hpp). */
enum class ObserverParts : uint8_t {
    none = 0,           ///< The model, the gain, and the start alone
    box = 1U << 0,      ///< Its own box on d̂, which it clamps into (a law's observer leaves the box to the law; moot without disturbance states)
    whitener = 1U << 1, ///< The whitener of a Kalman design's innovation covariance, for nis() and an InnovationGate
};

/** @brief ObserverParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<ObserverParts> = true;

/** @brief The reading a FixedGainObserver's nis() reads: none since it was built or reset, the last one taken (its innovation()), or one a gate rejected (its NIS kept). */
enum class WeighedReading : uint8_t {
    none,     ///< No reading taken or rejected since the observer was built or reset: nis() and log_likelihood() are 0
    taken,    ///< The last reading taken or rejected was taken: nis() whitens innovation()
    rejected, ///< The last reading taken or rejected was rejected by a gate: nis() is the NIS it failed with
};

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
 *        time (Law<kRes, T>::Dense's), and with @p Point the operating point it runs about, members
 *
 * @tparam Point  The point parameter: `false` for an observer about none, else the PointPlant the
 *                point is of, as the design's type names it (design::ObserverResult)
 * @tparam Parts  What it holds beyond the model, the gain, and the start x̂₀, which a store on members always holds:
 *                its own box on d̂, and a Kalman design's whitener (ObserverParts)
 */
template<size_t NX, size_t NU, size_t NY, typename T, auto Point = false, ObserverParts Parts = ObserverParts::box>
struct HeldObserver {
    static constexpr bool          constant = false;                             ///< The matrices are members
    static constexpr bool          point = about_point<Point>;                   ///< The observer runs about an operating point, held as members
    static constexpr auto          about = Point;                                ///< The point parameter itself
    static constexpr PointPlant    plant = plant_about<Point>();                 ///< The plant the point is of (zeros without one)
    static constexpr Checked       checked = Checked::at_run_time;               ///< The design is checked at run time: valid() reports it
    static constexpr bool          feedthrough = true;                           ///< D is held, any value: the observer holds the input for it
    static constexpr bool          disturbance_limited = true;                   ///< A law on it holds a box on d̂, unbounded by default (set_limits)
    static constexpr ObserverParts parts = Parts;                                ///< What it holds beyond the model, the gain, and the start
    static constexpr bool          boxed = has(Parts, ObserverParts::box);       ///< The observer holds a box on d̂, unbounded by default (set_limits), and clamps into it
    static constexpr bool          fitted = has(Parts, ObserverParts::whitener); ///< The observer holds the whitener W, for nis() and an InnovationGate
    using Model = StateSpace<NX, NU, NY, T>;                                     ///< A, B, C, D, and Ts
    using Gain = Matrix<NX, NY, T>;                                              ///< M
    using Whitener = Matrix<NY, NY, T>;                                          ///< W
    template<size_t NXE>
    using PointX = ColVec<NXE, T>; ///< The point's x, on the model before d
    using PointU = ColVec<NU, T>;  ///< The point's u
    using PointY = ColVec<NY, T>;  ///< The point's y
};

/** @brief Whether @p R is a design whose model and gain a FixedGainObserver of these sizes runs, about the point parameter @p About (none, or a point of the same plant): none but an ObserverResult. */
template<typename R, size_t NX, size_t NU, size_t NY, size_t ND, auto About>
inline constexpr bool observer_result_for = false;

/** @brief design::observer's of its sizes, any kind, about a point of the observer's plant where it runs about one: its disturbance states, or any on an absolute observer (ND = 0). */
template<size_t NX, size_t NU, size_t NY, size_t ND, auto About, typename U, size_t NW, size_t NV, size_t NDR, typename Spec, auto OP, FilterStart S>
inline constexpr bool observer_result_for<design::ObserverResult<NX, NU, NY, U, NW, NV, NDR, Spec, OP, S>, NX, NU, NY, ND, About> = (ND == 0 || NDR == ND) && same_about<OP, About>();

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
 * plant is from zero. A law moves the anchor to its target (`anchor`), and everything the observer reports
 * is absolute. A DisturbanceLimits among the design's options bounds d: each update taken clamps it into the
 * box, which `limits()` reads and `set_limits(lim)` moves (design::ObserverLimits). `limit_disturbance(lim)`
 * clamps d once, into the box given.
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
 * @tparam NX    States of the observer: the model's, then the ND disturbance states.
 * @tparam NU    Inputs of the model, a measured disturbance's after u.
 * @tparam NY    Outputs of the model.
 * @tparam T     Scalar type (default: float).
 * @tparam ND    Disturbance states among the NX, last (default: 0).
 * @tparam Store Where the model and the gain are stored: members by default. `Law<kRes, T>` names the type that holds them as constants.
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

    /** @brief Constructs an observer with no design, which is not `valid()` until it is assigned one; a `Law<kRes, T>` is valid. */
    constexpr FixedGainObserver() = default;

    /**
     * @brief Constructs the observer from its design, in any scalar, at the design's start.
     *
     * The estimate starts from the design's InitialEstimate, else 0, or the point on a design about one, and
     * reset() returns there. A design with a disturbance
     * model gives an observer of its ND disturbance states, or, on an observer declared with ND = 0, states
     * like any other. A failed design does not compile when constant-evaluated, and the error names its
     * status. At run time `valid()` is false and the gain is 0.
     *
     * @param result The design, from `design::kalman` or `design::observer`.
     */
    template<typename U, size_t NW, size_t NV, size_t NDR, typename Spec, auto OP, detail::FilterStart S>
    constexpr FixedGainObserver(const design::ObserverResult<NX, NU, NY, U, NW, NV, NDR, Spec, OP, S>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(usable(result.success, result.status, result.sys.Ts)) {
        static_assert(ND == 0 || NDR == ND, "The anchor's disturbance states are the design's.");
        if constexpr (kStartHeld) {
            x0_ = detail::start_estimate_of(result).template as<T>();
        }
        if constexpr (kStartMoves) {
            start_absolute_ = has(S, detail::FilterStart::estimate);
        }
        x_ = start_estimate(); // the anchor is 0
        static_assert(detail::same_about<OP, Store::about>(), "This observer runs about a point exactly when its design took one, of the same plant: let it deduce, FixedGainObserver obs{res}, or name Law<kRes, T>.");
        static_assert(!Store::fitted || design::ObserverResult<NX, NU, NY, U, NW, NV, NDR, Spec, OP>::kKalman, "An observer that reports the NIS runs a Kalman design, whose noise gives the innovation's covariance: let it deduce, FixedGainObserver obs{res}.");
        take(result.sys, result.M);
        if constexpr (Store::point && !Store::constant) {
            point_ = HeldPoint(result.operating_point.template as<T>());
            u_prev_ = start_input(); // the input held before any predict: the point's
        }
        if constexpr (kBoxHeld && NDR == ND) {
            const auto box = result.limits.disturbance.template as<T>();
            if (box.valid()) {
                box_ = box; // a design's box is one; a result filled by hand keeps the unbounded one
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
     *
     * The estimate starts from 0, and reset() returns there: give the start as a third argument,
     * `FixedGainObserver{sys, M, x0}`, or `reset(x0)` starts it elsewhere.
     */
    template<size_t NW, size_t NV>
        requires(!Store::constant)
    constexpr FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>& model, const Matrix<NX, NY, T>& M)
        : valid_(usable(true, design::DesignStatus::ok, model.Ts)) {
        take(model, M);
    }

    /**
     * @brief Constructs the observer from a discrete model, an innovation gain of your own, and the estimate it
     *        starts from and reset() returns to.
     *
     * As the constructor without @p x0, which starts from 0, and as `KalmanFilter{sys, noise, x0, P0}` holds its
     * start.
     *
     * @param model The discrete model.
     * @param M     The innovation gain, x̂ ← x̂ + M·(y − C·x̂ − D·u).
     * @param x0    The estimate the observer starts from and reset() returns to.
     */
    template<size_t NW, size_t NV>
        requires(!Store::constant && !Store::point && ND == 0)
    constexpr FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>& model, const Matrix<NX, NY, T>& M, const ColVec<NX, T>& x0)
        : FixedGainObserver(model, M) {
        x0_ = x0;
        x_ = x0;
    }

    /** @brief Constructs the same observer, with its state, in another scalar, or from a Law<kRes, T> onto members. */
    template<typename U, typename S>
        requires(damp::is_same_v<Store, detail::HeldObserver<NX, NU, NY, T, S::about, Store::parts>> && (!Store::fitted || S::fitted))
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
        if constexpr (kStartHeld) {
            x0_ = other.start_estimate().template as<T>();
        }
        if constexpr (kStartMoves) {
            start_absolute_ = other.start_is_absolute();
        }
        if constexpr (ND > 0) {
            anchor_.x = other.anchor_.x.template as<T>();
            anchor_.u = other.anchor_.u.template as<T>();
            anchor_.d = other.anchor_.d.template as<T>();
            anchor_.drift = other.anchor_.drift.template as<T>();
        }
        if constexpr (kBoxHeld) {
            box_ = other.limits().disturbance.template as<T>();
        }
        shift_box();
        if constexpr (kFitted) {
            W_ = detail::dense_of(other.W_).template as<T>();
            weighed_ = other.weighed_;
            rejected_nis_ = static_cast<T>(other.rejected_nis_);
        }
    }

    /**
     * @brief Propagates the estimate over one period with the input the plant receives over it.
     *
     * The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is
     * refused until a `reset(x0)`. Check it first, with damp::isfinite, where it can be.
     *
     * @param u_applied The input applied, with a measured disturbance after it.
     */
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

    /**
     * @brief Corrects the estimate with a reading, whose feedthrough takes the input of the last predict.
     *
     * A reading that is not finite, or any reading on an observer that is not valid(), is refused: the estimate
     * and the innovation stay as they were, and `last_status()` says so.
     *
     * @param y The reading.
     */
    constexpr void update(const ColVec<NY, T>& y) { correct(y, held_input(), detail::NoGate{}); }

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
    constexpr void update(const ColVec<NY, T>& y, const InnovationGate<T>& gate)
        requires(Store::fitted)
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
    constexpr void update(const ColVec<NY, T>& y, const ColVec<NU, T>& u) { correct(y, u, detail::NoGate{}); }

    /**
     * @brief Corrects the estimate with a reading, whose feedthrough takes the input you give, unless its NIS
     *        passes the gate's threshold.
     *
     * @param y    The reading.
     * @param u    The input the plant holds when the reading is taken.
     * @param gate The largest NIS taken, a χ² quantile for NY entries.
     */
    constexpr void update(const ColVec<NY, T>& y, const ColVec<NU, T>& u, const InnovationGate<T>& gate)
        requires(Store::fitted)
    {
        correct(y, u, gate);
    }

    static constexpr bool kDeviation = Store::point || ND > 0;                             ///< The stored state is a deviation: from the operating point, and from the anchor
    using Estimate = damp::conditional_t<kDeviation, ColVec<NX, T>, const ColVec<NX, T>&>; ///< What step() and state() return: the estimate the observer holds, by const reference, or where it stores a deviation the absolute estimate, formed on the call

    /**
     * @brief Runs one tick: predicts with the last input, then corrects with the reading.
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
        requires(ND > 0)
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

    /**
     * @brief Returns the estimate of the observer's states, the ND disturbance states last, in absolute units.
     *
     * With an operating point or a disturbance model it is formed on the call and returned by value.
     * Otherwise it is returned by reference.
     *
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

    /** @brief Returns the estimate of the model's states, without the ND disturbance states, in absolute units. */
    constexpr ColVec<NXE, T> state_estimate() const {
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
            return take_point(detail::filter_point<NXE, NU>(op.template as<T>(), Store::plant));
        }
    }

    /** @brief Returns the estimate of the disturbance, with no entries when ND = 0. */
    constexpr ColVec<ND, T> disturbance_estimate() const {
        ColVec<ND, T> d{};
        if constexpr (ND > 0) {
            d = x_.template segment<ND>(NXE);
            d += anchor_.d;
        }
        return d;
    }

    /** @brief Returns the anchor's state, absolute about an operating point (with a disturbance model). */
    [[nodiscard]] constexpr decltype(auto) anchor_state() const
        requires(ND > 0)
    {
        if constexpr (Store::point) {
            return detail::plus_column(anchor_.x, point_.x);
        } else {
            return (anchor_.x);
        }
    }

    /** @brief Returns the anchor's input, absolute about an operating point (with a disturbance model). */
    [[nodiscard]] constexpr decltype(auto) anchor_input() const
        requires(ND > 0)
    {
        if constexpr (Store::point) {
            return detail::plus_column(anchor_.u, point_.u);
        } else {
            return (anchor_.u);
        }
    }

    /** @brief Returns the anchor's disturbance (with a disturbance model). */
    [[nodiscard]] constexpr const ColVec<ND, T>& anchor_disturbance() const
        requires(ND > 0)
    {
        return anchor_.d;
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

    /** @brief Returns the innovation gain M in force (MATLAB®'s Mx), dense. The predictor gain is A·M. */
    constexpr Matrix<NX, NY, T> gains() const { return detail::dense_of(M_); }

    /**
     * @brief Returns the innovation y − C·x̂ − D·u of the last reading that was taken.
     *
     * It is 0 before the first, and a refused reading leaves it as it was.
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
        requires(Store::fitted)
    {
        if (weighed_ == detail::WeighedReading::rejected) {
            return rejected_nis_;
        }
        return (weighed_ == detail::WeighedReading::taken) ? nis_of(innov_) : T{0};
    }

    /** @brief Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π) (0 before any reading), formed on the call. */
    [[nodiscard]] constexpr T log_likelihood() const
        requires(Store::fitted)
    {
        if (weighed_ == detail::WeighedReading::none) {
            return T{0};
        }
        const auto& W = detail::dense_of(W_);
        T           inv_spread{1}; // 1/√det S, the product of W's diagonal
        for (size_t i = 0; i < NY; ++i) {
            inv_spread *= W(i, i);
        }
        return detail::InnovationFit<T>{.nis = nis(), .inv_spread = inv_spread, .entries = static_cast<T>(NY)}.log_likelihood();
    }

    /** @brief Returns the box the disturbance estimate is clamped into after each update: the design's DisturbanceLimits, or the last set_limits. */
    [[nodiscard]] constexpr design::ObserverLimits<ND, T> limits() const { return {held_box()}; }

    /**
     * @brief Moves the box the disturbance estimate is clamped into after each update.
     *
     * The estimate is clamped at the next update taken. On a `constexpr` design's Law the box is a constant of the
     * type, and this does not compile.
     *
     * @param lim The new limits: read `limits()`, change an end, and pass it back.
     * @return True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf or a lower
     *         end above its upper one, and for a box that bounds something where the observer holds none: one
     *         without disturbance states, and a `constexpr` design's ::Tunable whose design gave no
     *         DisturbanceLimits.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::ObserverLimits<ND, T>& lim)
        requires(!Store::constant)
    {
        if (!lim.disturbance.valid() || (!kBoxHeld && detail::bounds_anything(lim.disturbance))) {
            return false;
        }
        if constexpr (kBoxHeld) {
            box_ = Bounds<ND, T>(lim.disturbance);
        }
        shift_box();
        return true;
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
     */
    constexpr void set_state(const ColVec<NX, T>& x_new) { x_ = stored(x_new); }

    /** @brief Overwrites entry `i` of the estimate, as `state()` reports it. An index past the state changes nothing. */
    constexpr void set_state(size_t i, T value) {
        if (i < NX) {
            x_[i] = value - offset_of(i);
        }
    }

    /**
     * @brief Clamps the disturbance estimate into `lim`, with the anchor kept (with a disturbance model).
     *
     * The box is shifted by the anchor's d here, and the stored deviation clamped into it: an estimate inside
     * the box is left as it is, to the bit.
     */
    constexpr void limit_disturbance(const Bounds<ND, T>& lim)
        requires(ND > 0)
    {
        clamp_disturbance(detail::bounds_less(lim, anchor_.d));
    }

    /**
     * @brief Replaces the innovation gain, such as one for another noise or other poles on the same model.
     *
     * The estimate stays. `Law<kRes, T>` has no `set_gains`, since its gain is a constant of the type. An
     * observer that reports the NIS refuses every gain: the innovation covariance S = C P Cᵀ + H R Hᵀ it whitens
     * readings with depends on the gain through P, so a gain of its own would leave nis() and a gate reading the
     * old design's S. Install a redesign with `set_gains(res)`, which brings its S.
     *
     * @param M_new The innovation gain.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite, on an
     *         observer of a Kalman design (one that reports the NIS), and, on a `constexpr` design's `::Tunable`,
     *         for a nonzero where the design's gain is exactly 0 (such as the row of a delay state).
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const Matrix<NX, NY, T>& M_new)
        requires(!Store::constant)
    {
        if (kFitted || !detail::store_admits<typename Store::Gain>(M_new)) {
            return false; // a Kalman design's S follows its gain: set_gains(res)
        }
        M_ = typename Store::Gain(M_new);
        return true;
    }

    /**
     * @brief Installs another design of the same sizes, in any scalar, with its model and its gain.
     *
     * Use it for a plant identified again or a noise tuned again at run time. The estimate, the anchor, and the
     * last input stay. The design's model is of its own sample time, so from then on the observer runs at that
     * one. An observer that was not valid() starts on the design, as the constructor does.
     *
     * On an observer that reports the NIS, the design is of the Kalman kind, and its noise and covariance give
     * the NIS from then on. The box on the disturbance estimate stays: `set_limits` moves it.
     *
     * @param result The design, from `design::kalman` or `design::observer`.
     * @return True when it is in force. False, with nothing changed, for a failed design, an entry that is not
     *         finite, and, on a `constexpr` design's `::Tunable`, for a nonzero where its design has an exact 0.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename R>
        requires(!Store::constant && detail::observer_result_for<R, NX, NU, NY, ND, Store::about> && (!Store::fitted || R::kKalman))
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        if (!result.success || !damp::finite_positive(result.sys.Ts)) {
            return false;
        }
        const StateSpace<NX, NU, NY, T> model = plant_of(result.sys);
        const Matrix<NX, NY, T>         gain = result.M.template as<T>();
        if (!model_admits(model) || !detail::store_admits<typename Store::Gain>(gain)) {
            return false;
        }
        const auto W = whitener_of(result); // formed, not installed: take_point may still refuse
        if (!W) {
            return false;
        }
        if constexpr (Store::point) {
            if (!take_point(result.operating_point.template as<T>())) { // the design's, on its model: the same plant's (observer_result_for)
                return false;                                           // the last check: nothing is installed before it
            }
            if (!valid_) {
                u_prev_ = start_input(); // an observer with no design before starts as the constructor starts it: at the point
            }
        }
        if constexpr (kFitted) {
            W_ = *W;
        }
        if constexpr (kStartHeld) {
            x0_ = detail::start_estimate_of(result).template as<T>(); // the redesign's x̂₀, which reset() returns to
        }
        if constexpr (kStartMoves) {
            start_absolute_ = has(R::kStart, detail::FilterStart::estimate);
        }
        if (!valid_) {
            x_ = start_estimate(); // an observer with no design before starts as the constructor starts it, its anchor 0
        }
        sys_ = model_store(model);
        M_ = typename Store::Gain(gain);
        valid_ = true;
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
        if constexpr (ND > 0) {
            x_ = ColVec<NX, T>(start_estimate() - detail::stacked(anchor_.x, anchor_.d));
        } else {
            x_ = start_estimate();
        }
        innov_ = ColVec<NY, T>{};
        u_prev_ = start_input();
        last_status_ = UpdateStatus::ok;
        forget_nis();
    }

    /**
     * @brief Restarts the observer from an estimate, with the model, the gain, the anchor, and the start kept.
     *
     * The last input, the innovation and the last status are forgotten. A later reset() returns to the
     * design's start, not to this one.
     *
     * @param x0 The estimate of the model's states, as `state_estimate()` reports it.
     * @param d0 The estimate of the disturbance, as `disturbance_estimate()` reports it (default: 0).
     */
    constexpr void reset(const ColVec<NXE, T>& x0, const ColVec<ND, T>& d0 = {}) {
        x_ = stored(detail::stacked(x0, d0));
        innov_ = ColVec<NY, T>{};
        u_prev_ = start_input();
        last_status_ = UpdateStatus::ok;
        forget_nis();
    }

private:
    template<size_t, size_t, size_t, typename, size_t, typename>
    friend class FixedGainObserver;

    friend struct detail::Access; // a law reads the stored deviation, and a target anchors on its move from the point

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
        requires(ND > 0)
    {
        move_anchor(x_move); // the deviation by the anchor's change, in one pass
        anchor_.u = u_move;
        anchor_.drift = ColVec<NXE, T>((detail::leading_times<NXE, NXE>(sys_.A, x_ref) + detail::leading_times<NXE, NU>(sys_.B, u_ref)) - x_ref);
    }

    /**
     * @brief Returns the estimate as the observer stores it, a deviation from the operating point and from the
     *        anchor where it has them.
     *
     * It is for a law that runs on the deviation. Read `state()`, `state_estimate()`, or
     * `disturbance_estimate()` instead, which are absolute.
     */
    [[nodiscard]] constexpr const ColVec<NX, T>& at_command() const { return x_; }


    using HeldInput = detail::maybe<Store::feedthrough, ColVec<NU, T>, detail::ObserverSlot::observer_input>; ///< The input the plant holds, where D reads it

    static constexpr bool kBoxed = (ND > 0) && Store::boxed;     ///< d̂ is clamped into the observer's own box after each update taken
    static constexpr bool kBoxHeld = kBoxed && !Store::constant; ///< The box is a member, which set_limits moves
    static constexpr bool kFitted = Store::fitted;               ///< The whitener of a Kalman design's innovation covariance is held: nis() and a gate

    using Box = detail::maybe<kBoxHeld, Bounds<ND, T>, detail::ObserverSlot::observer_box>;                     ///< The box on d̂, where held as a member
    using BoxAbout = detail::maybe<kBoxed, Bounds<ND, T>, detail::ObserverSlot::observer_box_about>;            ///< The box on d̂ less the anchor's d, which each update clamps the stored deviation into
    using Whitener = detail::maybe<kFitted, typename Store::Whitener, detail::ObserverSlot::observer_whitener>; ///< W: a member, or constants of the type
    using Weighed = detail::maybe<kFitted, detail::WeighedReading, detail::ObserverSlot::observer_reading>;     ///< The reading nis() reads
    using RejectedNis = detail::maybe<kFitted, T, detail::ObserverSlot::observer_rejected>;                     ///< The NIS of the reading a gate rejected
    static constexpr bool kStartHeld = !Store::constant;                                                        ///< x̂₀ is a member, on every store but a Law's constants
    using Start = detail::maybe<kStartHeld, ColVec<NX, T>, detail::ObserverSlot::observer_start>;               ///< x̂₀ as stored, where a member
    static constexpr bool kStartMoves = kStartHeld && Store::point;                                             ///< The point moves under x̂₀: an InitialEstimate's stays absolute, and the point itself is the start without one
    using StartAbsolute = detail::maybe<kStartMoves, bool, detail::ObserverSlot::observer_start_absolute>;      ///< Whether x̂₀ is an InitialEstimate's, where the point moves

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
    [[nodiscard]] constexpr ColVec<NX, T> start_estimate() const {
        if constexpr (kStartHeld) {
            return x0_;
        } else {
            return Store::kX0;
        }
    }

    /** @brief The box on d̂ in force: the member, a `constexpr` design's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<ND, T> held_box() const {
        if constexpr (kBoxHeld) {
            return box_;
        } else if constexpr (kBoxed) {
            return Store::design.limits.disturbance;
        } else {
            return Bounds<ND, T>{};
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
            const Matrix<NY, NY, T> Wt = W->template as<T>();
            if (!detail::store_admits<typename Store::Whitener>(Wt)) {
                return damp::nullopt; // not finite in T, or off a masked store's pattern
            }
            return Whitener(Wt);
        } else {
            static_cast<void>(result);
            return Whitener{};
        }
    }

    /** @brief ‖W ν‖², the NIS of the innovation @p nu: W a member, or constants of the type whose zeros are no code. */
    [[nodiscard]] constexpr T nis_of(const ColVec<NY, T>& nu) const {
        const ColVec<NY, T> whitened = W_ * nu;
        T                   nis{0};
        for (size_t i = 0; i < NY; ++i) {
            nis += whitened[i] * whitened[i];
        }
        return nis;
    }

    /** @brief nis() and log_likelihood() to 0, as before any reading. */
    constexpr void forget_nis() {
        if constexpr (kFitted) {
            weighed_ = detail::WeighedReading::none;
            rejected_nis_ = T{0};
        }
    }

    /**
     * @brief The box on d̂ in force, less the anchor's d (bounds_less), into the box each update clamps the
     *        stored deviation into: where the box or the anchor is set, never on the tick
     */
    constexpr void shift_box() {
        if constexpr (kBoxed) {
            box_about_ = detail::bounds_less(held_box(), anchor_.d);
        }
    }

    /** @brief The stored deviation of d̂ clamped into @p about, a box less the anchor's d: an estimate inside it is not touched. */
    constexpr void clamp_disturbance(const Bounds<ND, T>& about)
        requires(ND > 0)
    {
        x_.template segment<ND>(NXE) = about.saturate(ColVec<ND, T>(x_.template segment<ND>(NXE)));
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
            if constexpr (kGated) {
                const T nis = nis_of(innovation);
                if (!(nis <= gate.max_nis)) {
                    rejected_nis_ = nis;
                    weighed_ = detail::WeighedReading::rejected;
                    last_status_ = UpdateStatus::rejected; // nothing of the estimate written
                    return;
                }
            }
            innov_ = innovation;
            xhat += M_ * innovation;
            last_status_ = UpdateStatus::ok;
            if constexpr (kFitted) {
                weighed_ = detail::WeighedReading::taken; // the byte beside last_status_, which the compiler may store with it
            }
        }
        if constexpr (kBoxed) {
            clamp_disturbance(box_about_); // after the fence, on the estimate it wrote back
        }
    }

    using HeldPoint = detail::HeldFilterPoint<Store, NXE, NU, NY, T>;                           ///< The operating point as the store holds it: members, or constants of the type whose zeros are no code
    using Point = detail::maybe<Store::point, HeldPoint, detail::ObserverSlot::observer_point>; ///< The operating point, where the design took one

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
        if (start_absolute_) {
            for (size_t i = 0; i < NXE; ++i) {
                x0_(i) += point_.x(i) - p.x(i); // and so does an InitialEstimate's x̂₀, which reset() returns to; without one the start is the point
            }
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
    constexpr ColVec<NX, T> stored(const ColVec<NX, T>& x_abs) const {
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
    constexpr ColVec<NU, T> held_input() const {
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
     *        masked store both only when they fit its masks. An entry that is not finite, or one off
     *        the masks, leaves the observer invalid and does not compile when constant-evaluated
     */
    template<typename U, size_t NW, size_t NV>
    constexpr void take(const StateSpace<NX, NU, NY, U, NW, NV>& sys, const Matrix<NX, NY, U>& M) {
        if constexpr (!Store::constant) {
            const StateSpace<NX, NU, NY, T> model = plant_of(sys);
            const Matrix<NX, NY, T>         gain = M.template as<T>();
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
    [[no_unique_address]] Weighed                                         weighed_{};                     ///< The reading nis() reads (an observer of a Kalman design)
    [[no_unique_address]] detail::Validity<Store::checked>                valid_{Store::constant};        ///< Built from a successful discrete design or model; always true, in no storage, on a `constexpr` design's Law and ::Tunable
    [[no_unique_address]] Box                                             box_{};                         ///< The box on d̂ (a dense observer with disturbance states, or a `constexpr` design's ::Tunable whose DisturbanceLimits bounds d̂)
    [[no_unique_address]] BoxAbout                                        box_about_{};                   ///< The box on d̂ less the anchor's d, which each update clamps into (where a box is held, a `constexpr` design's Law too)
    [[no_unique_address]] Whitener                                        W_{};                           ///< W, lower triangular, ‖W ν‖² the NIS (an observer of a Kalman design)
    [[no_unique_address]] RejectedNis                                     rejected_nis_{};                ///< The NIS of the reading a gate rejected, which nis() reads until the next reading taken (as W)
    [[no_unique_address]] Start                                           x0_{};                          ///< x̂₀ as stored, which reset() returns to (a dense observer of a design with an InitialEstimate)
    [[no_unique_address]] StartAbsolute                                   start_absolute_{};              ///< x̂₀ is an InitialEstimate's, which set_operating_point leaves where it is (where the point moves)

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
    constexpr ColVec<NU, T> deviation(const ColVec<NU, T>& u) const {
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
    constexpr ColVec<NY, T> innovation_at(const ColVec<NX, T>& xhat, const ColVec<NY, T>& y, const ColVec<NU, T>& u) const {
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
 * @tparam Res      The observer's design, or the design of a law that holds it (ObserverMatrices)
 * @tparam NXE      The states before the disturbance
 * @tparam Where    Where the matrices live: members (::Tunable), or constants of the type (Law<kRes, T>)
 */
template<const auto& Res, typename T, size_t NXE, Storage Where>
struct ObserverStore : ObserverMatrices<Res, T> {
    using Matrices = ObserverMatrices<Res, T>;                                      ///< The design's matrices
    static constexpr bool    constant = Where == Storage::constants;                ///< The matrices are constants of the type
    static constexpr Checked checked = Checked::where_declared;                     ///< The design was checked where the Law is declared: valid() is true
    static constexpr bool    standalone = !requires { Matrices::design.observer; }; ///< The observer's own design, not a law's filter
    static constexpr bool    boxed = standalone && Matrices::disturbance_limited;   ///< Its DisturbanceLimits bounds d̂: the observer holds the box and clamps into it
    static constexpr bool    fitted = [] {
        if constexpr (standalone) {
            return damp::remove_cvref_t<decltype(Res)>::kKalman;
        } else {
            return false;
        }
    }(); ///< A Kalman design: the observer holds the whitener W, for nis() and a gate
    static constexpr bool                    start_absolute = has(damp::remove_cvref_t<decltype(Matrices::filter)>::kStart, FilterStart::estimate); ///< x̂₀ is an InitialEstimate's
    static constexpr ColVec<Matrices::NX, T> kX0 = start_estimate_of(Matrices::filter);                                                             ///< x̂₀ less the point, as stored (0 without an InitialEstimate)

    /**
     * @brief The whitener of the design's innovation covariance (innovation_whitener), formed in the design's own
     *        scalar: the identity on a design without one, and on a failed design, which the Law refuses by its status
     */
    static constexpr Matrix<Matrices::NY, Matrices::NY, T> kW = [] {
        if constexpr (fitted) {
            const auto W = innovation_whitener(Res.sys.C, Res.P, Res.sys.H, Res.R);
            return W ? W->template as<T>() : Matrix<Matrices::NY, Matrices::NY, T>::identity();
        } else {
            return Matrix<Matrices::NY, Matrices::NY, T>::identity();
        }
    }();
    static_assert(
        mat::all_of(kW, [](T v) { return damp::isfinite(v); }),
        "Law<kRes, T>: the whitener of the Kalman design's innovation covariance, which nis() and a gate read, is not finite in the runtime's scalar, S = C P Cᵀ + H R Hᵀ too small or too ill-conditioned for it: deploy in double, or rescale the readings."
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
        [[nodiscard]] constexpr Matrices::Plant dense() const { return {.A = A.to_matrix(), .B = B.to_matrix(), .C = C.to_matrix(), .D = D.to_matrix(), .Ts = Ts}; }
    };

    /** @brief A, B, C, and D, by the same names: constants of the type. */
    struct ConstantModel {
        static constexpr ConstMatrix<Matrices::kA> A{}; ///< A
        static constexpr ConstMatrix<Matrices::kB> B{}; ///< B
        static constexpr ConstMatrix<Matrices::kC> C{}; ///< C
        static constexpr ConstMatrix<Matrices::kD> D{}; ///< D
    };

    using Model = damp::conditional_t<constant, ConstantModel, MemberModel>; ///< A, B, C, and D
    using Gain = OnDesign<Matrices::kM, Where>;                              ///< M
    using Whitener = OnDesign<kW, Where>;                                    ///< W, lower triangular: its zeros no code
    template<size_t N>
    using PointX = damp::conditional_t<constant, ConstMatrix<Matrices::kPointX>, ColVec<N, T>>;            ///< The point's x on the model before d: a constant, its zeros no code, or a member, which set_operating_point moves
    using PointU = damp::conditional_t<constant, ConstMatrix<Matrices::kPointU>, ColVec<Matrices::NU, T>>; ///< The point's u
    using PointY = damp::conditional_t<constant, ConstMatrix<Matrices::kPointY>, ColVec<Matrices::NY, T>>; ///< The point's y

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
template<const auto& Res, typename T, size_t NX, size_t NU, size_t NY, typename U, size_t NW, size_t NV, size_t ND, typename Spec, auto OP, FilterStart S, Storage Where>
struct filter_on_design<Res, T, design::ObserverResult<NX, NU, NY, U, NW, NV, ND, Spec, OP, S>, Where> {
    using type = FixedGainObserver<NX, NU, NY, T, ND, ObserverStore<Res, T, NX - ND, Where>>; ///< On the design's nonzeros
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
template<const auto& Res, typename T, Storage Where, size_t NX, size_t NU, size_t NY, typename U, size_t NW, size_t NV, size_t ND, typename Spec, auto OP, FilterStart S>
struct recursive_filter_of<Res, T, Where, design::ObserverResult<NX, NU, NY, U, NW, NV, ND, Spec, OP, S>> {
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
template<const auto& Res, typename T, Storage Where, size_t NX, size_t NU, size_t NY, typename U, size_t NW, size_t NV, size_t ND, auto OP, FilterStart S>
struct recursive_filter_of<Res, T, Where, design::KalmanResult<NX, NU, NY, U, NW, NV, ND, OP, S>> {
    /** @brief The recursive filter of the same design, about its operating point where it took one: P propagates every tick, from the design's P₀, a constant of the type on constants. */
    using Recursive = damp::conditional_t<Where == Storage::constants, KalmanFilter<NX, NU, NY, T, NW, NV, ND, ConstantKalman<Res, T>>, KalmanFilter<NX, NU, NY, T, NW, NV, ND, HeldKalman<NX, NU, NY, T, NW, NV, OP>>>;
};

/**
 * @brief An observer design (design::observer, design::kalman) deploys as FixedGainObserver on the
 *        nonzeros of its A, B, C, D, and M. ::Tunable retunes them within that structure with
 *        set_gains(M) and set_gains(res). `Recursive`, on the Law and ::Tunable, is a Kalman
 *        design's recursive filter (recursive_filter_of): the name is there for every kind, so a
 *        test of the kind reads `decltype(kRes)::kKalman`.
 */
template<size_t NX, size_t NU, size_t NY, typename U, size_t NW, size_t NV, size_t ND, typename Spec, auto OP, FilterStart S>
struct law_family<design::ObserverResult<NX, NU, NY, U, NW, NV, ND, Spec, OP, S>> {
    template<const auto& Res, typename T>
    using dense = FixedGainObserver<NX, NU, NY, T, ND, HeldObserver<NX, NU, NY, T, OP, ObserverParts::box | part_if(design::ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec, OP>::kKalman, ObserverParts::whitener)>>; ///< On dense members, with its box, and for a Kalman design its NIS
    template<const auto& Res, typename T>
    using tunable = filter_on_design<Res, T, design_t<Res>, Storage::members>::type; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = filter_on_design<Res, T, design_t<Res>, Storage::constants>::type; ///< On the design's nonzeros, as constants of the type
    template<const auto& Res, typename T>
    using extras = recursive_filter_of<Res, T, constant_design<Res> ? Storage::constants : Storage::members>; ///< Recursive
};

} // namespace detail

/** @brief Deduce the runtime from its design, any kind, keeping the result's scalar and disturbance states: FixedGainObserver obs{design::observer(sys, spec)}; */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Spec, auto OP, detail::FilterStart S>
FixedGainObserver(const design::ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec, OP, S>&)
    -> FixedGainObserver<NX, NU, NY, T, ND, detail::HeldObserver<NX, NU, NY, T, OP, detail::ObserverParts::box | detail::part_if(design::ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec, OP>::kKalman, detail::ObserverParts::whitener)>>;

/** @brief From the model and an innovation gain: FixedGainObserver obs{sys, M}; */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>&, const Matrix<NX, NY, T>&) -> FixedGainObserver<NX, NU, NY, T>;

/** @brief From the model, an innovation gain, and the estimate it starts from and reset() returns to: FixedGainObserver obs{sys, M, x0}; */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>&, const Matrix<NX, NY, T>&, const ColVec<NX, T>&) -> FixedGainObserver<NX, NU, NY, T>;


} // namespace damp
