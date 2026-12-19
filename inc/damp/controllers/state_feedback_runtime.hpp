// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_feedback_runtime.hpp
 * @brief StateFeedback: the runtime of every LQ design, and the Law that names it
 *
 * design::state_feedback(plant, [Ts,] spec, opts...) (state_feedback.hpp) → StateFeedbackResult
 * → StateFeedback, whichever options the design took. LQR, LQI, LQG, and LQGI (lqr.hpp, lqi.hpp,
 * lqg.hpp, lqgi.hpp) name what the options produce: each is an alias of StateFeedback that takes
 * only its own kind of design.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/state_feedback_types.hpp" // IWYU pragma: export
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (StateFeedback<…, Holds::handover>)
#include "damp/law.hpp"   // IWYU pragma: export
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/systems/detail/point_plant.hpp"

namespace damp {

/**
 * @ingroup discrete_controllers
 * @brief Runs a state-feedback law, `u = u* − K·(x̂ − x*)`, on the measured state or on an
 *        estimator's estimate of it.
 *
 * One type runs every design of `design::state_feedback`, whichever options it took.
 * `StateFeedback law{res.as<float>()}` deduces the law from the result, and `Law<kRes, float>`
 * names it for a struct member. `StateFeedback law{K}` runs a gain of your own on the measured
 * state.
 *
 * @code
 * // A DC motor: x = [angle, speed], u = voltage, y = angle
 * constexpr double kTs = 0.001; // [s]
 * constexpr StateSpace motor{
 *     .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
 *     .B = Matrix{{0.0}, {200.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * static constexpr auto kRes = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1}, design::IntegralAction{.Q = 1000.0});
 * static constinit StateFeedback law{kRes.as<float>()};
 *
 * // Each tick: the angle held at angle_ref, from the measured angle and speed
 * float motor_tick(float angle_ref, const ColVec<2, float>& x) {
 *     return law.step(angle_ref, x);
 * }
 * @endcode
 *
 * @par Kinds
 * The design's options pick the kind of law. Each kind's name is an alias of this type that takes
 * only that kind's design: `LQG law{res}` refuses the design of an LQI, with a message.
 *
 * | The design's options | Kind | `update(m)` takes | `y_ref` |
 * | --- | --- | --- | --- |
 * | none | `LQR` | the plant's state x | none: the regulator |
 * | `TrackedOutputs` | `LQR` | x | the tracked outputs, held through the steady-state target |
 * | `IntegralAction` | `LQI` | x | the tracked outputs, each integrated one held without offset |
 * | an estimator (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`) | `LQG` | the reading y | none, or the tracked outputs with a `TrackedOutputs` |
 * | an estimator and a disturbance model | `LQG` | y | the tracked outputs, held without offset through the target under d̂ |
 * | an estimator and an `IntegralAction` | `LQGI` | y | the tracked outputs, each integrated one held without offset |
 *
 * A `MeasuredDisturbance`, an `InputDelay`, an `OutputDelay` (with an estimator), `ActuatorLimits`,
 * `ActuatorRateLimits`, a `DemandLimit`, or a `Handover` adds to any kind and leaves it that kind.
 *
 * What a design does not have is not there to call: the function does not compile, and the data
 * member is an empty type with no storage.
 *
 * @par Tick order
 * `step()` is one tick: `predict()`, then `update(m)`, then `control()`. To write the command as
 * soon as it is computed, call the parts yourself, with the next sample's `predict()` last
 * (docs/guide.md, "Tick"):
 * @code
 * law.update(m);              // the state x, or the reading y with an estimator
 * u = law.control(y_ref);
 * write(sat(u));
 * law.back_calculate(sat(u)); // where a stage after the law clamps
 * law.predict();
 * @endcode
 * On the measured state, with no integrators and no `InputDelay`, `predict()` does nothing. On the
 * measured state without an `InputDelay`, `step()` hands x straight to the law and does not keep
 * it, so a `control()` after a `step()` reads the state of the last `update()`.
 *
 * @par Arguments
 * The arguments go in one order: `y_ref`, then a planned trajectory `x_ref, u_ref`, then the
 * measured disturbance `d`, then the measurement `m`. `control()` takes the ones before `m`. The
 * forms of one law differ in their number of arguments.
 *
 * With one input (`NU = 1`) the command is a number of type `T`, as on a SISO law, and so is what
 * `applied()` returns. `u`, `u_ref`, `u_sat`, `u_ff`, and a one-entry `y_ref`, `d`, or `m` take a
 * number too. With more inputs the command is a `ColVec<NU, T>`. The law names these types:
 * `Command` is the command, `State` is `x_ref`, a `ColVec` of the plant's states, and `Measurement` is
 * `m`, the plant's state on a law that measures it, else the readings `y` of its estimator.
 *
 * @par Reference
 * A regulator takes no `y_ref`. It drives the state to 0, or to the operating point of a design
 * about one. With `TrackedOutputs`, an `IntegralAction`, or a disturbance model, the law takes
 * `y_ref` and holds those outputs at it, through the steady state `(x*, u*)` of the model for that
 * `y_ref`.
 *
 * `x_ref` and `u_ref` feed a planned trajectory forward. Beside `y_ref` they are a difference,
 * which adds to the target's steady state. On a regulator they are the trajectory itself, in the
 * units of x and u.
 *
 * @par What the options add to the law
 * - With an `IntegralAction`, the integrators ξ accumulate `y_ref − Ci·y`, and the law is
 *   `u = u* − K·[x̂ − x*; ξ]`. The output y is `C·x + D·u` on the measured state, and the last
 *   reading with an estimator.
 * - With a disturbance model, the estimator is on `[x; d]`, and the target holds the tracked
 *   outputs at `y_ref` under the estimate d̂.
 * - With a `MeasuredDisturbance`, the target is the steady state under the d each tick takes. An
 *   estimator takes d as a known input, after u.
 * - With an `InputDelay`, the law's model also holds the commands still on their way. On the
 *   measured state, `update()` still takes the plant's state, and `predict()` shifts the applied
 *   input into the delay states, so it has to run every tick. An estimator carries the delay states
 *   in its model. `x_ref` is the plant's, and the delay states' reference is `u_ref`.
 *
 * @par Limits
 * The command is clamped into the `ActuatorLimits`, and its move into the `ActuatorRateLimits`. A
 * `DemandLimit` bounds what the outer terms ask of one state, and `DemandLimits` nests several caps
 * on it. The integrators are clamped into
 * `IntegralAction::limits`, and d̂ into the `DisturbanceLimits`. A limit the design leaves out is
 * unbounded. `limits()` reads them, and `set_limits()` changes them at run time (docs/guide.md,
 * "Limits and anti-windup"). They are a `design::StateFeedbackLimits`, whose fields a law that
 * lacks the feature leaves empty:
 *
 * | Field | Bounds | From the design's option |
 * | --- | --- | --- |
 * | `actuator` | the command u, per input | `ActuatorLimits` |
 * | `actuator_rate` | the command's move, per input, in u's units per second | `ActuatorRateLimits` |
 * | `integral` | the integrators ξ, in the error's units times seconds | `IntegralAction::limits` |
 * | `demand` | what the outer terms ask of one state; `{}` turns it off | `DemandLimit` or `DemandLimits` |
 * | `disturbance` | the disturbance estimate d̂, in d's units | `DisturbanceLimits` |
 *
 * To change one, read them, edit them, and set them back:
 * `auto lim = law.limits(); lim.actuator.upper(0) = 12.0f; law.set_limits(lim);`.
 *
 * `predict()` holds the integrators against the clamps on the command: by conditional integration,
 * or by back-calculation where the design gives a tracking time. It moves the estimator and the
 * delay states on the clamped command, so a clamp is not taken for a disturbance. Where a stage
 * after the law clamps too, call `back_calculate(u_sat)` before `predict()`.
 *
 * @par Operating point
 * A design on a linearization, or with an `OperatingPoint` option, runs about that point, and
 * everything the law takes and reports is in absolute units: the state or the reading, `y_ref`, the
 * command, the limits, the estimate, the target, and a trajectory given without `y_ref`. `x_ref`
 * and `u_ref` beside `y_ref` are still a difference from the target, and d̂ is a difference too.
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call `track(u, …)` in place of
 * `step(…)`: the same arguments, after the input applied u. It runs the same `predict()` and
 * `update()`, then sets the memory that starts the next command from u. The integrators of an LQI
 * or an LQGI are preloaded, and an estimator predicts with u. A law with nothing to preload hands
 * over with its own command, unless its design took a `design::Handover`, which fades the
 * difference (docs/guide.md, "Bumpless transfer").
 *
 * @par A design that failed
 * A failed design, or a continuous one, does not compile when it is constant-evaluated, and the
 * error names its status (`invalid_sample_time` for a continuous one). At run time it leaves
 * `valid()` false, and `control()` returns 0. A law default-constructed, such as
 * `Law<kRes, T>::Dense law;`, has no design and behaves the same, until a design is assigned or
 * `set_gains(res)` installs one. An `LQR` that runs on `K` alone also takes `set_gains(K)`.
 *
 * | Member | What it is | Present |
 * | --- | --- | --- |
 * | `update(m)` | the measurement update: holds the state x, or corrects the estimate with the reading y | Always |
 * | `control(…)`, `step(…)` | the command u; one whole tick, which takes the measurement m last | In the forms below |
 * | `control()`, `step(m)` | the regulator | No `y_ref` and no measured d |
 * | `control(x_ref, u_ref)`, `step(x_ref, u_ref, m)` | the regulator about a planned trajectory, absolute about an operating point | No `y_ref` and no measured d |
 * | `control(y_ref)`, `step(y_ref, m)` | the law holding `y_ref` | Tracked outputs |
 * | `control(y_ref, x_ref, u_ref)`, `step(y_ref, x_ref, u_ref, m)` | the same about a planned trajectory, a difference from the target's steady state | Tracked outputs |
 * | `control([y_ref,] [x_ref, u_ref,] d)`, `step([y_ref,] [x_ref, u_ref,] d, m)` | each form under the measured disturbance d | A `MeasuredDisturbance`, in place of the forms without d |
 * | `track(u, …)` | in place of each `step` while another source drives the plant: its arguments, after the input applied u | Beside each `step` |
 * | `predict()` | the time update with the input applied: the integrators, the estimator, and the delay states | Always |
 * | `back_calculate(u_sat, u_ff)` | records the input the plant received, where a stage after the law clamped the command or added the feedforward u_ff | Always |
 * | `applied()` | the input the next `predict()` uses: the last command, or the one `back_calculate` recorded after it | A law that keeps it: with integrators, an estimator, or delay states |
 * | `limits()`, `set_limits(lim)` | the limits in force (`design::StateFeedbackLimits`); changes them at run time. Refused (false, nothing changed) for an end that is NaN or ±Inf, a lower end above its upper one, or a demand limit this law cannot hold, and on a `::Tunable` for a limit its design left out | `limits()` always, `set_limits` except on a `Law<kRes, T>` |
 * | `gains()` | the gain K in force, dense, by value | Always |
 * | `set_gains(K)` | retunes K alone, and recomputes the integrators' anti-windup maps from it. Refused for an entry that is not finite, a K whose maps cannot be formed, on a `::Tunable` for a nonzero where the design has an exact 0, and on a law that is not `valid()` unless K is all it runs on | Except on a `Law<kRes, T>` |
 * | `set_gains(res)` | installs a redesign of the same shape: the gain, the estimator's model and gain, the target, and the tracking time. The limits and the memory stay. Refused for a failed or continuous result, an entry that is not finite, a negative tracking time, and on a `::Tunable` for a nonzero where the design has an exact 0 | Except on a `Law<kRes, T>` |
 * | `operating_point()` | the plant's point the law runs about: .x and .u, and .y with an estimator | A design about a point |
 * | `set_operating_point(op)` | moves that point and keeps the gain, the absolute limits, and the memory. Refused for an entry that is not finite | A design about a point, except on a `Law<kRes, T>` |
 * | `state_estimate()` | the estimate x̂ of the plant's state | An estimator |
 * | `disturbance_estimate()` | the estimate d̂ of the disturbance | A disturbance model |
 * | `tracking_time()` | the integrators' back-calculation tracking time [s], 0 for conditional integration | Integrators |
 * | `reset()` | clears the integrators and the memory of the input applied, and returns the estimate to its start: the design's InitialEstimate, else 0 or the operating point, d̂ to 0. `estimator.reset(x0)` restarts the estimate elsewhere | Always |
 * | `valid()` | whether the law has a design it runs | Always |
 * | `K` | the gain on [x; ξ]: a `Matrix`, or on a `constexpr` design's `Law` its nonzeros, read as `K(i, j)` | Always |
 * | `integral` | the integrators, their state in `integral.xi` | Integrators |
 * | `estimator` | the `FixedGainObserver` that estimates the state | An estimator |
 * | `target` | the steady-state target: `target.equilibrium(y_ref)` is the state and the input it holds | Tracked outputs or a `MeasuredDisturbance`, except on a `constexpr` design's `Law` whose `.reference_weight` is 0 |
 *
 * @note Compare with MATLAB®'s `lqr`, `lqrd`, `lqi`, `lqg`, and `lqgtrack`.
 * @note Compare with Drake's `LinearQuadraticRegulator(system, context, Q, R)`, u = u₀ − K(x − x₀)
 *       about the context, and python-control's `create_statefbk_iosystem`, u = u_d − K(x − x_d):
 *       the same law about the point.
 *
 * @tparam NX    Plant states
 * @tparam NU    Inputs
 * @tparam T     Scalar
 * @tparam NI    Integrators (0: none)
 * @tparam NY    Measured outputs (NX for a law without integrators or an estimator)
 * @tparam Est   The estimator: a FixedGainObserver, or NoEstimator on the measured state
 * @tparam NZ    Tracked outputs: the size of y_ref (0: none, the regulator)
 * @tparam Store Where the matrices live: in the object, dense (the default), or on a `constexpr`
 *               design's nonzeros, as `Law<kRes, T>` and its `::Tunable` name it
 * @tparam NID   Input delay states per input of the law's model (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam Parts What the law holds beyond its gains (damp::Holds): `Holds::handover`, the fade of the mismatch after a track (a Handover). Its operating point is NYP's
 * @tparam NYP   The operating point's outputs, the plant's NY, for a design about one (0: none)
 */
template<size_t NX, size_t NU, typename T = float, size_t NI = 0, size_t NY = NX, typename Est = NoEstimator, size_t NZ = 0, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, Holds Parts = Holds::none, size_t NYP = 0>
struct StateFeedback
    : private detail::StateFeedbackCore<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, Parts, NYP>,
      public detail::TickForms<StateFeedback<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, Parts, NYP>, typename detail::StateFeedbackCore<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, Parts, NYP>::TickShape> {
    // detail::StateFeedbackCore's comment says how each feature works and how the law is formed about a
    // point. detail::TickForms spells the forms of control, step, and track once, for this law and MPC.

    using Core = detail::StateFeedbackCore<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, Parts, NYP>; ///< The shared implementation
    using Forms = detail::TickForms<StateFeedback, typename Core::TickShape>;                            ///< The tick forms, shared with MPC

    /** @brief Constructs a law with no design: `valid()` is false and `control()` returns 0, until a design is assigned or `set_gains` installs one. */
    constexpr StateFeedback() = default;

    /**
     * @brief Runs the gain @p gain, K in u = −K·x, on the measured state, valid when every entry is finite.
     *
     * A move limit needs a design's sample period, so a law with one is not valid from a gain
     * alone.
     */
    constexpr explicit StateFeedback(const Matrix<NU, NX, T>& gain)
        requires(!Core::kEstimated && NI == 0 && NZ == 0 && NID == 0 && NM == 0 && !Core::kHandover && damp::is_same_v<Store, detail::HeldGains>)
        : Core(gain) {}

    /**
     * @brief Runs a design of `design::state_feedback`, with any options and in any scalar.
     *
     * Takes the gain, and the estimator, the integrators, the target, and the limits the result
     * carries. A `Law<kRes, T>` reads them from its type instead.
     */
    template<detail::state_feedback_result R>
    constexpr StateFeedback(const R& result) : Core(result) {} // NOLINT

    using Core::estimator;
    using Core::integral;
    using Core::K;
    using Core::target;
    using Core::tracking_time;

    using Core::update;

    using Forms::control;
    using Forms::step;
    using Forms::track;

    using Core::applied;
    using Core::back_calculate;
    using Core::disturbance_estimate;
    using Core::gains;
    using Core::limits;
    using Core::operating_point;
    using Core::predict;
    using Core::reset;
    using Core::set_gains;
    using Core::set_limits;
    using Core::set_operating_point;
    using Core::state_estimate;
    using Core::valid;

private:
    friend Forms;

    // The widest tick, which every form of detail::TickForms forwards to: Given whether the call gave a
    // trajectory, absolute on a law without y_ref (the core's LqRef::trajectory) and a difference from
    // the target beside y_ref (LqRef::offset).

    /** @brief What the core takes the x_ref and u_ref of a call that gave them (@p Given) for: the trajectory on a law without y_ref, an offset beside y_ref or in place of one left out. */
    template<detail::Trajectory Given>
    static constexpr detail::LqRef ref_of = (Given == detail::Trajectory::given && Core::NR == 0) ? detail::LqRef::trajectory : detail::LqRef::offset;

    template<detail::Trajectory Given, typename R>
    constexpr ColVec<NU, T> tick_control(const R& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d) {
        if constexpr (NM > 0) {
            return Core::template control<ref_of<Given>>(y_ref, x_ref, u_ref, d);
        } else {
            return Core::template control<ref_of<Given>>(y_ref, x_ref, u_ref);
        }
    }

    template<detail::Trajectory Given, typename R>
    constexpr ColVec<NU, T> tick_step(const R& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m) {
        if constexpr (NM > 0) {
            return Core::template step<ref_of<Given>>(y_ref, x_ref, u_ref, d, m);
        } else {
            return Core::template step<ref_of<Given>>(y_ref, x_ref, u_ref, m);
        }
    }

    template<detail::Trajectory Given, typename R>
    constexpr void tick_track(const ColVec<NU, T>& u, const R& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m) {
        if constexpr (NM > 0) {
            Core::template track<ref_of<Given>>(u, y_ref, x_ref, u_ref, d, m);
        } else {
            Core::template track<ref_of<Given>>(u, y_ref, x_ref, u_ref, m);
        }
    }
};

/** @brief StateFeedback law{res}: the sizes, scalar, filter, and target of design::state_feedback's result. */
template<size_t NX, size_t NU, typename T, size_t NI, size_t NY, typename Observer, size_t NZ, size_t NID, size_t NM, size_t NDU, Holds Parts, size_t NYP, size_t NC>
StateFeedback(const design::StateFeedbackResult<NX, NU, T, NI, NY, Observer, NZ, NID, NM, NDU, Parts, NYP, NC>&)
    -> StateFeedback<NX, NU, T, NI, NY, detail::runtime_estimator_t<Observer, T>, NZ, detail::held_gains_t<NC>, NID, NM, NDU, Parts, NYP>;

/** @brief StateFeedback law{K}: the sizes of a gain matrix, on the measured state. */
template<size_t NU, size_t NX, typename T>
StateFeedback(const Matrix<NU, NX, T>&) -> StateFeedback<NX, NU, T>;

namespace detail {

/** @brief An estimator that runs a filter (a FixedGainObserver): the kinds LQG and LQGI. */
template<typename Est>
concept runs_filter = estimator_traits<Est>::present;

/**
 * @brief Every LQ design deploys as StateFeedback, on the nonzeros of its matrices and its filter's
 *        (LqStore, ObserverStore). ::Tunable's set_gains(K) retunes the gain and set_gains(res)
 *        installs a redesign of the same shape, each refused (false, nothing changed) when it needs
 *        a nonzero where the design has an exact 0.
 */
template<size_t NX, size_t NU, typename U, size_t NI, size_t NY, typename Observer, size_t NZ, size_t NID, size_t NM, size_t NDU, Holds Parts, size_t NYP, size_t NC>
struct law_family<design::StateFeedbackResult<NX, NU, U, NI, NY, Observer, NZ, NID, NM, NDU, Parts, NYP, NC>> {
    template<typename T, typename Est, typename Store>
    using with = StateFeedback<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, Parts, NYP>; ///< StateFeedback with the filter @p Est on the store @p Store
    template<const auto& Res, typename T>
    using dense = with<T, runtime_estimator_t<Observer, T>, held_gains_t<NC>>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = with<T, typename filter_on_design<Res, T, Observer, Storage::members>::type, LqStore<Res, T, Storage::members>>; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = with<T, typename filter_on_design<Res, T, Observer, Storage::constants>::type, LqStore<Res, T, Storage::constants>>; ///< On the design's nonzeros, as constants of the type
};

/** @brief The kinds of LQ design, each named by the alias of StateFeedback that runs it. */
enum class LQKind : unsigned char {
    lqr, ///< No filter, no integrators
    lqi, ///< Integrators, no filter
    lqg, ///< A filter and no integrators, with or without a disturbance model
    lqgi ///< A filter and integrators
};

/** @brief The sizes and the kind of an LQ design @p R, for the refusals of its alias (none for other types). */
template<typename R>
struct lq_design_of {};

/** @brief Those of design::state_feedback's result. */
template<size_t NX_, size_t NU_, typename U, size_t NI_, size_t NY_, typename Observer, size_t NZ_, size_t NID_, size_t NM_, size_t NDU_, Holds Parts_, size_t NYP_, size_t NC_>
struct lq_design_of<design::StateFeedbackResult<NX_, NU_, U, NI_, NY_, Observer, NZ_, NID_, NM_, NDU_, Parts_, NYP_, NC_>> {
    using Scalar = U;                                                                                                                  ///< The design's scalar
    using Est = runtime_estimator_t<Observer, U>;                                                                                      ///< The filter its law runs, NoEstimator for none
    static constexpr size_t NX = NX_;                                                                                                  ///< Plant states
    static constexpr size_t NU = NU_;                                                                                                  ///< Inputs
    static constexpr size_t NI = NI_;                                                                                                  ///< Integrators
    static constexpr size_t NY = NY_;                                                                                                  ///< Outputs
    static constexpr size_t NZ = NZ_;                                                                                                  ///< Outputs the target holds at y_ref
    static constexpr size_t NID = NID_;                                                                                                ///< Input delay states per input
    static constexpr size_t NM = NM_;                                                                                                  ///< Measured-disturbance inputs
    static constexpr size_t NDU = NDU_;                                                                                                ///< Inputs with a move limit
    static constexpr Holds  Parts = Parts_;                                                                                            ///< What the law holds beyond its gains: a handover fade
    static constexpr size_t NYP = NYP_;                                                                                                ///< The operating point's outputs (0: none)
    static constexpr size_t NXL = NX_ + (NID_ * NU_);                                                                                  ///< The law's model: the plant, then its input delay states
    static constexpr LQKind kind = !runs_filter<Est> ? (NI_ > 0 ? LQKind::lqi : LQKind::lqr) : (NI_ > 0 ? LQKind::lqgi : LQKind::lqg); ///< The alias that runs it
};

/** @brief The refusal of a design @p R of another kind by the alias of `Kind`: its message names the options that make a design that kind. */
template<typename R, LQKind Kind>
consteval bool refuse_lq_kind() {
    if constexpr (Kind == LQKind::lqr) {
        static_assert(sizeof(R) == 0, "LQR law{res}: res is not an LQR's design, which has no filter, IntegralAction or disturbance model among design::state_feedback's options. Name its kind, LQI (an IntegralAction), LQG (a KalmanNoise, ObserverPoles or ObserverGain, with or without a disturbance model) or LQGI (an IntegralAction and a filter), or deploy it as StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::lqi) {
        static_assert(sizeof(R) == 0, "LQI law{res}: res is not an LQI's design, which has an IntegralAction{.Q = ...} and no filter among design::state_feedback's options. Give it those, or deploy it as StateFeedback law{res}, which runs every kind (LQGI: an IntegralAction and a filter).");
    } else if constexpr (Kind == LQKind::lqg) {
        static_assert(sizeof(R) == 0, "LQG law{res}: res is not an LQG's design, which has a filter among design::state_feedback's options, a KalmanNoise, ObserverPoles or an ObserverGain, with or without a disturbance model, and no IntegralAction (LQGI). Give it a filter, or deploy it as StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::lqgi) {
        static_assert(sizeof(R) == 0, "LQGI law{res}: res is not an LQGI's design, which has an IntegralAction{.Q = ...} and a filter, a KalmanNoise, ObserverPoles or an ObserverGain, among design::state_feedback's options. Give it both, or deploy it as StateFeedback law{res}, which runs every kind.");
    }
    return true;
}

/**
 * @brief The store of a StateFeedback that @p Kind's alias deduced from @p R, a design of another
 *        kind: a law built with it does not compile, and its error names the options that make a
 *        design that kind
 *
 * `LQG law{res}` deduces, through a guide of StateFeedback less specialized than the design's own,
 * a law of LQG's shape on this store, so that a design of another kind is refused in words rather
 * than with a failed deduction. The law's constructor refuses it (refuse), not the type, so a test
 * of whether the alias deduces, `requires { LQG{res}; }`, is true, and the type it deduces has this
 * store (lq_kind_refused). It holds HeldGains' stores, so nothing else fails with it.
 */
template<typename R, LQKind Kind>
struct LQKindRefused : HeldGains {
    static constexpr bool lq_kind_refused = true; ///< A refusal: the law's constructor takes nothing from the design

    /** @brief Refuses the design, in words: the law's constructor calls it. */
    [[nodiscard]] static consteval bool refuse() { return refuse_lq_kind<R, Kind>(); }
};

/** @brief A design::state_feedback result not of the kind @p Kind. */
template<typename R, LQKind Kind>
concept lq_design_not_of = state_feedback_result<R> && (lq_design_of<R>::kind != Kind);

/** @brief The filter of a refused design's law of the shape of LQG or LQGI: a filter on the law's model (LQR and LQI have none). */
template<typename R, typename D = lq_design_of<R>>
using refused_lq_filter = FixedGainObserver<D::NXL, D::NU + D::NM, D::NY, typename D::Scalar, 0, HeldObserver<D::NXL, D::NU + D::NM, D::NY, typename D::Scalar, about_plant<part_if(D::NYP > 0, Holds::point), D::NX, D::NU, D::NID>>>;

/** @brief The integrators of a refused design's law of the shape of LQI or LQGI: the design's, at least one. */
template<typename R>
inline constexpr size_t refused_lq_integrators = lq_design_of<R>::NI > 0 ? lq_design_of<R>::NI : 1;

} // namespace detail

// `LQR law{res}`, `LQI`, `LQG`, and `LQGI` of a design of another kind: a law of that
// alias's shape on the store detail::LQKindRefused, which refuses it in words. Each guide is less
// specialized than the design's own, which StateFeedback law{res} and the alias of the design's
// own kind take; each deduces through one alias only.

/** @brief LQR law{res} of a design of another kind: refused, naming the options of each kind. */
template<detail::lq_design_not_of<detail::LQKind::lqr> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, 0, detail::lq_design_of<R>::NY, NoEstimator, 0, detail::LQKindRefused<R, detail::LQKind::lqr>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::Parts, detail::lq_design_of<R>::NYP>;

/** @brief LQI law{res} of a design of another kind: refused, naming IntegralAction. */
template<detail::lq_design_not_of<detail::LQKind::lqi> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, detail::refused_lq_integrators<R>, detail::lq_design_of<R>::NY, NoEstimator, detail::refused_lq_integrators<R>, detail::LQKindRefused<R, detail::LQKind::lqi>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::Parts, detail::lq_design_of<R>::NYP>;

/** @brief LQG law{res} of a design of another kind: refused, naming the filter's options. */
template<detail::lq_design_not_of<detail::LQKind::lqg> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, 0, detail::lq_design_of<R>::NY, detail::refused_lq_filter<R>, 0, detail::LQKindRefused<R, detail::LQKind::lqg>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::Parts, detail::lq_design_of<R>::NYP>;

/** @brief LQGI law{res} of a design of another kind: refused, naming IntegralAction and the filter's options. */
template<detail::lq_design_not_of<detail::LQKind::lqgi> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, detail::refused_lq_integrators<R>, detail::lq_design_of<R>::NY, detail::refused_lq_filter<R>, detail::refused_lq_integrators<R>, detail::LQKindRefused<R, detail::LQKind::lqgi>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::Parts, detail::lq_design_of<R>::NYP>;

} // namespace damp
