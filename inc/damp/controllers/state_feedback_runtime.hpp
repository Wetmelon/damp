// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_feedback_runtime.hpp
 * @brief Runs every LQ design: StateFeedback, and the Law that names it.
 *
 * design::state_feedback(plant, [Ts,] spec, opts...) (state_feedback.hpp) → StateFeedbackResult
 * → StateFeedback, whichever options the design took. LQR, LQI, LQG, and LQGI (lqr.hpp, lqi.hpp,
 * lqg.hpp, lqgi.hpp) name what the options produce: each is an alias of StateFeedback that takes
 * only its own kind of design. ADRC (adrc.hpp) is the alias that runs design::adrc's.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/state_feedback_types.hpp" // IWYU pragma: export
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (LqShape{…, .parts = Holds::handover})
#include "damp/law.hpp"   // IWYU pragma: export
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/systems/operating_point.hpp"

namespace damp::detail {

/**
 * @brief The loop's point @p op on an ADRC's chain of @p N integrators, y⁽ⁿ⁾ = f + b₀u: its states are the
 *        output and its derivatives, [y_op, 0, …, 0], at rest there; `.u` left out is 0
 */
template<size_t N, size_t GX, size_t GU, size_t GY, typename T>
    requires(loop_point_fits<GU, GY>)
[[nodiscard]] constexpr design::OperatingPoint<N, 1, 1, T> chain_point(const design::OperatingPoint<GX, GU, GY, T>& op) {
    design::OperatingPoint<N, 1, 1, T> out{};
    out.x(0) = op.y(0);
    out.y = op.y;
    if constexpr (GU == 1) {
        out.u = op.u;
    }
    return out;
}

} // namespace damp::detail

/** @brief The chain's point under the designs' own detail: design::adrc places it as set_operating_point does. */
namespace damp::design::detail {

using ::damp::detail::chain_point;

} // namespace damp::design::detail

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
 * constexpr auto kRes = design::state_feedback(
 *     motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1}, design::IntegralAction{.Q = 1000.0});
 *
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
 * | `design::adrc`'s: placed poles on a chain of integrators, its estimator on [x; d] | `ADRC` | y | the output, held without offset through the target under d̂ |
 *
 * A `MeasuredDisturbance`, an `InputDelay`, an `OutputDelay` (with an estimator), `ActuatorLimits`,
 * `ActuatorRateLimits`, a `StateLimits`, or a `Handover` adds to any kind and leaves it that kind.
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
 * `last_command()` returns. `u`, `u_ref`, `u_sat`, `u_ff`, and a one-entry `y_ref`, `d`, or `m` take a
 * number too. With more inputs the command is a `ColVec<NU, T>`. The law names these types:
 * `Command` is the command, `State` is `x_ref`, a `ColVec` of the plant's states (`ModelState` with
 * the delay states of an `InputDelay` after them), and `Measurement` is `m`, the plant's state on a
 * law that measures it, else the readings `y` of its estimator.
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
 *   in its model. An `x_ref` of the plant's states takes `u_ref` as each delay state's reference,
 *   which is exact at a steady state. An `x_ref` of the whole model, a `ModelState`, gives each
 *   delay state its own, so the law follows a moving trajectory exactly: the plant's states, then
 *   the inputs of the last N ticks, `[x; v(k−1); …; v(k−N)]`, as `StateFeedforward` takes them and
 *   `OutputInverse` returns them.
 *
 * @par Limits
 * The command is clamped into the `ActuatorLimits`, and its move into the `ActuatorRateLimits`. A
 * `StateLimits` clamps the reference of one state, which the gain's outer terms ask for. The
 * integrators' share of the command, `−K_ξ·ξ`, is held in the `IntegralLimits`, and d̂ is
 * clamped into the `DisturbanceLimits`. A limit the design leaves out is
 * unbounded. `set_limits()` changes them at run time and takes the design's own options, one or more, and
 * a getter per kind returns the option in force (docs/guide.md, "Limits and anti-windup"):
 *
 * | Option | Getter | Bounds | On a law with |
 * | --- | --- | --- | --- |
 * | `ActuatorLimits` | `actuator_limits()` | the command u, per input | any design |
 * | `ActuatorRateLimits` | `actuator_rate_limits()` | the command's rate, per input, in u's units per second | an `ActuatorRateLimits` |
 * | `IntegralLimits` | `integral_limits()` | the integrators' share of u, `−K_ξ·ξ`, per input, without u_op | integrators |
 * | `StateLimits`, with its `.outer` | `state_limits()` | the reference of one state; `StateLimits{.states = {2}}`, with no more, turns it off | any design but `design::adrc`'s |
 * | `DisturbanceLimits` | `disturbance_limits()` | the disturbance estimate d̂, in d's units | a disturbance model |
 *
 * The kinds left out of the call stay as they are, and to move one end, change it on what the getter
 * returns: `auto lim = law.actuator_limits(); lim.upper = 12.0F; law.set_limits(lim);`.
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
 * `update()`, and an estimator predicts with u. The next command then starts from u on an LQI or an
 * LQGI, whose integrators are preloaded inside their limits, and on any law whose design took a
 * `design::Handover`, which fades the difference. An LQR and an LQG have nothing to preload: the next
 * command is their own. An LQG with a disturbance model and an ADRC have learned the load, so their
 * own command is near u once the plant is at a steady state (docs/guide.md, "Bumpless transfer").
 *
 * @par A reading that is not finite
 * The law does not test its arguments: check readings, references, and reported inputs for NaN and ±Inf
 * before the tick (`damp::isfinite`). A filter does test its own reading. One it refuses costs the law
 * that reading alone, and time goes on: the filter predicts, the command comes from the prediction, the
 * integrators hold for that tick, and `last_status()` is `UpdateStatus::refused` until the next reading
 * it takes.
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
 * | `update(m, gate)` | the same with one reading behind an `InnovationGate` of its own, in place of the design's | An `InnovationGate` |
 * | `control(…)`, `step(…)` | the command u; one whole tick, which takes the measurement m last | In the forms below |
 * | `control()`, `step(m)` | the regulator | No `y_ref` and no measured d |
 * | `control(x_ref, u_ref)`, `step(x_ref, u_ref, m)` | the regulator about a planned trajectory, absolute about an operating point | No `y_ref` and no measured d |
 * | `control(y_ref)`, `step(y_ref, m)` | the law holding `y_ref` | Tracked outputs |
 * | `control(y_ref, x_ref, u_ref)`, `step(y_ref, x_ref, u_ref, m)` | the same about a planned trajectory, a difference from the target's steady state | Tracked outputs |
 * | `control([y_ref,] [x_ref, u_ref,] d)`, `step([y_ref,] [x_ref, u_ref,] d, m)` | each form under the measured disturbance d | A `MeasuredDisturbance`, in place of the forms without d |
 * | `x_ref` in any form | the plant's states, or the whole model's: the plant's, then the delay states | The whole model's with an `InputDelay` |
 * | `track(u, …)` | in place of each `step` while another source drives the plant: its arguments, after the input applied u | Beside each `step` |
 * | `predict()` | the time update with the input applied: the integrators, the estimator, and the delay states | Always |
 * | `back_calculate(u_sat, u_ff)` | records the input the plant received, where a stage after the law clamped the command or added the feedforward u_ff | Always |
 * | `last_status()` | what the filter did with the last reading (`UpdateStatus`): `ok`, `refused` where it was not finite, or `rejected` by an `InnovationGate` | an estimator |
 * | `last_command()` | the command of the last `control()` or `step()`, or the input the last `track()` handed over from. After a `back_calculate` it is the input reported, which the next `predict()` uses, but on an `ADRC`, which keeps its command as every SISO law does | A law that keeps it: with integrators, an estimator, delay states, or an `ActuatorRateLimits` (less its feedforward where that limit is all) |
 * | `saturated()` | whether the last command is at an end of its `ActuatorLimits`, or was cut by its `ActuatorRateLimits`; read it before the next `predict()` | A law that keeps its command, and with an `ActuatorRateLimits` one with integrators |
 * | `i_term()` | the integrators' share of the command, `−K_ξ·ξ`, which the `IntegralLimits` bound: a number with one input | Integrators |
 * | `actuator_limits()`, `actuator_rate_limits()`, `integral_limits()`, `state_limits()`, `disturbance_limits()` | the limits in force, each as the design's option, absolute about an operating point | As the table under Limits says |
 * | `set_limits(opts...)` | changes the limits given from the next tick on, and keeps the others. Refused as a whole (false, nothing changed) for an end that is NaN or ±Inf, a lower end above its upper one, or a `StateLimits` this law cannot hold. One that the design of a `::Tunable` left out does not compile | Except on a `Law<kRes, T>` |
 * | `gains()` | the gain K in force, dense, by value: an `ADRC`'s too, whose `ADRCSpec` is its design's `adrc_spec` | Always |
 * | `set_gains(K)` | retunes K alone, and recomputes the integrators' anti-windup maps from it. Refused for an entry that is not finite, a K whose maps cannot be formed, on a `::Tunable` for a nonzero where the design has an exact 0, and on a law that is not `valid()` unless K is all it runs on | Except on a `Law<kRes, T>` |
 * | `set_gains(res)` | installs a redesign of the same shape: the gain, the estimator's model and gain, the target, and the tracking time. The limits and the memory stay, and a law that is not `valid()` starts on the design, limits included. Refused for a failed or continuous result, one for another `sample_time()` than a running law's, an entry that is not finite, a negative tracking time, and on a `::Tunable` for a nonzero where the design has an exact 0 | Except on a `Law<kRes, T>` |
 * | `operating_point()` | the plant's point the law runs about: .x and .u, and .y with an estimator | A design about a point |
 * | `set_operating_point(op)` | moves that point and keeps the gain, the absolute limits, and the memory. Refused for an entry that is not finite | A design about a point, except on a `Law<kRes, T>` |
 * | `state_estimate()` | the estimate x̂ of the plant's state | An estimator |
 * | `disturbance_estimate()` | the estimate d̂ of the disturbance | A disturbance model |
 * | `tracking_time()` | the integrators' back-calculation tracking time [s], 0 for conditional integration | Integrators |
 * | `reset()` | clears the integrators and the memory of the input applied, and returns the estimate to its start: the design's InitialEstimate, else 0 or the operating point, d̂ to 0. `estimator.reset(x0)` restarts the estimate elsewhere | Always |
 * | `sample_time()` | the period of the law's design [s], 0 on a law built from a gain alone | Always |
 * | `valid()` | whether the law has a design it runs | Always |
 * | `K` | the gain on [x; ξ]: a `Matrix`, or on a `constexpr` design's `Law` its nonzeros, read as `K(i, j)` | Always |
 * | `integral` | the integrators, their state in `integral.xi` | Integrators |
 * | `estimator` | the `FixedGainObserver` that estimates the state | An estimator |
 * | `target` | the steady-state target: `target.equilibrium(y_ref)` is the state and the input it holds | Tracked outputs or a `MeasuredDisturbance`, except on a `constexpr` design's `Law` whose `SetpointWeights::b` is 0 |
 *
 * @note Compare with MATLAB®'s `lqr`, `lqrd`, `lqi`, `lqg`, and `lqgtrack`.
 * @note Compare with Drake's `LinearQuadraticRegulator(system, context, Q, R)`, u = u₀ − K(x − x₀)
 *       about the context, and python-control's `create_statefbk_iosystem`, u = u_d − K(x − x_d):
 *       the same law about the point.
 *
 * @tparam S     The sizes and parts (LqShape): states, inputs, integrators, outputs, held outputs,
 *               input delay states, the filter's disturbance states (Est's), measured disturbances,
 *               move limits, the operating point's outputs, and a Handover's fade
 * @tparam Est   The estimator: a FixedGainObserver, or NoEstimator on the measured state
 * @tparam T     Scalar
 * @tparam Store Where the matrices live: in the object, dense (the default), or on a `constexpr`
 *               design's nonzeros, as `Law<kRes, T>` and its `::Tunable` name it
 */
template<LqShape S, typename Est = NoEstimator, typename T = float, typename Store = detail::HeldGains>
struct StateFeedback
    : private detail::StateFeedbackCore<S, Est, T, Store>,
      public detail::TickForms<StateFeedback<S, Est, T, Store>, typename detail::StateFeedbackCore<S, Est, T, Store>::TickShape> {
    // detail::StateFeedbackCore's comment says how each feature works and how the law is formed about a
    // point. detail::TickForms spells the forms of control, step, and track once, for this law and MPC.

    /** @brief The shared implementation. */
    using Core = detail::StateFeedbackCore<S, Est, T, Store>;

    using Forms = detail::TickForms<StateFeedback, typename Core::TickShape>; ///< The tick forms, shared with MPC

    /** @brief Constructs a law with no design: `valid()` is false and `control()` returns 0, until a design is assigned or `set_gains` installs one. */
    constexpr StateFeedback() = default;

    /**
     * @brief Runs the gain @p gain, K in u = −K·x, on the measured state, valid when every entry is finite.
     *
     * A move limit needs a design's sample period, so a law with one is not valid from a gain
     * alone.
     */
    constexpr explicit StateFeedback(const Matrix<S.nu, S.nx, T>& gain)
        requires(!Core::kEstimated && S.ni == 0 && S.nz == 0 && S.nid == 0 && S.nm == 0 && !Core::kHandover && damp::is_same_v<Store, detail::HeldGains>)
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

    using Core::actuator_limits;
    using Core::actuator_rate_limits;
    using Core::disturbance_limits;
    using Core::integral_limits;
    using Core::set_limits;
    using Core::state_limits;

    using Core::back_calculate;
    using Core::disturbance_estimate;
    using Core::gains;
    using Core::i_term;
    using Core::last_command;
    using Core::last_status;
    using Core::operating_point;
    using Core::predict;
    using Core::reset;
    using Core::sample_time;
    using Core::saturated;
    using Core::set_gains;
    using Core::state_estimate;
    using Core::valid;

    /**
     * @brief Moves the operating point to @p op, the plant's, from the next tick on, and keeps the gain, the absolute limits, and the memory.
     *
     * An `ADRC` takes the loop's `.u`, 0 when left out, and its `.y`: its states are the output and its
     * derivatives, at rest at the point, so the plant's `.x` moves nothing. Refused (false, nothing changed) for an entry that is not finite, an unused `.x`'s too.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires requires(Core& core, const design::OperatingPoint<GX, GU, GY, U>& op) { core.set_operating_point(op); }
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        if constexpr (S.family == LqFamily::adrc) {
            static_assert(detail::loop_point_fits<GU, GY>, "An ADRC's point is the loop's input and output: .u one entry, or none for 0, and .y one.");
            return detail::point_finite(op) && Core::set_operating_point(detail::chain_point<S.nx>(op)); // the plant's whole point, .x too, as every SISO law's
        } else {
            return Core::set_operating_point(op);
        }
    }

private:
    friend Forms;
    friend struct detail::Access; // the laws that run this one, on its limits as the core stores them

    // The widest tick, which every form of detail::TickForms forwards to: Given whether the call gave a
    // trajectory, absolute on a law without y_ref (the core's LqRef::trajectory) and a difference from
    // the target beside y_ref (LqRef::offset).

    /** @brief What the core takes the x_ref and u_ref of a call that gave them (@p Given) for: the trajectory on a law without y_ref, an offset beside y_ref or in place of one left out. */
    template<detail::Trajectory Given>
    static constexpr detail::LqRef ref_of = (Given == detail::Trajectory::given && Core::NR == 0) ? detail::LqRef::trajectory : detail::LqRef::offset;

    template<detail::Trajectory Given, typename X, typename R, size_t NUR>
    constexpr ColVec<S.nu, T> tick_control(const R& y_ref, const X& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<S.nm, T>& d) {
        if constexpr (S.nm > 0) {
            return Core::template control<ref_of<Given>>(y_ref, x_ref, u_ref, d);
        } else {
            return Core::template control<ref_of<Given>>(y_ref, x_ref, u_ref);
        }
    }

    template<detail::Trajectory Given, typename X, typename R, size_t NUR>
    constexpr ColVec<S.nu, T> tick_step(const R& y_ref, const X& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<S.nm, T>& d, const ColVec<Core::NIn, T>& m) {
        if constexpr (S.nm > 0) {
            return Core::template step<ref_of<Given>>(y_ref, x_ref, u_ref, d, m);
        } else {
            return Core::template step<ref_of<Given>>(y_ref, x_ref, u_ref, m);
        }
    }

    template<detail::Trajectory Given, typename X, typename R, size_t NUR>
    constexpr void tick_track(
        const ColVec<S.nu, T>& u, const R& y_ref, const X& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<S.nm, T>& d, const ColVec<Core::NIn, T>& m
    ) {
        if constexpr (S.nm > 0) {
            Core::template track<ref_of<Given>>(u, y_ref, x_ref, u_ref, d, m);
        } else {
            Core::template track<ref_of<Given>>(u, y_ref, x_ref, u_ref, m);
        }
    }
};

/** @brief StateFeedback law{res}: the sizes, scalar, filter, and target of design::state_feedback's result. */
template<LqShape S, typename T, typename Observer>
StateFeedback(const design::StateFeedbackResult<S, T, Observer>&) -> StateFeedback<S, detail::lq_estimator_t<Observer, T>, T, detail::HeldGains>;

/** @brief StateFeedback law{K}: the sizes of a gain matrix, on the measured state. */
template<size_t NU, size_t NX, typename T>
StateFeedback(const Matrix<NU, NX, T>&) -> StateFeedback<LqShape{.nx = NX, .nu = NU}, NoEstimator, T>;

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
template<LqShape S, typename U, typename Observer>
struct law_family<design::StateFeedbackResult<S, U, Observer>> {
    template<typename T, typename Est, typename Store>
    using with = StateFeedback<S, Est, T, Store>; ///< StateFeedback with the filter @p Est on the store @p Store
    template<const auto& Res, typename T>
    using dense = with<T, lq_estimator_t<Observer, T>, HeldGains>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = with<T, typename filter_on_design<Res, T, Observer, Storage::members>::type, LqStore<Res, T, Storage::members>>; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = with<T, typename filter_on_design<Res, T, Observer, Storage::constants>::type, LqStore<Res, T, Storage::constants>>; ///< On the design's nonzeros, as constants of the type
};

/** @brief The kinds of LQ design, each named by the alias of StateFeedback that runs it. */
enum class LQKind : unsigned char {
    lqr,  ///< No filter, no integrators
    lqi,  ///< Integrators, no filter
    lqg,  ///< A filter and no integrators, with or without a disturbance model
    lqgi, ///< A filter and integrators
    adrc  ///< design::adrc's (LqFamily::adrc)
};

/** @brief The sizes and the kind of an LQ design @p R, for the refusals of its alias (none for other types). */
template<typename R>
struct lq_design_of {};

/** @brief Those of design::state_feedback's result. */
template<LqShape S, typename U, typename Observer>
struct lq_design_of<design::StateFeedbackResult<S, U, Observer>> {
    using Scalar = U;                        ///< The design's scalar
    using Est = lq_estimator_t<Observer, U>; ///< The filter its law runs, NoEstimator for none

    static constexpr LqShape shape = S; ///< Its sizes and parts

    /** @brief The alias that runs it. */
    static constexpr LQKind kind = (S.family == LqFamily::adrc) ? LQKind::adrc
                                 : !runs_filter<Est>            ? (S.ni > 0 ? LQKind::lqi : LQKind::lqr)
                                                                : (S.ni > 0 ? LQKind::lqgi : LQKind::lqg);
};

/** @brief The refusal of a design @p R of another kind by the alias of `Kind`: its message names the options that make a design that kind. */
template<typename R, LQKind Kind>
consteval bool refuse_lq_kind() {
    if constexpr (Kind != LQKind::adrc && lq_design_of<R>::kind == LQKind::adrc) {
        static_assert(sizeof(R) == 0,
                      "law{res}: res is design::adrc's, which ADRC law{res} runs (or Law<kRes, T>, or StateFeedback law{res}). LQR, LQI, LQG, and LQGI run "
                      "design::state_feedback's.");
    } else if constexpr (Kind == LQKind::lqr) {
        static_assert(sizeof(R) == 0,
                      "LQR law{res}: res is not an LQR's design, which has no filter, IntegralAction or disturbance model among design::state_feedback's "
                      "options. Name its kind, LQI (an IntegralAction), LQG (a KalmanNoise, ObserverPoles or ObserverGain, with or without a disturbance "
                      "model) or LQGI (an IntegralAction and a filter), or deploy it as StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::lqi) {
        static_assert(sizeof(R) == 0,
                      "LQI law{res}: res is not an LQI's design, which has an IntegralAction{.Q = ...} and no filter among design::state_feedback's "
                      "options. Give it those, or deploy it as StateFeedback law{res}, which runs every kind (LQGI: an IntegralAction and a filter).");
    } else if constexpr (Kind == LQKind::lqg) {
        static_assert(sizeof(R) == 0,
                      "LQG law{res}: res is not an LQG's design, which has a filter among design::state_feedback's options, a KalmanNoise, ObserverPoles "
                      "or an ObserverGain, with or without a disturbance model, and no IntegralAction (LQGI). Give it a filter, or deploy it as "
                      "StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::lqgi) {
        static_assert(sizeof(R) == 0,
                      "LQGI law{res}: res is not an LQGI's design, which has an IntegralAction{.Q = ...} and a filter, a KalmanNoise, ObserverPoles or "
                      "an ObserverGain, among design::state_feedback's options. Give it both, or deploy it as StateFeedback law{res}, which runs every "
                      "kind.");
    } else if constexpr (Kind == LQKind::adrc) {
        static_assert(sizeof(R) == 0,
                      "ADRC law{res}: res is not design::adrc's. Deploy a design::state_feedback design by its kind's name (LQR, LQI, LQG, or LQGI) or as "
                      "StateFeedback law{res}.");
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

/**
 * @brief The shape of the filter of an LQ law of the shape @p S: on the law's model and inputs, about
 *        the plant's point where the law runs about one (each operand a prvalue: g++ 13 has an
 *        internal error on S passed to a function, or on an lvalue and a literal in one conditional)
 */
template<LqShape S>
inline constexpr ObserverShape lq_filter_shape = ObserverShape{
    .nx = S.nxl(),
    .nu = S.nu + S.nm,
    .ny = S.ny,
    .nxp = (S.nyp > 0) ? size_t{S.nx} : size_t{0},
    .nup = (S.nyp > 0) ? size_t{S.nu} : size_t{0},
    .nidp = (S.nyp > 0) ? size_t{S.nid} : size_t{0},
};

/** @brief The filter of a refused design's law of the shape of LQG or LQGI: a filter on the law's model (LQR and LQI have none). */
template<LqShape S, typename U>
using refused_lq_filter = FixedGainObserver<lq_filter_shape<S>, U>;

/**
 * @brief The shape of a refused design's law of the alias of @p Kind: the design's @p s, with no
 *        integrators and no held outputs for LQR, LQG, and ADRC, and for LQI and LQGI the design's
 *        integrators, at least one, each on a held output; with no disturbance states, as its
 *        filter (refused_lq_filter) has none, and of the family the alias runs.
 */
template<LQKind Kind>
[[nodiscard]] consteval LqShape refused_lq_shape(LqShape s) {
    const bool   integral = Kind == LQKind::lqi || Kind == LQKind::lqgi;
    const size_t ni = (s.ni > 0) ? s.ni : 1;
    s.ni = integral ? ni : 0;
    s.nz = integral ? ni : 0;
    s.nd = 0;
    s.family = (Kind == LQKind::adrc) ? LqFamily::adrc : LqFamily::state_feedback;
    return s;
}

} // namespace detail

// `LQR law{res}`, `LQI`, `LQG`, `LQGI`, and `ADRC` of a design of another kind: a law of that
// alias's shape on the store detail::LQKindRefused, which refuses it in words. Each guide is less
// specialized than the design's own, which StateFeedback law{res} and the alias of the design's
// own kind take; each deduces through one alias only.

/** @brief LQR law{res} of a design of another kind: refused, naming the options of each kind. */
template<detail::lq_design_not_of<detail::LQKind::lqr> R>
StateFeedback(const R&) -> StateFeedback<
    detail::refused_lq_shape<detail::LQKind::lqr>(detail::lq_design_of<R>::shape),
    NoEstimator,
    typename detail::lq_design_of<R>::Scalar,
    detail::LQKindRefused<R, detail::LQKind::lqr>>;

/** @brief LQI law{res} of a design of another kind: refused, naming IntegralAction. */
template<detail::lq_design_not_of<detail::LQKind::lqi> R>
StateFeedback(const R&) -> StateFeedback<
    detail::refused_lq_shape<detail::LQKind::lqi>(detail::lq_design_of<R>::shape),
    NoEstimator,
    typename detail::lq_design_of<R>::Scalar,
    detail::LQKindRefused<R, detail::LQKind::lqi>>;

/** @brief LQG law{res} of a design of another kind: refused, naming the filter's options. */
template<detail::lq_design_not_of<detail::LQKind::lqg> R>
StateFeedback(const R&) -> StateFeedback<
    detail::refused_lq_shape<detail::LQKind::lqg>(detail::lq_design_of<R>::shape),
    detail::refused_lq_filter<detail::lq_design_of<R>::shape, typename detail::lq_design_of<R>::Scalar>,
    typename detail::lq_design_of<R>::Scalar,
    detail::LQKindRefused<R, detail::LQKind::lqg>>;

/** @brief LQGI law{res} of a design of another kind: refused, naming IntegralAction and the filter's options. */
template<detail::lq_design_not_of<detail::LQKind::lqgi> R>
StateFeedback(const R&) -> StateFeedback<
    detail::refused_lq_shape<detail::LQKind::lqgi>(detail::lq_design_of<R>::shape),
    detail::refused_lq_filter<detail::lq_design_of<R>::shape, typename detail::lq_design_of<R>::Scalar>,
    typename detail::lq_design_of<R>::Scalar,
    detail::LQKindRefused<R, detail::LQKind::lqgi>>;

/** @brief ADRC law{res} of a design::state_feedback design: refused, naming the aliases that run it. */
template<detail::lq_design_not_of<detail::LQKind::adrc> R>
StateFeedback(const R&) -> StateFeedback<
    detail::refused_lq_shape<detail::LQKind::adrc>(detail::lq_design_of<R>::shape),
    detail::refused_lq_filter<detail::lq_design_of<R>::shape, typename detail::lq_design_of<R>::Scalar>,
    typename detail::lq_design_of<R>::Scalar,
    detail::LQKindRefused<R, detail::LQKind::adrc>>;

} // namespace damp
