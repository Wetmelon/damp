// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file state_feedback_core.hpp
 * @brief The runtime the LQ laws share: detail::StateFeedbackCore, one tick with every feature
 *        (integral action, a filter, a steady-state target, delay states) optional
 *
 * The runtime built on it is StateFeedback (state_feedback_runtime.hpp), which LQR, LQI, LQG and
 * LQGI (lqr.hpp, lqi.hpp, lqg.hpp, lqgi.hpp) alias; the design that feeds it is
 * design::state_feedback (state_feedback.hpp), and the types it hands it are in
 * state_feedback_types.hpp. The store of a Law<kRes, T> is in lq_law.hpp, beside this header.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/handover_fade.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/holds.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief What a tick's x_ref and u_ref are to an LQ law. */
enum class LqRef : uint8_t {
    offset,     ///< An offset added to what the law holds without them: the target's steady state, or the operating point
    trajectory, ///< The planned trajectory itself, in absolute units, the point not added (a law without y_ref)
};

/** @brief The frame an LQ law forms its command in: of x* and u*, and of the state it compares with them. */
enum class LqFrame : uint8_t {
    absolute,    ///< x* and u* in x's and u's own units: a target's, a trajectory's, an estimator's anchor
    about_point, ///< x* and u* about the operating point: u_op adds to u*, and a measured state's x_op comes off first
};

/**
 * @brief The integral action of a law: the integrators, the integrated outputs Ci (on the
 *        measurement) and their feedthrough Ci·D, the per-sample step, the error and the unclamped
 *        command held for the next predict, with an estimator the measurement held from the last
 *        update (NYH = NY; 0: none), and the maps the anti-windup moves them through. Their limits
 *        are the law's (StateFeedbackLimits::integral).
 *        The step is a member where @p Parts holds LqParts::integrator_step, and a constant of the type on a `constexpr`
 *        design's Law, which reads it from its store (StateFeedbackCore::integrator_step).
 */
template<
    size_t NI, size_t NC, size_t NU, size_t NYH, typename T, typename CiMatrix = Matrix<NI, NC, T>, typename CiuMatrix = Matrix<NI, NU, T>, typename UnwindMatrix = Matrix<NI, NU, T>,
    typename UnseenMatrix = Matrix<NI, NI, T>, LqParts Parts = LqParts::integrator_step, typename PairedMatrix = Matrix<NI, NU, T>>
struct IntegralAction {
    using HeldY = maybe<(NYH > 0), ColVec<NYH, T>, LqSlot::held_y>;
    using Step = maybe<has(Parts, LqParts::integrator_step), T, LqSlot::integrator_step>; ///< The per-sample gain, where held

    ColVec<NI, T>                      xi{};                          ///< Integral of the tracking error
    [[no_unique_address]] CiMatrix     Ci{};                          ///< Integrated outputs: e = y_ref − Ci·(measurement)
    [[no_unique_address]] CiuMatrix    Ci_u{};                        ///< Ci·D: the integrated outputs' feedthrough of the input
    [[no_unique_address]] Step         step{held_or_off<Step>(T{1})}; ///< Per-sample integrator gain: the design's Ts (xi += Ts·e ≈ ∫e dt); none on a `constexpr` design's Law, whose is the type's
    ColVec<NI, T>                      e{};                           ///< Error held from control for the next predict, before the input's feedthrough (after a predict, the feedthrough Ci·D·u of the input it took: a second integrates 0)
    [[no_unique_address]] HeldY        y{};                           ///< Measurement from the last update (with an estimator)
    ColVec<NU, T>                      asked{};                       ///< The law's last command before its limits, and the feedforward a back_calculate reported added outside it: what the applied input is compared with (moved with ξ by each predict, to the command asked at the new ξ)
    [[no_unique_address]] UnwindMatrix unwind{};                      ///< (∂u/∂ξ)⁺: what back-calculation moves ξ by per unit of a clamp's excess, and conditional integration per unit of what the inputs keep of the push (dense, or a constant of a Law<kRes, T>)
    [[no_unique_address]] UnseenMatrix unseen{};                      ///< N = I − (∂u/∂ξ)⁺·∂u/∂ξ, the directions of ξ no input sees, which conditional integration gives their whole step (none with one input and one integrator; on a `constexpr` design's store none where ∂u/∂ξ has full column rank)
    [[no_unique_address]] PairedMatrix paired{};                      ///< With integrators paired with inputs, 1/(∂u/∂ξ)ⱼᵢ at (i, j) for the input j paired with integrator i: what both anti-windups move ξ by per unit of a clamp's excess in place of (∂u/∂ξ)⁺ (none with one input and one integrator; on a `constexpr` design's store none without a pairing)
};

/** @brief The fade of an LQ law designed with a Handover (HandoverFade): its mismatch a column of the inputs. */
template<size_t NU, typename T, FadeParts Parts>
using LqHandoverFade = HandoverFade<ColVec<NU, T>, T, Parts, LqSlot::fade_decay>;

/**
 * @brief A move limit as an LQ law holds it: the ActuatorRateLimits' box, per second, its move over
 *        the period each tick moves over (MoveLimit), and that period. The tick bounds the move by
 *        the move box, formed where the rate or the period is set.
 */
template<size_t N, typename T>
struct RateLimit {
    MoveLimit<N, T> limit{};      ///< The limits on the command's rate, in u's units per second, and on one tick's move at the period (default unbounded)
    T               period{T{0}}; ///< [s] The law's T_s, the design's (a set_gains redesign's from then on)

    /** @brief The rate box @p rate per second over the period @p Ts [s]. */
    constexpr void set(const Bounds<N, T>& rate, T Ts) {
        limit = MoveLimit<N, T>(rate, Ts);
        period = Ts;
    }
};

/** @brief The entry of y_ref each of @p N integrators reads, as a member a redesign replaces. */
template<size_t N>
struct HeldEntries {
    damp::array<size_t, N> entries{}; ///< By integrator

    /** @brief Whether the tick can read a design's list @p list of @p references entries: none past them. */
    [[nodiscard]] static constexpr bool fits(const damp::array<size_t, N>& list, size_t references) {
        for (size_t i = 0; i < N; ++i) {
            if (list[i] >= references) {
                return false;
            }
        }
        return true;
    }

    /** @brief Read the entries @p list from now on. */
    constexpr void take(const damp::array<size_t, N>& list) { entries = list; }

    /** @brief The integrators' entries of a reference, or rows of a map to it, @p m. */
    template<size_t R, size_t C, typename T>
    constexpr Matrix<N, C, T> of(const Matrix<R, C, T>& m) const {
        Matrix<N, C, T> out{};
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = 0; j < C; ++j) {
                out(i, j) = m(entries[i], j);
            }
        }
        return out;
    }
};

/**
 * @brief Where a state-feedback law keeps its matrices: in the object, dense, any value at run
 *        time. The store of `Law<kRes, T>::Dense` and of a law built from a design at run time;
 *        its products are dense, every entry a term.
 */
struct HeldGains {
    static constexpr bool    constant = false;               ///< The matrices are members
    static constexpr Checked checked = Checked::at_run_time; ///< The design is checked at run time: valid() reports it
    static constexpr bool    actuator_limited = true;        ///< The box on u is held, unbounded by default
    static constexpr bool    integral_limited = true;        ///< The box on the integrators is held, unbounded by default
    static constexpr bool    disturbance_limited = true;     ///< The box on d̂ is held, unbounded by default
    static constexpr bool    feedforward = true;             ///< The reference's feedforward beside the integrators is held, at a reference weight of 0 too: set_gains(res) may install another
    static constexpr bool    pairing_held = true;            ///< Whether the integrators are paired with inputs is held, as a redesign's set_gains(res) sets it

    template<size_t R, size_t C, typename T>
    using K = Matrix<R, C, T>; ///< The gain
    template<size_t R, size_t C, typename T>
    using Ci = Matrix<R, C, T>; ///< The integrated outputs
    template<size_t R, size_t C, typename T>
    using Ci_u = Matrix<R, C, T>; ///< Their feedthrough
    template<size_t N>
    using Entries = HeldEntries<N>; ///< The entry of y_ref each integrator reads
    template<size_t R, size_t C, typename T>
    using Unwind = Matrix<R, C, T>; ///< What back-calculation moves the integrators by
    template<size_t R, size_t C, typename T>
    using Unseen = Matrix<R, C, T>; ///< The integrators' directions no input sees
    template<size_t R, size_t C, typename T>
    using Paired = Matrix<R, C, T>; ///< The map of the integrators paired with inputs
    template<size_t R, size_t C, typename T>
    using TargetD = Matrix<R, C, T>; ///< The target per unit d̂
    template<size_t R, size_t C, typename T>
    using TargetR = Matrix<R, C, T>;  ///< The target per unit y_ref
    using TargetOwn = Matrix<0, 0>;   ///< None: the target is not folded
    using TargetGain = Matrix<0, 0>;  ///< None: the target is not folded
    using TargetOuter = Matrix<0, 0>; ///< None: the target is not folded
    template<size_t N, typename T>
    using TargetOffset = ColVec<N, T>; ///< The target's offset about an operating point
    template<size_t N, typename T>
    using Demand = detail::DemandTerms<N, T>; ///< The limit on what the outer terms ask of a state
    template<size_t N, typename T>
    using PointX = ColVec<N, T>; ///< The operating point's x
    template<size_t N, typename T>
    using PointU = ColVec<N, T>; ///< The operating point's u
    template<size_t N, typename T>
    using PointR = ColVec<N, T>; ///< The reference at the point (point_reference): the integrators' on the measured state, or a target's
    template<size_t N, typename T>
    using PointZ = ColVec<N, T>; ///< The feedforward's reference at the point, beside integrators
    template<size_t R, size_t C, typename T>
    using PointMap = Matrix<R, C, T>; ///< The reference's map of y, for set_operating_point
};

/** @brief HeldGains for a design whose demand limit nests @p NC caps (DemandLimits): the limit holds them all. */
template<size_t NC>
struct HeldDemandCaps : HeldGains {
    template<size_t N, typename T>
    using Demand = detail::DemandTerms<N, T, NC>; ///< The caps on what the outer terms ask of a state
};

/** @brief The dense store of a design whose demand limit has @p NC caps: HeldGains for one or none. */
template<size_t NC>
using held_gains_t = damp::conditional_t<(NC > 1), HeldDemandCaps<NC>, HeldGains>;

/**
 * @brief The operating point as a law holds it: x_op on a measured state (a filter holds its own),
 *        u_op, y_ref at the point where the reference reads an offset there (point_reference), and the
 *        reference's map of y that set_operating_point forms it from. Each is a member, or a
 *        constant of the type on a `constexpr` design's Law, whose zeros are no code.
 */
template<typename XS, typename US, typename RS, typename ZS, typename MapS>
struct LawPoint {
    [[no_unique_address]] XS   x{};     ///< x_op (a measured state)
    [[no_unique_address]] US   u{};     ///< u_op
    [[no_unique_address]] RS   y_ref{}; ///< y_ref at the point
    [[no_unique_address]] ZS   z{};     ///< The feedforward's y_ref at the point, beside integrators: y_op of the tracked outputs
    [[no_unique_address]] MapS map{};   ///< y_ref's map of y (members only)
};

/**
 * @brief The implementation of the state-feedback runtime: u = u* − K·(x̂ − x*), every feature
 *        optional and free when off.
 *
 * StateFeedback wraps it, exposing the update, controls, steps and tracks its design has.
 *
 * | Feature | Parameter | Off |
 * | --- | --- | --- |
 * | integral action on y_ref − Ci·y | NI, NY | 0 |
 * | estimator (FixedGainObserver with design::kalman's gain, disturbance model) | Est | NoEstimator: the state is measured |
 * | steady-state target for y_ref, under the disturbance model if there is one (SteadyStateTarget) | NZ | 0 |
 * | input delay states: the inputs applied over the last NID periods, held by the law (a measured state) | NID | 0 |
 * | a measured disturbance d: the target under it, and the filter's known input after u | NMD | 0 |
 * | limits on the command and on the integrators | @ref limits and `set_limits`: actuator, integral | unbounded |
 * | a limit on the command's rate, per second (ActuatorRateLimits) | NDU, then @ref limits and `set_limits`: actuator_rate | 0: none |
 * | back-calculation for the integrators against a clamp | @ref tracking_time (the design's; a redesign's through set_gains) | 0: conditional integration |
 * | a limit on the disturbance estimate d̂ (ND > 0) | @ref limits and `set_limits`: disturbance | unbounded |
 * | a limit on what the outer terms ask of one state (DemandLimit) | @ref limits and `set_limits`: demand | off |
 * | a fade of the mismatch after a @ref track (design::Handover) | Parts: Holds::handover | Holds::none: the first step is the law's own command |
 * | an operating point: absolute x, y, y_ref and u about it | NYP | 0: none, the model's own units |
 *
 * About an operating point (a design on a linearization, or with an OperatingPoint option) the
 * gain, the filter and the target's maps are the deviation model's, and everything the law takes
 * and reports is in absolute units; the offsets from the point live inside it. On a measured state
 * the deviation is x − x_op, each delay state's v − u_op, and the delay states start at u_op (the
 * inputs sent before, as the deviation law's 0); a filter takes the absolute reading and input and
 * forms y − y_op and u − u_op itself (FixedGainObserver), its estimate absolute where it is read
 * out, and the law reads the deviation it stores in place (at_command()). The command is
 * u_op + δu, and the input applied, the move's base and the command the integrators compare it
 * with start at u_op. y_ref is in y's units. The target read out is absolute, its offset added
 * (SteadyStateTarget::equilibrium, the same as design::detail::steady_state_target's on the same
 * plant and point), and the law runs on its move from the point with y_ref − y_op; with a disturbance
 * model the filter is anchored on it in absolute units. Integrators on the measured state take the reference's
 * value at the point off y_ref (point_reference) and integrate y_ref − y with y the model's output there;
 * through a filter they read the reading itself, y_ref − y, which needs no offset. In a form with y_ref,
 * x_ref and u_ref add to the target's steady state (to the point on a law with no
 * target): a difference, in x's and u's units, with no point in it. In a form without y_ref they are
 * the planned trajectory itself, absolute (the trajectory forms, LqRef::trajectory), and without them the law
 * regulates to the point. The limits are absolute too: those on u and the integrators'
 * anti-windup are the absolute command's, unchanged, and a DemandLimit's ends are values of x_s,
 * which the law holds less x_op on that state, formed where the limit or the point is set
 * (detail::demand_box_about); d̂ is a difference and has no point. A `constexpr` design's Law
 * holds the point, the target's offset and that box as constants of the type, an entry at 0 no
 * code, and a law without a point has none: no storage and no work.
 *
 * One tick is @ref step(): @ref predict (the time update with the input @ref back_calculate
 * recorded, else the last command), then @ref update with the measurement at sample k (the
 * state itself without an estimator), then @ref control, which returns u_k. Discrete-time
 * index: predict uses the input held over [k−1, k); update consumes m_k; control emits u_k.
 * The low-latency ISR is update(m_k) → control → write → back_calculate(u) → predict(): the
 * trailing predict is the next sample's time update. For a measured-state LQR, predict is
 * empty, and step(x) hands x straight to the law without keeping it: a control() after a step()
 * reads the state the last update() gave.
 *
 * While another source drives the plant (an operator, another law), @ref track(u, …) takes step's
 * place, its arguments step's with the input applied first: the same predict and update, then,
 * instead of a command, the memory that makes control at this state, with these arguments, return
 * u. u is the applied input the next predict takes (as back_calculate(u) records it): the filter
 * predicts with it, and with the measured d, so d̂ keeps learning the load, the input's delay
 * states hold it, and a move limit (NDU > 0) is about it, so the first command after a track moves
 * at most actuator_rate from u. The integrators are preloaded through (∂u/∂ξ)⁺, the map
 * back-calculation moves them by, so that the command before the clamps is u: exactly with at
 * least as many integrators as inputs, the least-squares ξ (the command nearest u, Euclidean in
 * u's units) with fewer, then clamped into the integrators' limits, which leaves the command short
 * of u by what that clamp took. They compare the applied u with u itself at the next predict, so
 * they neither hold nor unwind on the gap between the law's command and u. A u outside the input
 * limits is one the law cannot emit: the preload is toward u clamped into them, the input the first
 * command hands over from, while the filter, the delay states and the move limit take the u the
 * plant received. There is no mode: the law tracks for as long as the caller calls track, and the
 * first step after it hands over. track adds no storage and no work to step. It runs the law once
 * (twice with integrators, the second at the preloaded ξ): the law's own command at this state is
 * what it returns, u's mismatch with it the bump a handover without a preload would make. A
 * law ticked update → control → write → back_calculate → predict calls predict() once after the
 * last track, as step does at its start.
 *
 * A law with nothing to preload (LQR, LQG, one with a disturbance model away from a steady state)
 * hands over with the bump of its own command, within a move limit's box about u, unless its
 * design took a design::Handover (Holds::handover): then its first command after a track stores
 * e = u_tracked − u_law, u_tracked clamped into the actuator limits, and adds it, e decaying by
 * exp(−Ts/fade_time) each tick; the sum is clamped into the limits, and the integrators take e as a
 * feedforward, not as saturation (an LQI's, for what its preload leaves). Without it there is no
 * storage and no per-tick work for it.
 *
 * With input delay states (NID > 0, a design on a plant whose input arrives late) the law's model is
 * [x; v(k−1); …; v(k−NID)]. On a measured state update takes the plant state x, and the law holds
 * the inputs it applied: @ref predict shifts the input back_calculate recorded (else the last
 * command) into the first delay state, so it runs every tick, as step does. A filter carries them as
 * states of its model, shifted by its own predict. The reference point of a delay state is u*: an
 * input held there is the one the law would send at the reference, so x_ref is the plant's.
 *
 * The law:
 * - about a reference point (x*, u*): u = u* − K·[x̂ − x*; xi]; x* = 0, u* = 0 is the regulator
 *   (the operating point about one);
 * - with a target and no disturbance model (TrackedOutputs): the target's steady state for y_ref,
 *   x_t = Nₓ·y_ref and u_t = Nᵤ·y_ref, adds to (x*, u*);
 * - with a disturbance model (ND > 0): the target is the steady state that holds the controlled
 *   outputs at y_ref under d̂, taken about (x*, u*); the estimator runs in deviations from it
 *   (SteadyStateTarget::anchor), and u = u_a − K·(x̂ − x_a) at the deviation the command meets;
 * - with integral action, on the tracked outputs its design lists (NI ≤ NR, the others in
 *   feedforward alone or under a disturbance model): the target's steady state for y_ref, the
 *   integrated entries scaled by the design's reference weight
 *   (IntegralAction::reference_weight, folded into the target's map), adds to (x*, u*) in
 *   feedforward, outside the loop, and xi integrates y_ref − Ci·y, xi += Ts·(y_ref − Ci·y) per tick (xi ≈ ∫e dt),
 *   y = C·x + D·u the output over the period, u the input applied over it (the design's model):
 *   control holds the part it knows, y_ref − Ci·C·x (from the measured state, or from the
 *   measurement less the feedthrough D·u of the input it was taken under), and @ref predict
 *   subtracts Ci·D·u for the input applied, then advances xi by the part of its step that the
 *   applied input leaves it where the actuator clamped (conditional integration, decided per
 *   input: none of the step's push on an input past its limit by more than that push, so the
 *   command rests on the limit, and all of it on an input no clamp cut), or
 *   with a @ref tracking_time advances it and pulls it toward the value that asks for the input
 *   applied (back-calculation), and clamps xi into the integrators' limits;
 * - with a measured disturbance (NMD > 0): the target is the steady state under it too, x_t and
 *   u_t moving with d (under [d̂; d] with a disturbance model, which then estimates only what d
 *   does not account for); a regulator takes the steady state under d that holds every output at 0. The control and step that take d record it, and a filter's next
 *   @ref predict holds it over the period with the input, as the plant does;
 * - within limits (design::StateFeedbackLimits): @ref control returns the command clamped into
 *   input, and that is the input the next @ref predict takes as applied unless @ref back_calculate
 *   recorded another. With a move limit (NDU > 0) the command is first clamped into
 *   u_prev + actuator_rate·Ts, actuator_rate in u's units per second (move_bound, formed where the
 *   limit or Ts is set, not on each tick: MoveLimit), u_prev the law's
 *   share of the input applied last tick (back_calculate's, else the last command; 0 after
 *   construction and @ref reset, u_op about a point, as an MPC's held input), and where the two boxes do not meet the
 *   actuator box wins. The integrators compare the applied input with
 *   the command before either clamp, so they hold against the law's own limits as against a clamp
 *   downstream, and a filter and the delay states move on the clamped command. @ref limits
 *   reads the limits and @ref set_limits moves them at run time, for a rail that moves, and
 *   refuses one that is not a box. demand bounds what the outer terms ask of one state
 *   (DemandLimit), and the integrators hold against it the same way. With a disturbance model,
 *   @ref update clamps d̂ into disturbance, so a load past it (a wall the plant is held
 *   against) does not wind d̂, and with it the target, up the way an integrator would.
 *
 * A failed or continuous design leaves the law invalid at run time: valid() is false and control
 * returns 0, as every law does (when constant-evaluated it does not compile). So does default
 * construction, which gives a law with no design: it runs once a design is assigned, or a
 * set_gains installs one (set_gains(K) where K is all the law runs on, an LQR's).
 *
 * Readings, references and reported inputs are the caller's to check: a NaN or ±Inf that reaches
 * the law stays in its memory (the integrators, a filter's estimate and its anchor) until that is
 * reset. @ref reset clears the integrators and the input memory and returns a filter's estimate
 * to its start (the design's InitialEstimate, else 0 or the operating point); a filter restarts
 * elsewhere with estimator.reset(x0, d0) (absolute, as state_estimate() reports it), or the whole
 * law with `law = decltype(law){}`. damp::isfinite tests on the
 * bits, so it holds under -ffast-math.
 *
 * @see "Optimal Control" (Anderson & Moore, 1990), §4.1 and §8
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation anti-windup
 *
 * @tparam NX  Plant states
 * @tparam NU  Inputs
 * @tparam T   Scalar
 * @tparam NI  Integrators (0: none)
 * @tparam NY  Measured outputs (with no estimator, the outputs the integrators read through C)
 * @tparam Est Estimator: FixedGainObserver (design::observer's fixed gain: Kalman, placed or given), or NoEstimator for a measured state
 * @tparam NZ  Controlled outputs of the steady-state target (0: none)
 * @tparam Store Where the matrices live: HeldGains (dense members), or a `constexpr` design's: its nonzeros as members (Law<kRes, T>::Tunable) or as constants of the type (Law<kRes, T>), detail::LqStore, each product masked by the design's zeros (detail::sparse_mul)
 * @tparam NID Input delay states the law holds, NID·NU states after the plant's (0: none)
 * @tparam NMD  Measured-disturbance inputs (0: none): a filter takes them after u
 * @tparam NDU  Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam Parts What the law holds beyond its gains (damp::Holds): Holds::handover, the fade of the mismatch after a track (design::Handover). Its operating point is NYP's
 * @tparam NYP  The operating point's outputs, the plant's NY, for a design about one (0: none)
 */
template<size_t NX, size_t NU, typename T, size_t NI, size_t NY, typename Est, size_t NZ, typename Store = HeldGains, size_t NID = 0, size_t NMD = 0, size_t NDU = 0, Holds Parts = Holds::none, size_t NYP = 0>
struct StateFeedbackCore {
    using Traits = detail::estimator_traits<Est>;
    static constexpr bool   kEstimated = Traits::present;                                                           ///< A filter estimates the state
    static constexpr size_t NXL = NX + (NID * NU);                                                                  ///< The law's model: the plant, then its input delay states
    static constexpr size_t ND = Traits::ND;                                                                        ///< Disturbance states of the estimator
    static constexpr size_t NXE = kEstimated ? Traits::NXE : NXL;                                                   ///< The filter's model before the disturbance (the law's without one)
    static constexpr size_t NIn = kEstimated ? NY : NX;                                                             ///< What update takes: y, or the plant state
    static constexpr size_t NM = kEstimated ? NY : NXL;                                                             ///< What the integrators read: y, or the law's state
    static constexpr size_t NR = (NZ > 0) ? NZ : NI;                                                                ///< The reference y_ref: the tracked outputs (0: none)
    static constexpr bool   kSelected = NI > 0 && NI < NR;                                                          ///< The integrators are on some of the tracked outputs: they read their entries of y_ref (integrated_)
    using TickShape = detail::TickShape<T, NU, NX, NMD, NIn, part_if(NR > 0, TickParts::reference), ColVec<NR, T>>; ///< What the ticks take: the forms of detail::TickForms
    static constexpr bool kHandover = has(Parts, Holds::handover);                                                  ///< The command fades the mismatch after a track (design::Handover)
    static_assert(!has(Parts, Holds::point), "An LQ law's operating point is its NYP, the point's outputs: its Holds names a Handover alone, Holds::handover.");
    static_assert(!kEstimated || Traits::NXE >= NXL, "The estimator is on the law's model, the delay states of late readings after it.");
    static_assert(NI <= NR, "Each integrator is on a tracked output.");
    static_assert(NI == 0 || ND == 0 || NI < NR, "Integral action and a disturbance model each remove the offset of their own tracked outputs.");
    static_assert(ND == 0 || NZ > 0, "A disturbance model tracks through its steady-state target.");
    static_assert(!kEstimated || Traits::NUK == NU + NMD, "The filter takes the inputs, then the measured disturbance: design::state_feedback's with a MeasuredDisturbance.");
    static_assert(NDU == 0 || NDU == NU, "A move limit bounds every input: an ActuatorRateLimits on the plant's NU.");
    static constexpr bool   kFeedforward = NI == 0 || NMD > 0 || ND > 0 || Store::feedforward;                                                          ///< The target takes y_ref: beside integrators, unless a `constexpr` design fixes their reference weight at 0
    static constexpr size_t NZT = kFeedforward ? NZ : 0;                                                                                                ///< The outputs the target holds at y_ref
    static constexpr bool   kTarget = (NZT > 0) || (NMD > 0);                                                                                           ///< A steady-state target: for y_ref, or under a measured d
    static constexpr bool   kFolded = Store::constant && kTarget && ND == 0;                                                                            ///< The target is folded into a gain on [d; y_ref] (TargetFold): constants of the type, and no filter that reads x_t
    static constexpr bool   kRecord = (NI > 0) || kEstimated || (NID > 0);                                                                              ///< The law keeps the applied input
    static constexpr bool   kGainOnly = !kEstimated && (NI == 0) && !kTarget && (NDU == 0) && !kHandover;                                               ///< K is all the law runs on: no filter, integrators, target, move limit (its period is a design's T_s) or handover fade
    using Record = damp::conditional_t<kRecord, detail::AppliedRecord<NU, T, part_if(NDU > 0, LqParts::applied_feedforward)>, detail::NoAppliedRecord>; ///< The input applied, the feedforward where the move reads it

    using KStore = Store::template K<NU, NXL + NI, T>;                   ///< The gain's store: dense, its nonzeros as members, or constants of the type
    using CiStore = Store::template Ci<NI, NM, T>;                       ///< The integrated outputs' store
    using CiuStore = Store::template Ci_u<NI, NU, T>;                    ///< Their feedthrough's store
    using UnwindStore = Store::template Unwind<NI, NU, T>;               ///< The back-calculation map's store
    using UnseenStore = Store::template Unseen<NI, NI, T>;               ///< The store of N, the integrators' directions no input sees
    using PairedStore = Store::template Paired<NI, NU, T>;               ///< The store of the map of the integrators paired with inputs
    using TargetDStore = Store::template TargetD<NXE + NU, ND + NMD, T>; ///< The target's map of d̂ (then d)
    using TargetRStore = Store::template TargetR<NXE + NU, NZT, T>;      ///< The target's map of y_ref
    /** @brief The target's stores about a point where the law holds them as members: the offset, and y_ref at the point only where the target anchors a filter on [x; d] (ND > 0); with a measured d alone nothing reads it. */
    struct HeldTargetPoint {
        using Offset = Store::template TargetOffset<NXE + NU, T>;                                    ///< The offset
        using Reference = detail::maybe<(ND > 0), ColVec<NZT, T>, detail::LqSlot::target_reference>; ///< y_ref at the point
    };
    using TargetOffsetStore = damp::conditional_t<Store::constant, typename Store::template TargetOffset<NXE + NU, T>, HeldTargetPoint>; ///< The target's offset about an operating point (on a `constexpr` design's Law the type that names its store and the store of y_ref at the point)
    using TargetOwn = Store::TargetOwn;                                                                                                  ///< A folded target's entries that are y_ref or d itself (TargetFold)
    using TargetGain = Store::TargetGain;                                                                                                ///< The rest of it, as a gain on [d; y_ref]
    using TargetOuter = Store::TargetOuter;                                                                                              ///< What of that gain a demand limit's outer terms ask
    using Target = detail::maybe<kTarget, detail::SteadyStateTarget<NXE, NU, ND + NMD, NZT, T, TargetDStore, TargetRStore, part_if(NYP > 0, TargetParts::point), TargetOffsetStore>, detail::LqSlot::target>;
    /** @brief Conditional integration clips per input, through (∂u/∂ξ)⁺ and N (several inputs or integrators); with one of each, in ξ, and N is none. */
    static constexpr bool kClipPerInput = (NI > 0) && !(NU == 1 && NI == 1);
    using Integral = detail::maybe<
        (NI > 0), detail::IntegralAction<NI, NM, NU, (kEstimated ? NY : 0), T, CiStore, CiuStore, UnwindStore, detail::maybe<kClipPerInput, UnseenStore, detail::LqSlot::integral_unseen>, part_if(!Store::constant, LqParts::integrator_step), detail::maybe<kClipPerInput, PairedStore, detail::LqSlot::integral_paired>>,
        detail::LqSlot::integral>;
    using HeldX = detail::maybe<!kEstimated, ColVec<NXL, T>, detail::LqSlot::held_x>;
    static constexpr bool kLimitsHeld = !Store::constant;                                                                                        ///< The limits are members, which set_limits moves; a `constexpr` design's Law's are constants of the type
    using DisturbanceLim = detail::maybe<(ND > 0 && Store::disturbance_limited && kLimitsHeld), Bounds<ND, T>, detail::LqSlot::disturbance_lim>; ///< The box on d̂, where held as a member
    using IntegralLim = detail::maybe<(NI > 0 && Store::integral_limited && kLimitsHeld), Bounds<NI, T>, detail::LqSlot::integral_lim>;          ///< The box on the integrators, where held as a member
    using ActuatorLim = detail::maybe<Store::actuator_limited && kLimitsHeld, Bounds<NU, T>, detail::LqSlot::actuator_limit>;                    ///< The box on u, where held as a member
    using TrackingTime = detail::maybe<(NI > 0 && !Store::constant), T, detail::LqSlot::tracking_time>;                                          ///< The tracking time, where held: a constant of the type on a `constexpr` design's Law
    using TrackingShare = detail::maybe<(NI > 0 && !Store::constant), T, detail::LqSlot::tracking_share>;                                        ///< The back-calculation share min(Ts/T_t, 1), held beside the tracking time
    using PairingFlag = detail::maybe<(kClipPerInput && Store::pairing_held), bool, detail::LqSlot::pairing_flag>;                               ///< Whether the integrators are paired with inputs, where held: the design's on a `constexpr` design's Law and ::Tunable
    using HeldMeasured = detail::maybe<(kEstimated && NMD > 0), ColVec<NMD, T>, detail::LqSlot::held_measured>;
    using RateLim = detail::maybe<(NDU > 0 && kLimitsHeld), detail::RateLimit<NDU, T>, detail::LqSlot::actuator_rate>;  ///< The move limit, where held as a member
    using HeldCommand = detail::maybe<(NDU > 0 && !kRecord), ColVec<NU, T>, detail::LqSlot::held_command>;              ///< The base of the move limit where no record keeps it
    using Demand = Store::template Demand<NX + NI, T>;                                                                  ///< The demand limit as the store holds it: a member, or constants of the type
    static constexpr size_t NC = Demand::count;                                                                         ///< Its caps: 1 for a DemandLimit or none, more for nested DemandLimits
    using HeldDemandGains = detail::maybe<!Demand::constant, detail::DemandGains<NU, T>, detail::LqSlot::demand_gains>; ///< What a demand limit held as a member takes of K (detail::DemandGains), formed where K or the limit is set
    using DemandBox = detail::maybe<(NYP > 0 && !Demand::constant), Bounds<NC, T>, detail::LqSlot::demand_box>;         ///< A demand limit held as a member, less the operating point's x on its state: what the tick clamps into about a point, formed where the limit or the point is set
    using Fade = detail::maybe<kHandover, LqHandoverFade<NU, T, part_if(!Store::constant, FadeParts::decay)>, detail::LqSlot::handover>;
    using Limits = design::StateFeedbackLimits<NX, NU, T, NI, ND, NDU, NC>;                        ///< What limits() returns and set_limits() takes
    static constexpr bool kPoint = NYP > 0;                                                        ///< The law runs about an operating point
    static constexpr bool kPointState = kPoint && !kEstimated;                                     ///< It holds x_op itself: a measured state (a filter holds its own)
    static constexpr bool kPointReference = kPoint && NR > 0 && (NZT > 0 || !kEstimated);          ///< y_ref reads an offset at the point: a target's (its offset), or integrators on the measured state
    static constexpr bool kPointIntegral = kPoint && NI > 0 && !kEstimated;                        ///< The integrators on the measured state take y_ref's value at the point off y_ref (point_reference)
    static constexpr bool kPointFeedforward = kPoint && NI > 0 && NZT > 0 && ND == 0;              ///< Beside integrators the target takes its own y_ref at the point off y_ref (with a disturbance model the target does, for its anchor)
    static constexpr bool kPointShift = kPointIntegral || (kPointReference && NI == 0 && ND == 0); ///< y_ref comes to the law less its value at the point: those integrators, or a target with no disturbance model (with one the target takes it off y_ref itself, for its anchor: SteadyStateTarget::reference)
    using LawPointOf = LawPoint<
        detail::maybe<kPointState, typename Store::template PointX<NX, T>, detail::LqSlot::law_point_x>, typename Store::template PointU<NU, T>,
        detail::maybe<kPointShift, typename Store::template PointR<(NI > 0 ? NI : NR), T>, detail::LqSlot::law_point_r>,
        detail::maybe<kPointFeedforward, typename Store::template PointZ<NZT, T>, detail::LqSlot::law_point_z>,
        detail::maybe<kPointReference && !Store::constant, typename Store::template PointMap<NR, (NYP > 0 ? NYP : 1), T>, detail::LqSlot::law_point_map>>;
    using Integrated = detail::maybe<kSelected, typename Store::template Entries<NI>, detail::LqSlot::law_integrated>; ///< The store of the entries of y_ref the integrators read
    using Point = detail::maybe<kPoint, LawPointOf, detail::LqSlot::law_point>;                                        ///< The operating point, where the design took one

    [[no_unique_address]] KStore K{}; ///< Gain on [x; xi]: set it with set_gains, which forms what is derived from it (the integrators' unwind, a demand limit's k_s and 1/k_s)

    [[no_unique_address]] Est      estimator{}; ///< The filter (none for a measured state)
    [[no_unique_address]] Target   target{};    ///< The steady-state target (NZ > 0, or NMD > 0: under the measured d)
    [[no_unique_address]] Integral integral{};  ///< The integrators (NI > 0)

private:
    [[no_unique_address]] TrackingTime  tracking_time_{};  ///< [s] The integrators' back-calculation tracking time (NI > 0; 0, the default: conditional integration; up to Ts: the whole excess each tick): tracking_time(), set_gains(res)
    [[no_unique_address]] TrackingShare tracking_share_{}; ///< min(Ts/T_t, 1), the share of the excess back-calculation takes per tick, formed where T_t or Ts is set (0 at T_t = 0)
    [[no_unique_address]] PairingFlag   paired_{};         ///< The integrators are paired with inputs (IntegralAction::paired_inputs): the design's, or the last redesign's set_gains(res)

public:
    /** @brief No design: not valid(), control returns 0, until a design is assigned or set_gains installs one (set_gains(K) where K is all the law runs on). */
    constexpr StateFeedbackCore() = default;

    /**
     * @brief From a gain on the law's state (no estimator): K = @p gain, valid() when K is all the law
     *        runs on (no integrators, target, move limit or handover fade) and every entry is finite.
     */
    constexpr explicit StateFeedbackCore(const Matrix<NU, NXL + NI, T>& gain)
        requires(!kEstimated && damp::is_same_v<Store, HeldGains>)
        : K(gain), valid_(kGainOnly && detail::store_admits<KStore>(gain)) {}

    /**
     * @brief From an LQ design (any scalar): the gain, and the filter, integrators and target the
     *        result carries, into the law's stores.
     *
     * On members (HeldGains, or a `constexpr` design's Law<kRes, T>::Tunable, whose stores hold the
     * nonzeros of its design's matrices) every matrix, the limits, the integrator step and the
     * tracking time are taken. On a Law<kRes, T> all of them are the type's, and nothing is taken but
     * the filter's state: it is built from its own design. A failed or continuous result (Ts = 0), a matrix a masked store has no place for, or a
     * limit that is not a box does not compile when constant-evaluated; at run time the first two
     * leave the law invalid.
     */
    template<size_t NXR, size_t NUR, typename U, size_t NIR, size_t NYR, typename Observer, size_t NZR, size_t NIDR, size_t NMR, size_t NDR, Holds PartsR, size_t NYPR, size_t NCR>
    constexpr StateFeedbackCore(const design::StateFeedbackResult<NXR, NUR, U, NIR, NYR, Observer, NZR, NIDR, NMR, NDR, PartsR, NYPR, NCR>& result) { // NOLINT
        constexpr bool same = NXR == NX && NUR == NU && NIR == NI && NYR == NY && NZR == NZ && NIDR == NID && NMR == NMD && NDR == NDU && PartsR == Parts && NYPR == NYP && NCR == NC
                           && damp::is_same_v<detail::held_estimator_t<Est>, detail::runtime_estimator_t<Observer, T>>;
        constexpr bool refused = requires { Store::lq_kind_refused; }; // an alias's law of a design of another kind: its store said so (LQKindRefused)
        static_assert(same || refused, "This law is not the design's, in its sizes or its kind: let it deduce, StateFeedback law{res} or its kind's name (LQG law{res}), or Law<res, T> for a member.");
        if constexpr (refused) {
            static_assert(Store::refuse());
        } else if constexpr (same) {
            valid_ = usable(result, damp::finite_positive(result.Ts));
            if constexpr (!Store::constant) {
                valid_ = valid_ && admits(result);
                if (!valid_ && result.success && damp::is_constant_evaluated()) {
                    detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a matrix the law's store has no place for
                }
                if (valid_) {
                    install(result);
                }
            }
            if constexpr (kEstimated) {
                estimator = Est(result.observer);
            }
            if constexpr (NI > 0 && !Store::constant) {
                integral.step = static_cast<T>(result.integral.step);
                tracking_time_ = static_cast<T>(result.tracking_time);
                tracking_share_ = detail::tracking_share(integral.step, tracking_time_);
            }
            if constexpr (NI > 0 && Store::integral_limited && kLimitsHeld) {
                integral_lim_ = result.limits.integral.template as<T>();
            }
            if constexpr (NDU > 0 && kLimitsHeld) {
                rate_lim_.set(result.limits.actuator_rate.template as<T>(), static_cast<T>(result.Ts));
            }
            if constexpr (Store::actuator_limited && kLimitsHeld) {
                u_lim_ = result.limits.actuator.template as<T>();
            }
            if constexpr (ND > 0 && Store::disturbance_limited && kLimitsHeld) {
                disturbance_lim_ = result.limits.disturbance.template as<T>();
            }
            if constexpr (!Demand::constant) {
                demand_lim_ = result.limits.demand.template as<T>();
                refresh_demand();
            }
            if constexpr (kPoint) {
                start_memory(); // the input applied so far is the point's, as the deviation law's 0
            }
            const bool boxes = result.limits.actuator.valid() && held_rate().valid() && result.limits.integral.valid() && result.limits.disturbance.valid() && held_demand().template valid<NX>()
                            && tracking_time_usable();
            if (!boxes && damp::is_constant_evaluated()) {
                detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a result whose limits or tracking time were edited by hand
            }
        }
    }

    // ---- the tick ------------------------------------------------------------------------

    /**
     * @brief Record the input the plant received, @p u_sat (after the actuator's clamp), and the
     *        feedforward @p u_ff added outside the law, for the next @ref predict.
     *
     * The integrators compare @p u_sat with u_cmd + @p u_ff, u_cmd the law's last command before its
     * own limits, so a feedforward is not taken for saturation (integrate): a report within
     * 4·eps of that sum, a rounding of its own (the feedforward added in another order or through
     * another stage), is taken as that sum, no clamp after the law. Call it once after a command:
     * the feedforward goes into what the integrators compare with, and that tolerance is the only
     * one, here, on a value the caller formed; the tick compares the stored operands as they are.
     * The estimator moves on @p u_sat, and a move limit's next box is
     * about u_sat − u_ff, the law's share of it. A law that keeps no memory (no integrator,
     * estimator or move limit) ignores it. Without it the applied input is the command control
     * returned, clamped into its limits.
     */
    constexpr void back_calculate(const ColVec<NU, T>& u_sat, const ColVec<NU, T>& u_ff = ColVec<NU, T>{}) {
        if constexpr (kRecord) {
            if constexpr (NI > 0) {
                for (size_t j = 0; j < NU; ++j) {
                    // A report within rounding of the command and its feedforward (summed in another
                    // order, through another stage) is the command: no clamp after the law.
                    const T sent = integral.asked(j) + u_ff(j);
                    const T tol = T{4} * eps<T>() * (damp::abs(u_sat(j)) + damp::abs(sent));
                    integral.asked(j) = (damp::abs(u_sat(j) - sent) > tol) ? sent : u_sat(j);
                }
            }
            applied_.record(u_sat, u_ff);
        } else if constexpr (NDU > 0) {
            last_ = ColVec<NU, T>(u_sat - u_ff); // the base of the next move: the law's share of what went out
        } else {
            static_cast<void>(u_sat);
            static_cast<void>(u_ff);
        }
    }

    /**
     * @brief Time update with the input the plant received over the last period (back_calculate's,
     *        else the last command): the integrators advance by what of their step a clamp
     *        leaves them (integrate), the estimator predicts, and the command asked moves with the
     *        integrators to the command at their new value (move_asked).
     */
    constexpr void predict() {
        if constexpr (NI > 0) {
            const ColVec<NI, T> from = integral.xi;
            time_update();
            move_asked(from);
        } else {
            time_update();
        }
    }

    /**
     * @brief Measurement update: the filter's with the outputs @p m (the integrators read them at
     *        the next control), or, with no filter, the plant state @p m held for the next control
     *        (the input delay states after it are the law's own).
     */
    constexpr void update(const ColVec<NIn, T>& m) {
        if constexpr (kEstimated) {
            if constexpr (NI > 0) {
                integral.y = m;
            }
            estimator.update(m);
            if constexpr (ND > 0 && Store::disturbance_limited) {
                estimator.limit_disturbance(held_disturbance());
            }
        } else if constexpr (NID == 0) {
            x_ = m;
        } else {
            for (size_t i = 0; i < NX; ++i) {
                x_(i) = m(i);
            }
        }
    }

    /**
     * @brief The law at the last update's measurement, about the reference point (@p x_ref, @p u_ref),
     *        clamped into its limits: integral action on @p y_ref (NI > 0), or the steady-state target for
     *        @p y_ref (NZ > 0, under d̂ when ND > 0).
     *
     * @p x_ref and @p u_ref add to what the law holds without them: the target's steady state, or
     * the operating point (0 without one). With @p Ref LqRef::trajectory (a law with no y_ref: StateFeedback's
     * control(x_ref, u_ref) and the forms after it) they are the planned trajectory itself, in
     * absolute units, and the point is not added: the same law without a point.
     */
    template<LqRef Ref = LqRef::offset>
    constexpr ColVec<NU, T> control(const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref)
        requires(NMD == 0)
    {
        return control_at<Ref>(law_x(), y_ref, x_ref, u_ref);
    }

    /**
     * @brief control(@p y_ref, @p x_ref, @p u_ref) under the measured disturbance @p d (NMD > 0): the target
     *        for @p y_ref (none on a regulator; an LQI's integrators keep y_ref) under d, and under d̂ too
     *        with a disturbance model, about (x*, u*). @p d is held for a filter's next predict.
     */
    template<LqRef Ref = LqRef::offset>
    constexpr ColVec<NU, T> control(const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NMD, T>& d)
        requires(NMD > 0)
    {
        if constexpr (kEstimated) {
            measured_ = d; // the plant holds it over the period, as it holds the input
        }
        return control_at<Ref>(law_x(), y_ref, x_ref, u_ref, d);
    }

    /**
     * @brief One tick: predict(), update(@p m), then control(@p y_ref, @p x_ref, @p u_ref). On a measured
     *        state with no delay states the reading goes straight to the law and is not kept: a
     *        control() after a step() reads the state the last update() gave.
     */
    template<LqRef Ref = LqRef::offset>
    constexpr ColVec<NU, T> step(const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NIn, T>& m)
        requires(NMD == 0)
    {
        time_update(); // the command control forms replaces the command asked: no move of it with ξ
        if constexpr (!kEstimated && NID == 0) {
            return control_at<Ref>(m, y_ref, x_ref, u_ref); // the reading straight to the law, not kept: x_ is update()'s
        } else {
            update(m);
            return control<Ref>(y_ref, x_ref, u_ref);
        }
    }

    /** @brief One tick: predict(), update(@p m), then control(@p y_ref, @p x_ref, @p u_ref, @p d): the reference and its feedforward, then what was read. */
    template<LqRef Ref = LqRef::offset>
    constexpr ColVec<NU, T> step(const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NMD, T>& d, const ColVec<NIn, T>& m)
        requires(NMD > 0)
    {
        time_update(); // the command control forms replaces the command asked: no move of it with ξ
        if constexpr (!kEstimated && NID == 0) {
            return control_at<Ref>(m, y_ref, x_ref, u_ref, d); // the reading straight to the law, not kept: x_ is update()'s
        } else {
            update(m);
            return control<Ref>(y_ref, x_ref, u_ref, d);
        }
    }

    /**
     * @brief In place of step(@p y_ref, @p x_ref, @p u_ref, @p m) while another source drives the plant:
     *        predict(), update(@p m), then the memory that makes the next command start from @p u,
     *        the input applied now (the class comment).
     */
    template<LqRef Ref = LqRef::offset>
    constexpr void track(const ColVec<NU, T>& u, const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NIn, T>& m)
        requires(NMD == 0)
    {
        time_update(); // the command follow forms replaces the command asked: no move of it with ξ
        update(m);
        follow(u, [&] { return control<Ref>(y_ref, x_ref, u_ref); });
    }

    /** @brief track(@p u, @p y_ref, @p x_ref, @p u_ref, @p m) under the measured disturbance @p d, held for the filter's next predict. */
    template<LqRef Ref = LqRef::offset>
    constexpr void track(const ColVec<NU, T>& u, const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NMD, T>& d, const ColVec<NIn, T>& m)
        requires(NMD > 0)
    {
        time_update(); // the command follow forms replaces the command asked: no move of it with ξ
        update(m);
        follow(u, [&] { return control<Ref>(y_ref, x_ref, u_ref, d); });
    }

    // ---- limits --------------------------------------------------------------------------

    /**
     * @brief Change the limits on u, on its move, on the integrators ξ and on the disturbance
     *        estimate d̂, and the limit on what the outer terms ask of a state
     *        (design::StateFeedbackLimits)
     *
     * The gain, the filter and the target keep their design; the next control clamps into the new
     * input, actuator_rate and demand, the next predict ξ into integral and the next update d̂ into
     * disturbance. Refused (false, limits unchanged) when an end is NaN or ±Inf, a lower end
     * is above its upper one, or the demand limit is not one this law can hold (a state that is not
     * the plant's or that is among its own outer terms, an index past the terms, one listed twice),
     * and on a `constexpr` design's ::Tunable for a limit its design left out that bounds something (an
     * ActuatorLimits, an IntegralAction's limits, a DisturbanceLimits; a DemandLimit other than the
     * design's where the design gives none): it holds no code for it. The dense runtime,
     * `Law<kRes, T>::Dense`, takes any. Absent on a `constexpr` design's Law, whose limits
     * are constants of the type, as its gains are.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const Limits& lim)
        requires kLimitsHeld
    {
        if (!lim.actuator.valid() || !lim.actuator_rate.valid() || !lim.integral.valid() || !lim.disturbance.valid() || !lim.demand.template valid<NX>()) {
            return false;
        }
        const bool left_out = (!Store::actuator_limited && bounds_anything(lim.actuator)) || (NI > 0 && !Store::integral_limited && bounds_anything(lim.integral))
                           || (ND > 0 && !Store::disturbance_limited && bounds_anything(lim.disturbance));
        if (left_out) {
            return false; // a limit the design left out: no code for it
        }
        if constexpr (Demand::constant) {
            if (!lim.demand.same(demand_lim_.terms())) {
                return false; // a constant of the type
            }
        } else {
            demand_lim_ = Demand(lim.demand);
            refresh_demand();
        }
        // Each limit is copied, then moved in: a copy assignment's self-test compares addresses,
        // which g++ cannot evaluate on a `constinit` Law under construction (its constructor sets
        // the design's limits here).
        if constexpr (Store::actuator_limited) {
            u_lim_ = Bounds<NU, T>(lim.actuator);
        }
        if constexpr (NDU > 0) {
            rate_lim_.set(lim.actuator_rate, rate_lim_.period);
        }
        if constexpr (NI > 0 && Store::integral_limited) {
            integral_lim_ = Bounds<NI, T>(lim.integral);
        }
        if constexpr (ND > 0 && Store::disturbance_limited) {
            disturbance_lim_ = Bounds<ND, T>(lim.disturbance);
        }
        return true;
    }

    /** @brief The limits in force (the design's, or the last set_limits). */
    [[nodiscard]] constexpr Limits limits() const {
        return Limits{held_actuator(), held_rate(), held_integral(), held_demand(), held_disturbance()};
    }

    // ---- state ---------------------------------------------------------------------------

    /** @brief The input applied this period, which the next predict takes: the last command, or back_calculate's after it; a number on a law with one input, as the command. */
    [[nodiscard]] constexpr decltype(auto) applied() const
        requires kRecord
    {
        return detail::held_command(applied_.applied);
    }

    /** @brief The estimated plant state x̂ (absolute). */
    constexpr ColVec<NX, T> state_estimate() const
        requires kEstimated
    {
        return plant_estimate();
    }

    /** @brief The estimated disturbance d̂. */
    constexpr ColVec<ND, T> disturbance_estimate() const
        requires(ND > 0)
    {
        return estimator.disturbance_estimate();
    }

    /** @brief The gain in force, K on [x; xi], dense: the design's, or the last set_gains. */
    constexpr Matrix<NU, NXL + NI, T> gains() const { return detail::dense_of(K); }

    /**
     * @brief [s] The integrators' back-calculation tracking time in force (NI > 0): the design's
     *        IntegralAction::tracking_time, or the last redesign's set_gains(res). 0: conditional
     *        integration; up to Ts: the whole excess each tick.
     */
    [[nodiscard]] constexpr T tracking_time() const
        requires(NI > 0)
    {
        if constexpr (Store::constant) {
            return Store::kTrackingTime;
        } else {
            return tracking_time_;
        }
    }

    /**
     * @brief Retune the gain: K ← @p K_new on [x; xi], the rest of the design kept
     *
     * For new weights on the same plant: the integrated outputs, the target's maps and the filter
     * are the plant's and the noise's, not K's, and stay. What is derived from K is recomputed:
     * with integrators, the maps their anti-windup moves them through, (∂u/∂ξ)⁺, the pseudo-inverse
     * of −K on them, and with several inputs or integrators N = I − (∂u/∂ξ)⁺·∂u/∂ξ, the directions
     * no input sees (detail::integrator_maps). The integrators, the filter's estimate, the limits and the
     * tracking time stay, so a new K moves the next command by the change in K at the state it meets.
     * One share is K's: on integrators on some of the tracked outputs with a reference weight other
     * than 1, the target leaves them what the designed gain's supply (design::IntegralAction), and
     * a K that drives the inputs in another proportion needs the redesign's set_gains(result).
     *
     * On a law K is all of (no filter, integrators, target, move limit or handover fade: an LQR,
     * kGainOnly) it installs the whole law: a law default-constructed, or built from a refused
     * design, is valid() after one it takes, as a hand-written gain is. On any other law the rest
     * comes from a design, so it is refused on one that is not valid(): set_gains(result) installs
     * a whole design.
     *
     * Refused (false, nothing changed) when an entry of @p K_new is not finite, on a law that is not
     * valid() and runs on more than K, on one whose limits are not boxes, when the integrators'
     * pseudo-inverse cannot be formed, and on a `constexpr` design's Law<kRes, T>, whose K holds the
     * design's nonzeros only, when @p K_new needs a nonzero where the design's K is exactly 0, or
     * (with several inputs or integrators) an ∂u/∂ξ that has lost the full column rank the design's
     * had, whose N, all 0 in the design, would need a nonzero. That
     * zero is a promise about structure: one from the model (decoupled axes, a delay state's column)
     * holds for any weights on that model; one the weights happened to produce may not, and a K
     * without it needs Law<kRes, T>::Dense. Law<kRes, T> has no set_gains.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const Matrix<NU, NXL + NI, T>& K_new)
        requires(!Store::constant)
    {
        const bool installs = valid_ || (kGainOnly && limits_usable()); // a law with no design runs on K alone, within limits that are boxes
        if (!installs || !detail::store_admits<KStore>(K_new)) {
            return false;
        }
        if constexpr (NI > 0) {
            const auto maps = detail::integrator_maps<NI>(K_new);
            if (!maps || !detail::store_admits<UnwindStore>(maps->unwind) || (kClipPerInput && !detail::store_admits<UnseenStore>(maps->unseen))) {
                return false;
            }
            if constexpr (kClipPerInput) {
                Matrix<NI, NU, T> paired{};
                if (integrators_paired()) { // the same pairing on the new K
                    const auto map = detail::paired_map(K_new, detail::pairing_of(detail::dense_of(integral.paired)));
                    if (!map || !detail::store_admits<PairedStore>(*map)) {
                        return false;
                    }
                    paired = *map;
                }
                integral.paired = PairedStore(paired);
            }
            integral.unwind = UnwindStore(maps->unwind);
            if constexpr (kClipPerInput) {
                integral.unseen = UnseenStore(maps->unseen);
            }
        }
        K = KStore(K_new);
        refresh_demand();
        valid_ = true;
        return true;
    }

    /**
     * @brief Install a redesign of the same shape: every matrix the tick multiplies by, from
     *        @p result (any scalar)
     *
     * For a plant re-identified or a noise retuned at run time: the result of design::state_feedback
     * with the same options (the same kind and sizes). It installs K, the integrated outputs Ci and
     * their feedthrough Ci·D, the back-calculation map, the integrator step (the design's Ts), the
     * integrators' tracking time (IntegralAction::tracking_time), the target's maps, the handover's
     * fade factor, and the filter's model and gain (FixedGainObserver::set_gains). The limits
     * (set_limits) and the law's memory (the integrators, the filter's estimate and its anchor, the
     * input record) stay. The law runs at the result's Ts from then on, its move limit's rate over
     * that period too.
     *
     * Refused (false, nothing changed) for a failed or continuous result, a matrix with an entry
     * that is not finite, a tracking time that is negative or not finite, and on a `constexpr`
     * design's Law<kRes, T> a matrix with a nonzero where the Law's design has an exact 0. A law
     * that was not valid() is valid after one it takes, its memory started as the constructor
     * starts it: at the design's operating point about one.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U, typename Observer>
        requires(!Store::constant && damp::is_same_v<detail::held_estimator_t<Est>, detail::runtime_estimator_t<Observer, T>>)
    [[nodiscard]] constexpr bool set_gains(const design::StateFeedbackResult<NX, NU, U, NI, NY, Observer, NZ, NID, NMD, NDU, Parts, NYP, NC>& result) {
        if (!result.success || !damp::finite_positive(result.Ts) || !admits(result)) {
            return false;
        }
        if constexpr (kEstimated) {
            if (!estimator.set_gains(result.observer)) {
                return false; // all or none: nothing of the law's is installed yet
            }
        }
        const bool started = valid_;
        install(result);
        if constexpr (kPoint) {
            if (!started) {
                start_memory(); // a law with no design before: its memory at the point, as the constructor starts it
            }
        }
        valid_ = true;
        return true;
    }

    /**
     * @brief The operating point the law runs about, the plant's: .x, .u and .y through a filter,
     *        which reads the point's y, and .x and .u alone on a measured state, where the law
     *        holds no y_op (a design that took a point)
     */
    [[nodiscard]] constexpr auto operating_point() const
        requires kPoint
    {
        if constexpr (kEstimated) {
            return estimator.operating_point();
        } else {
            return design::OperatingPoint<NX, NU, 0, T>{detail::dense_of(point_.x), detail::dense_of(point_.u), {}};
        }
    }

    /**
     * @brief Move the operating point to @p op (any scalar): the commands from then on are about it,
     *        the gains, the limits (absolute) and the memory kept
     *
     * For a law scheduled at start-up (a point trimmed and linearized there) or a point that moves
     * while the gain holds: the law takes x, y and y_ref in absolute units and returns u, about the new
     * point. @p op is the plant's point, as every runtime's set_operating_point takes it. A field
     * left out is 0 (x and u); a law that reads the point's y (one with a filter, a
     * target, or integrators on the measured state) does not compile without it. A filter's
     * estimate stays where it is, and a target's offset moves with the point, so its steady state
     * is the one about the new point (target_offset). The limits stay absolute: a DemandLimit's
     * box is formed again less the new point. set_gains(res) of a redesign that carries its
     * point installs it the same way, its target's offset the design's.
     *
     * Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr`
     * design's Law<kRes, T>, whose point is a constant of the type, and on a law whose design took
     * no point.
     * @note Compare with Drake's LinearQuadraticRegulator(system, context, Q, R), whose controller is
     *       u = u₀ − K(x − x₀) about the context it linearized at.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(kPoint && !Store::constant)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        static_assert((GX == 0 || GX == NX) && (GU == 0 || GU == NU) && (GY == 0 || GY == NYP), "The point is the plant's: .x one entry per state, .u one per input, .y one per output.");
        static_assert(GY == NYP || !(kEstimated || kPointReference), "This law reads the point's y (its filter's readings, or y_ref in y's units): give .y, as linearize's point holds it.");
        design::OperatingPoint<NX, NU, NYP, T> p{};
        if constexpr (GX > 0) {
            p.x = op.x.template as<T>();
        }
        if constexpr (GU > 0) {
            p.u = op.u.template as<T>();
        }
        if constexpr (GY > 0) {
            p.y = op.y.template as<T>();
        }
        if (!detail::point_finite(p)) {
            return false;
        }
        if constexpr (kEstimated) {
            if (!estimator.set_operating_point(p)) { // the plant's point: the filter places it on its own model
                return false;
            }
        }
        if constexpr (kPointReference) {
            take_point(p, Matrix<NR, NYP, T>(point_.map));
        } else {
            take_point(p, Matrix<NR, NYP, T>{});
        }
        if constexpr (kTarget) {
            move_target(p);
        }
        return true;
    }

    /**
     * @brief False when default-constructed, until a design is assigned or a set_gains installs one,
     *        and when built from a design it refuses (failed, or continuous): control returns 0
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Clear the integrators and the input memory, to u_op about a point, and return an estimate to its start, with its anchor kept. */
    constexpr void reset() {
        if constexpr (kRecord) {
            applied_ = Record{};
            if constexpr (kPoint) {
                applied_.emit(point_input()); // the point's: the deviation law's 0
            }
        }
        if constexpr (kEstimated) {
            estimator.reset();
        }
        if constexpr (NI > 0) {
            integral.xi = ColVec<NI, T>{};
            integral.e = point_error();
            integral.asked = point_input();
            if constexpr (kEstimated) {
                integral.y = ColVec<NY, T>{};
            }
        }
        if constexpr (NID > 0 && !kEstimated && kPoint) {
            x_ = point_state_start(); // the plant at the point and the delay states at its u: the deviation law's 0
        } else if constexpr (NID > 0 && !kEstimated) {
            x_ = ColVec<NXL, T>{};
        }
        if constexpr (kEstimated && NMD > 0) {
            measured_ = ColVec<NMD, T>{};
        }
        if constexpr (NDU > 0 && !kRecord) {
            last_ = point_input(); // the next move from 0, as an MPC's (the point's u about one)
        }
        if constexpr (kHandover) {
            handover_.clear(); // the factor is the design's
        }
    }

private:
    [[no_unique_address]] ActuatorLim              u_lim_{};           ///< Limits on the command control returns (default unbounded): none where a `constexpr` design leaves them out
    [[no_unique_address]] RateLim                  rate_lim_{};        ///< Limits on the command's rate per second, and the period it moves over (NDU > 0; default unbounded)
    [[no_unique_address]] HeldCommand              last_{};            ///< The base of the next move where no record keeps it: the last command, or back_calculate's share (NDU > 0)
    [[no_unique_address]] IntegralLim              integral_lim_{};    ///< Limits on the integrators ξ (NI > 0; default unbounded)
    [[no_unique_address]] DisturbanceLim           disturbance_lim_{}; ///< Limits on the disturbance estimate d̂, in d's units (ND > 0; default unbounded)
    [[no_unique_address]] Demand                   demand_lim_{};      ///< A limit on what the outer terms ask of a state (default off; a constant of a `constexpr` design's Law)
    [[no_unique_address]] HeldDemandGains          demand_gains_{};    ///< What a limit held as a member takes of K: k_s and 1/k_s per input (refresh_demand(); none where the limit is a constant of the type)
    [[no_unique_address]] DemandBox                demand_box_{};      ///< A limit held as a member less x_op on its state, the deviation the tick clamps into (refresh_demand(); none without a point, where it is the limit's own box)
    [[no_unique_address]] Record                   applied_{};         ///< The last command and the input back_calculate recorded
    [[no_unique_address]] HeldX                    x_{};               ///< The measured state from the last update (no estimator)
    [[no_unique_address]] HeldMeasured             measured_{};        ///< The measured disturbance the last control took, for the filter's next predict (NMD > 0)
    [[no_unique_address]] Fade                     handover_{};        ///< The mismatch the command fades after a track (Holds::handover)
    [[no_unique_address]] Validity<Store::checked> valid_{false};      ///< False with no design (default-constructed) and when built from a design it refuses; always true, in no storage, on a `constexpr` design's Law and ::Tunable
    [[no_unique_address]] Integrated               integrated_{};      ///< The entry of y_ref each integrator reads (kSelected)
    [[no_unique_address]] Point                    point_{};           ///< The operating point the law works about (NYP > 0): members, or constants of the type

    /** @brief The point @p p and the reference's map of y @p map into the members: x_op on a measured state, u_op, and the integrators' y_ref at the point. */
    template<typename Map>
    constexpr void take_point(const design::OperatingPoint<NX, NU, NYP, T>& p, const Map& map)
        requires(kPoint && !Store::constant)
    {
        if constexpr (kPointState) {
            point_.x = p.x;
        }
        point_.u = p.u;
        if constexpr (kPointReference) {
            point_.map = map;
        } else {
            static_cast<void>(map);
        }
        if constexpr (kPointIntegral) {
            point_.y_ref = detail::point_reference<NID>(integrated_reference(map), p, detail::dense_of(integral.Ci), detail::dense_of(integral.Ci_u)); // a measured state's: Ci·C on the law's model
        } else if constexpr (kPointShift) {
            point_.y_ref = detail::point_reference<NID>(map, p, Matrix<0, NXL, T>{}, Matrix<0, NU, T>{}); // a target's: map·y_op
        }
        if constexpr (kPointFeedforward) {
            point_.z = detail::point_reference<NID>(map, p, Matrix<0, NXL, T>{}, Matrix<0, NU, T>{}); // the target's: map·y_op
        }
        refresh_demand_box(); // the limit stays absolute: its box less the new point
    }

    /** @brief The target's offset at the point @p p (target_offset), and y_ref there where the target anchors a filter: its maps kept, the target absolute about @p p. */
    constexpr void move_target(const design::OperatingPoint<NX, NU, NYP, T>& p)
        requires(kTarget && kPoint && !Store::constant)
    {
        if constexpr (NZT > 0) {
            target.offset = detail::target_offset<NID>(detail::dense_of(target.target_y_ref), Matrix<NZ, NYP, T>(point_.map), p); // NZ > 0: y_ref is the target's, its map held
        } else {
            target.offset = detail::target_offset<NID>(Matrix<NXE + NU, 0, T>{}, Matrix<0, NYP, T>{}, p); // a regulator's target: the point itself
        }
        if constexpr (Target::kReference) {
            target.reference = ColVec<NZ, T>(Matrix<NZ, NYP, T>(point_.map) * p.y); // y_ref at the new point, which the anchor takes off y_ref
        }
    }

    /** @brief The input the law's memory starts from: the point's u, 0 without a point (the deviation law's 0 either way). */
    constexpr ColVec<NU, T> point_input() const {
        if constexpr (kPoint) {
            return detail::plus_column(ColVec<NU, T>{}, point_.u);
        } else {
            return ColVec<NU, T>{};
        }
    }

    /**
     * @brief The memory of a law about a point as it starts: the input applied, the move's base, the
     *        command the integrators compare it with and each input delay state, all u_op, and the
     *        measured state x_op until the first update
     */
    constexpr void start_memory()
        requires kPoint
    {
        if constexpr (kRecord) {
            applied_.emit(point_input());
        } else if constexpr (NDU > 0) {
            last_ = point_input();
        }
        if constexpr (NI > 0) {
            integral.asked = point_input();
            integral.e = point_error();
        }
        if constexpr (!kEstimated) {
            x_ = point_state_start(); // the plant at the point and the inputs sent before at its u: the deviation law's 0
        }
    }

    /** @brief The measured state a law about a point starts from, on its model: x_op, then each input delay state at u_op. */
    constexpr ColVec<NXL, T> point_state_start() const
        requires kPointState
    {
        return detail::on_law_model<NID>(detail::plus_column(ColVec<NX, T>{}, point_.x), point_input());
    }

    /**
     * @brief The integrators' held error before any command: the feedthrough Ci·D·u_op of the input
     *        integrate() takes off it, so a predict that comes before the first control, or after
     *        reset(), integrates 0 (0 without a point, where the input applied is 0 too)
     */
    constexpr ColVec<NI, T> point_error() const
        requires(NI > 0)
    {
        if constexpr (kPoint) {
            return ColVec<NI, T>(integral.Ci_u * point_input());
        } else {
            return ColVec<NI, T>{};
        }
    }

    /**
     * @brief @p y_ref's rows the integrators are on: a reference's entries, or the rows of a map to y_ref; @p y_ref itself where they are on every one
     */
    template<typename R>
    [[nodiscard]] constexpr decltype(auto) integrated_reference(const R& y_ref) const {
        if constexpr (!kSelected) {
            return (y_ref);
        } else if constexpr (R::cols() == 1) {
            return ColVec<NI, T>(integrated_.of(y_ref));
        } else {
            return integrated_.of(y_ref);
        }
    }

    /**
     * @brief @p y_ref about the point, for the integrators on the measured state and for a target: less
     *        the reference's value there (point_reference), y_ref itself otherwise
     *
     * The target then moves by target_y_ref·(y_ref − y_op) from the point, with no x_op in the sum: the
     * absolute target, target_y_ref·y_ref + offset, rounds at x_op's resolution. The difference is formed
     * first (detail::formed), or fast-math regroups it with a filter's δx̂ or distributes the target's
     * gain over it; the integrators' error forms it itself (hold_error).
     */
    template<size_t N>
    [[nodiscard]] constexpr decltype(auto) reference_at(const ColVec<N, T>& y_ref) const {
        if constexpr (kPointIntegral) {
            return detail::minus_column(y_ref, point_.y_ref);
        } else if constexpr (kPointShift) {
            return detail::formed(detail::minus_column(y_ref, point_.y_ref));
        } else {
            return (y_ref);
        }
    }

    static constexpr bool    kFilterPoint = kEstimated && kPoint;                                        ///< The law's state is a filter's deviation from the point: an absolute x* and u* come to it less the point
    static constexpr LqFrame kTrajectoryFrame = kFilterPoint ? LqFrame::about_point : LqFrame::absolute; ///< A planned trajectory's frame, less the point on a filter's deviation (state_reference), as it is on a measured state

    /**
     * @brief A planned trajectory's state @p x_ref, given absolute, as the law's state compares with
     *        it: less the filter's x_op where the state is a filter's deviation from the point
     *        (kFilterPoint), itself otherwise
     *
     * The estimate is never taken to absolute units and back: x_op + δx̂ would round δx̂ at x_op's
     * resolution, every tick, and K multiplies what is left.
     */
    constexpr ColVec<NX, T> state_reference(const ColVec<NX, T>& x_ref) const {
        if constexpr (kFilterPoint) {
            return detail::formed(ColVec<NX, T>(x_ref - detail::leading<NX>(estimator.operating_point().x))); // formed first: fast-math would regroup it with δx̂
        } else {
            return x_ref;
        }
    }

    /** @brief A planned trajectory's input @p u_ref, given absolute, beside state_reference(): less u_op where the state is a filter's deviation, itself otherwise. */
    constexpr ColVec<NU, T> input_reference(const ColVec<NU, T>& u_ref) const {
        if constexpr (kFilterPoint) {
            return input_about_point(u_ref);
        } else {
            return u_ref;
        }
    }

    /** @brief A planned trajectory's state @p x_ref, given absolute, less the point's x, formed first: the filter's x_op, or the one a measured state's law holds. */
    constexpr ColVec<NX, T> state_about_point(const ColVec<NX, T>& x_ref) const
        requires kPoint
    {
        if constexpr (kFilterPoint) {
            return state_reference(x_ref);
        } else {
            return detail::formed(detail::minus_column(x_ref, point_.x));
        }
    }

    /** @brief A planned trajectory's input @p u_ref, given absolute, less u_op, formed first: the delay states' deviation meets it under the gain. */
    constexpr ColVec<NU, T> input_about_point(const ColVec<NU, T>& u_ref) const
        requires kPoint
    {
        return detail::formed(detail::minus_column(u_ref, point_.u));
    }

    /** @brief Whether every limit the law holds is a box and its tracking time one it runs with: what a design it was built from checked. */
    [[nodiscard]] constexpr bool limits_usable() const {
        return held_actuator().valid() && held_rate().valid() && held_integral().valid() && held_disturbance().valid() && held_demand().template valid<NX>() && tracking_time_usable();
    }

    /** @brief Whether the tracking time is one the integrators run with: finite and ≥ 0 (none without integrators). */
    [[nodiscard]] constexpr bool tracking_time_usable() const {
        if constexpr (NI > 0) {
            return damp::finite_non_negative(tracking_time());
        } else {
            return true;
        }
    }

    /** @brief The integrators' per-sample gain, the design's Ts: the member, or a `constexpr` design's Law's constant. */
    [[nodiscard]] constexpr T integrator_step() const
        requires(NI > 0)
    {
        if constexpr (Store::constant) {
            return Store::kIntegratorStep;
        } else {
            return integral.step;
        }
    }

    /** @brief The box on u as limits() reports it: the member, a `constexpr` design's Law's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<NU, T> held_actuator() const {
        if constexpr (!Store::actuator_limited) {
            return Bounds<NU, T>{};
        } else if constexpr (kLimitsHeld) {
            return u_lim_;
        } else {
            return Store::design.limits.actuator;
        }
    }

    /** @brief The box on the integrators as limits() reports it: the member, a `constexpr` design's Law's constant, unbounded where none is held, empty without integrators. */
    [[nodiscard]] constexpr Bounds<NI, T> held_integral() const {
        if constexpr (NI == 0 || !Store::integral_limited) {
            return Bounds<NI, T>{};
        } else if constexpr (kLimitsHeld) {
            return integral_lim_;
        } else {
            return Store::design.limits.integral;
        }
    }

    /** @brief The box on d̂ as limits() reports it: the member, a `constexpr` design's Law's constant, unbounded where none is held, empty without a disturbance model. */
    [[nodiscard]] constexpr Bounds<ND, T> held_disturbance() const {
        if constexpr (ND == 0 || !Store::disturbance_limited) {
            return Bounds<ND, T>{};
        } else if constexpr (kLimitsHeld) {
            return disturbance_lim_;
        } else {
            return Store::design.limits.disturbance;
        }
    }

    /** @brief @p u clamped into the box on u, where held. */
    constexpr ColVec<NU, T> clamp_input(const ColVec<NU, T>& u) const {
        if constexpr (Store::actuator_limited) {
            return held_actuator().saturate(u);
        } else {
            return u;
        }
    }

    /** @brief @p xi clamped into the box on the integrators, where held. */
    constexpr ColVec<NI, T> clamp_integral(const ColVec<NI, T>& xi) const {
        if constexpr (NI > 0 && Store::integral_limited) {
            return held_integral().saturate(xi);
        } else {
            return xi;
        }
    }

    /** @brief The move limit as limits() reports it, per second (NDU > 0), or the empty box of a law without one. */
    [[nodiscard]] constexpr Bounds<NDU, T> held_rate() const {
        if constexpr (NDU == 0) {
            return Bounds<0, T>{};
        } else if constexpr (kLimitsHeld) {
            return rate_lim_.limit.rate;
        } else {
            return Store::design.limits.actuator_rate;
        }
    }

    /** @brief The box on one tick's move at T_s (NDU > 0): formed where the limit or the period was set, or a `constexpr` design's Law's constant. */
    [[nodiscard]] constexpr Bounds<NDU, T> move_limits() const
        requires(NDU > 0)
    {
        if constexpr (kLimitsHeld) {
            return rate_lim_.limit.move;
        } else {
            return Store::kMove;
        }
    }

    /** @brief The demand limit as limits() reports it: the member, or a `constexpr` design's constant. */
    [[nodiscard]] constexpr detail::DemandTerms<NX + NI, T, NC> held_demand() const {
        if constexpr (Demand::constant) {
            return demand_lim_.terms();
        } else {
            return demand_lim_;
        }
    }

    /**
     * @brief The target's reference, less its value at the point: @p y_ref where the target holds it,
     *        beside integrators too, whose own value at the point is another (point_reference);
     *        none where it holds no y_ref
     */
    [[nodiscard]] constexpr decltype(auto) target_reference(const ColVec<NR, T>& y_ref) const {
        if constexpr (NZT == 0) {
            static_cast<void>(y_ref);
            return ColVec<0, T>{};
        } else if constexpr (kPointFeedforward) {
            return detail::formed(detail::minus_column(y_ref, point_.z));
        } else if constexpr (NI > 0) {
            return (y_ref);
        } else {
            return reference_at(y_ref);
        }
    }

    /** @brief The integrated outputs of @p result in the law's scalar: on the measurement y with a filter, on the measured state (Ci·C) without. */
    template<typename R>
    static constexpr Matrix<NI, NM, T> integrated_outputs(const R& result)
        requires(NI > 0)
    {
        if constexpr (kEstimated) {
            return result.integral.Ci.template as<T>();
        } else {
            return result.integral.Ci_x.template as<T>();
        }
    }

    /** @brief Whether every matrix of @p result has a place in the law's stores: finite, and on a masked store zero off its mask. */
    template<typename R>
    [[nodiscard]] static constexpr bool admits(const R& result) {
        bool ok = detail::store_admits<KStore>(result.K.template as<T>());
        if constexpr (NI > 0) {
            ok = ok && detail::store_admits<CiStore>(integrated_outputs(result)) && detail::store_admits<CiuStore>(result.integral.Ci_u.template as<T>())
              && detail::store_admits<UnwindStore>(result.integral.unwind.template as<T>()) && damp::finite_positive(static_cast<T>(result.integral.step));
        }
        if constexpr (kSelected) {
            ok = ok && Integrated::fits(result.integrated_entries, NR);
        }
        if constexpr (kClipPerInput) {
            ok = ok && detail::store_admits<UnseenStore>(result.integral.unseen.template as<T>()); // on a masked store: within the design's structure
            ok = ok && detail::store_admits<PairedStore>(result.integral.paired.template as<T>());
            if constexpr (!Store::pairing_held) {
                ok = ok && (detail::holds_any(result.integral.paired) == Store::kPaired); // the store's design's pairing, or its lack
            }
        }
        if constexpr (kTarget) {
            ok = ok && detail::store_admits<TargetDStore>(result.target.target_d.template as<T>()) && detail::store_admits<TargetRStore>(result.target.target_y_ref.template as<T>());
        } else if constexpr (NZ > NZT) {
            ok = ok && detail::store_admits<typename Store::template TargetR<NXE + NU, NZ, T>>(result.target.target_y_ref.template as<T>()); // a Law whose design has no feedforward takes none
        }
        if constexpr (kHandover) {
            ok = ok && damp::finite_positive(result.fade_time);
        }
        if constexpr (NI > 0) {
            ok = ok && damp::finite_non_negative(static_cast<T>(result.tracking_time)); // and in the runtime's scalar
        }
        if constexpr (kPoint) {
            ok = ok && detail::point_finite(result.operating_point.template as<T>());
        }
        if constexpr (kPointReference) {
            ok = ok && detail::store_admits<Matrix<NR, NYP, T>>(result.reference_map.template as<T>());
        }
        return ok;
    }

    /** @brief @p result's matrices into the law's stores, which admits() has checked they fit. */
    template<typename R>
    constexpr void install(const R& result)
        requires(!Store::constant)
    {
        K = KStore(result.K.template as<T>());
        if constexpr (NI > 0) {
            integral.Ci = CiStore(integrated_outputs(result));
            integral.Ci_u = CiuStore(result.integral.Ci_u.template as<T>());
            integral.unwind = UnwindStore(result.integral.unwind.template as<T>());
            if constexpr (kClipPerInput) {
                integral.unseen = UnseenStore(result.integral.unseen.template as<T>());
                integral.paired = PairedStore(result.integral.paired.template as<T>());
                if constexpr (Store::pairing_held) {
                    paired_ = detail::holds_any(result.integral.paired);
                }
            }
            integral.step = static_cast<T>(result.integral.step);
            tracking_time_ = static_cast<T>(result.tracking_time); // admits(): finite and ≥ 0
            tracking_share_ = detail::tracking_share(integral.step, tracking_time_);
        }
        if constexpr (kSelected) {
            integrated_.take(result.integrated_entries);
        }
        refresh_demand(); // K moved
        if constexpr (kTarget) {
            target = Target(result.target);
        }
        if constexpr (kHandover) {
            handover_.decay = static_cast<T>(detail::fade_decay(result.Ts, result.fade_time)); // admits(): fade_time > 0
        }
        if constexpr (NDU > 0) {
            rate_lim_.set(rate_lim_.limit.rate, static_cast<T>(result.Ts)); // the rate moves over the redesign's period
        }
        if constexpr (kPointReference) {
            take_point(result.operating_point.template as<T>(), result.reference_map.template as<T>()); // after Ci: a measured state's y_ref reads it
        } else if constexpr (kPoint) {
            take_point(result.operating_point.template as<T>(), Matrix<NR, NYP, T>{});
        }
    }

    /** @brief Whether a design's gain runs on this tick: it succeeded and is discrete. Otherwise it does not compile when constant-evaluated (the error names its status) and the law is invalid. */
    template<typename R>
    [[nodiscard]] static constexpr bool usable(const R& result, bool discrete) {
        const bool ok = result.success && discrete;
        if (!ok && damp::is_constant_evaluated()) {
            if constexpr (requires { result.status; }) {
                detail::refuse_failed_design(result.success ? design::DesignStatus::invalid_sample_time : result.status);
            } else {
                detail::refuse_failed_design(); // a gain result with no status
            }
        }
        return ok;
    }

    constexpr ColVec<NX, T> plant_estimate() const
        requires kEstimated
    {
        return detail::leading<NX>(estimator.state_estimate());
    }

    /**
     * @brief The law's state where it is kept, not copied: the measured state with the law's delay
     *        states (absolute), or the state the filter stores (at_command(): a deviation from the
     *        operating point about one, and from the anchor with a disturbance model), whose first
     *        NXL entries are the law's model
     */
    [[nodiscard]] constexpr const auto& law_x() const {
        if constexpr (kEstimated) {
            return detail::Access::at_command(estimator);
        } else {
            return x_;
        }
    }

    /**
     * @brief control's law at the state `x`: law_x(), or on a measured state with no delay states the
     *        reading step() passes straight through. The law runs about the point: a target's
     *        steady state is its move from the point with y_ref (reference_at), x_ref and u_ref added
     *        to it. A planned trajectory (@p Ref LqRef::trajectory) is absolute: a measured state compares with
     *        it as it is (reference_law<LqFrame::absolute>), a filter's deviation with it less the point
     *        (state_reference).
     */
    template<LqRef Ref, typename X>
    constexpr ColVec<NU, T> control_at(const X& x, const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref)
        requires(NMD == 0)
    {
        static_assert(Ref == LqRef::offset || NR == 0, "A planned trajectory in absolute units is a law's without y_ref: with y_ref, x_ref and u_ref add to the target.");
        if (!valid_) {
            return ColVec<NU, T>{}; // a refused design: no command
        }
        if constexpr (ND > 0) {
            static_cast<void>(x);
            target.anchor(estimator, y_ref, detail::on_filter_model<NXE>(detail::on_law_model<NID>(x_ref, u_ref)), u_ref);
            return anchored_law(y_ref);
        } else {
            return law_about<Ref>(x, y_ref, x_ref, u_ref, ColVec<0, T>{});
        }
    }

    /**
     * @brief control's law under the measured disturbance @p d at the state @p x, as control_at's: the
     *        target's move from the point with y_ref and d (SteadyStateTarget::shift); with
     *        @p Ref LqRef::trajectory (no y_ref) its move under d added to the planned trajectory, absolute.
     */
    template<LqRef Ref, typename X>
    constexpr ColVec<NU, T> control_at(const X& x, const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NMD, T>& d)
        requires(NMD > 0)
    {
        static_assert(Ref == LqRef::offset || NR == 0, "A planned trajectory in absolute units is a law's without y_ref: with y_ref, x_ref and u_ref add to the target.");
        if (!valid_) {
            return ColVec<NU, T>{}; // a refused design: no command
        }
        if constexpr (ND > 0) {
            static_cast<void>(x);
            target.anchor(estimator, y_ref, detail::on_filter_model<NXE>(detail::on_law_model<NID>(x_ref, u_ref)), u_ref, d); // under [d̂; d]: about a point, the target's move from it
            return anchored_law(y_ref);
        } else {
            return law_about<Ref>(x, y_ref, x_ref, u_ref, d);
        }
    }

    /**
     * @brief The law about the target for @p y_ref and the measured @p d (none: no entries), (@p x_ref,
     *        @p u_ref) added to it, where no filter reads the target (ND == 0)
     *
     * The target's move from the point, (x_t, u_t), reaches the command only as u_t + K·x_t. A
     * constexpr design's Law folds that into one gain on [d; y_ref] (kFolded, TargetFold) and adds to
     * x* only the entries of x_t that are y_ref itself; a law that holds its matrices forms the
     * target, each delay state's reference u_t. A planned trajectory about a point comes less the
     * point first: x_t added to an absolute x_ref would round at x_op's resolution.
     */
    template<LqRef Ref, typename X>
    constexpr ColVec<NU, T> law_about(const X& x, const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NMD, T>& d)
        requires(ND == 0)
    {
        if constexpr (Ref == LqRef::trajectory && kTarget && kPoint) {
            return law_about<LqRef::offset>(x, y_ref, state_about_point(x_ref), input_about_point(u_ref), d);
        } else if constexpr (kFolded) {
            const auto&        r_t = target_reference(y_ref);
            const TargetInput  w{&d, &r_t};
            const FoldedTarget t{target_rows(TargetGain{}, w), target_rows(TargetOuter{}, w)};
            return law_at<Ref>(x, y_ref, ColVec<NX, T>(x_ref + target_rows(TargetOwn{}, w)), u_ref, t);
        } else if constexpr (kTarget) {
            const auto p = target.shift(target_reference(y_ref), d);
            return law_at<Ref>(x, y_ref, ColVec<NX, T>(x_ref + detail::leading<NX>(p.x)), ColVec<NU, T>(u_ref + p.u), NoFoldedTarget{});
        } else {
            return law_at<Ref>(x, y_ref, x_ref, u_ref, NoFoldedTarget{});
        }
    }

    /** @brief The law about (@p x_a, @p u_a), a folded target @p t with it: the integrators' on @p y_ref, a planned trajectory's (absolute: no point added), or a regulator's. */
    template<LqRef Ref, typename X, typename F>
    constexpr ColVec<NU, T> law_at(const X& x, const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_a, const ColVec<NU, T>& u_a, const F& t) {
        if constexpr (NI > 0) {
            return integral_at(x, y_ref, x_a, u_a, t);
        } else if constexpr (Ref == LqRef::trajectory) {
            return reference_law<kTrajectoryFrame>(x, state_reference(x_a), input_reference(u_a), t);
        } else {
            return reference_law<LqFrame::about_point>(x, x_a, u_a, t);
        }
    }

    /** @brief The integrators' law on @p y_ref about (@p x_a, @p u_a) and a folded target @p t, the error read on the measurement (a filter) or on the state @p x. */
    template<typename X, typename F>
    constexpr ColVec<NU, T> integral_at(const X& x, const ColVec<NR, T>& y_ref, const ColVec<NX, T>& x_a, const ColVec<NU, T>& u_a, const F& t)
        requires(NI > 0)
    {
        if constexpr (kEstimated) {
            // y was measured under the input the last predict applied: take its feedthrough out.
            return integral_law<LqFrame::about_point>(integrated_reference(y_ref), x, x_a, u_a, integral.y, ColVec<NI, T>(integral.Ci_u * applied_.applied), t);
        } else {
            return integral_law<LqFrame::about_point>(reference_at(integrated_reference(y_ref)), x, x_a, u_a, x, ColVec<NI, T>{}, t);
        }
    }

    /** @brief ξ where the law has integrators; none to read otherwise. */
    [[nodiscard]] constexpr const ColVec<NI, T>* integrator_state() const {
        if constexpr (NI > 0) {
            return &integral.xi;
        } else {
            return nullptr;
        }
    }

    /** @brief The share of a clamp's excess back-calculation takes per tick, min(Ts/T_t, 1): the member, or a `constexpr` design's Law's constant. */
    [[nodiscard]] constexpr T back_calculation_share() const
        requires(NI > 0)
    {
        if constexpr (Store::constant) {
            return Store::kTrackingShare;
        } else {
            return tracking_share_;
        }
    }

    /** @brief Whether the integrators are paired with inputs (IntegralAction::paired_inputs): the member, or a `constexpr` design's on its Law and ::Tunable. */
    [[nodiscard]] constexpr bool integrators_paired() const
        requires(NI > 0)
    {
        if constexpr (!kClipPerInput) {
            return false; // one input and one integrator: the only pairing, which the tick has
        } else if constexpr (Store::pairing_held) {
            return paired_;
        } else {
            return Store::kPaired;
        }
    }

    /** @brief A demand limit held as a member: what it takes of K, formed again where K or the limit moved (detail::demand_gains), and its box about the operating point. */
    constexpr void refresh_demand() {
        if constexpr (!Demand::constant) {
            demand_gains_ = detail::demand_gains<NXL>(detail::dense_of(K), held_demand());
        }
        refresh_demand_box();
    }

    /**
     * @brief A demand limit held as a member, about an operating point: its ends, absolute values
     *        of x_s, less x_op on that state (detail::demand_box_about), formed again where the
     *        limit or the point moved. Nothing without a point, and nothing on the tick.
     */
    constexpr void refresh_demand_box() {
        if constexpr (kPoint && !Demand::constant) {
            if constexpr (kEstimated) {
                demand_box_ = detail::demand_box_about(demand_lim_, detail::leading<NX>(estimator.operating_point().x)); // the filter holds x_op
            } else {
                demand_box_ = detail::demand_box_about(demand_lim_, ColVec<NX, T>(detail::dense_of(point_.x)));
            }
        }
    }

    /** @brief The box the tick clamps a demand into, for a limit held as a member: the limit's own, or about an operating point the one less x_op (demand_box_). */
    [[nodiscard]] constexpr const Bounds<NC, T>& demand_box() const
        requires(!Demand::constant)
    {
        if constexpr (kPoint) {
            return demand_box_;
        } else {
            return demand_lim_.lim;
        }
    }

    static constexpr size_t NK = NXL + NI; ///< K's columns: the law's model, then the integrators

    /** @brief The column of K a demand limit's term @p j reads: the plant's states, then the integrators after the delay states. */
    [[nodiscard]] static constexpr size_t term_column(size_t j) {
        return (j < NX) ? j : (NXL + (j - NX));
    }

    /** @brief The columns of a demand limit's terms, which its outer terms are among: every column but the delay states'. */
    static constexpr damp::array<bool, NK> kTermColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = 0; j < NX + NI; ++j) {
            c[term_column(j)] = true;
        }
        return c;
    }();

    /** @brief A demand limit that is a constant of the type: the columns of its outer terms (none where it is off), and the others. */
    static constexpr damp::array<bool, NK> kOuterColumns = [] {
        damp::array<bool, NK> c{};
        if constexpr (Demand::constant && NC == 1) {
            for (size_t j = 0; j < NX + NI && Demand::state < NX; ++j) {
                c[term_column(j)] = Demand::own(0, j);
            }
        }
        return c;
    }();

    /** @brief A demand limit of nested caps that is a constant of the type: the columns of cap @p Cap's own terms, innermost first. */
    template<size_t Cap>
    static constexpr damp::array<bool, NK> kOwnColumns = [] {
        damp::array<bool, NK> c{};
        if constexpr (Demand::constant) {
            for (size_t j = 0; j < NX + NI && Demand::state < NX; ++j) {
                c[term_column(j)] = Demand::own(Cap, j);
            }
        }
        return c;
    }();

    /** @brief The columns no cap of a demand limit that is a constant of the type takes as its own. */
    static constexpr damp::array<bool, NK> kFreeColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = 0; j < NK; ++j) {
            c[j] = true;
        }
        if constexpr (Demand::constant) {
            for (size_t k = 0; k < NC; ++k) {
                for (size_t j = 0; j < NX + NI && Demand::state < NX; ++j) {
                    c[term_column(j)] = c[term_column(j)] && !Demand::own(k, j);
                }
            }
        }
        return c;
    }();

    /** @brief The columns kOuterColumns does not take. */
    static constexpr damp::array<bool, NK> kInnerColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = 0; j < NK; ++j) {
            c[j] = !kOuterColumns[j];
        }
        return c;
    }();

    /** @brief The integrators' columns of K, the last NI: the ones ∂u/∂ξ = −K reads (command_move). */
    static constexpr damp::array<bool, NK> kIntegratorColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = NXL; j < NK; ++j) {
            c[j] = true;
        }
        return c;
    }();

    /** @brief A move of the integrators, read at K's columns: at integrator i's column, entry i of the move (command_move). */
    struct IntegratorMove {
        const ColVec<NI, T>* dxi{}; ///< The move of ξ

        /** @brief The move's entry at K's column @p C, one of the integrators'. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            static_assert(C >= NXL, "Only the integrators' columns of K read a move of ξ.");
            return (*dxi)(C - NXL);
        }
    };

    /**
     * @brief ∂u/∂ξ·@p dxi: the move of the command a move of the integrators by dxi makes, −K's
     *        integrator columns times it, each input's row over the entries the gain's store holds
     *        (a `constexpr` design's zeros no code), with no read of K at an index the compiler does
     *        not know
     */
    constexpr ColVec<NU, T> command_move(const ColVec<NI, T>& dxi) const
        requires(NI > 0)
    {
        ColVec<NU, T> out{};
        command_move_rows(out, IntegratorMove{&dxi}, damp::make_index_sequence<NU>{});
        return out;
    }

    /** @brief command_move()'s inputs @p I. */
    template<size_t... I>
    constexpr void command_move_rows(ColVec<NU, T>& out, const IntegratorMove& move, damp::index_sequence<I...> /*inputs*/) const {
        ((out[I] = -detail::store_row_times<I, kIntegratorColumns>(K, move)), ...);
    }

    /**
     * @brief z = [x − x*; ξ], what K multiplies, read in its pieces at K's columns and never built:
     *        x − x* on the plant's states, x − u* on the delay states (each one's reference is the input
     *        that holds the point), ξ after. With @p Frame LqFrame::about_point x* and u* are about the operating
     *        point, and a measured state's x_op and u_op come off first.
     */
    template<size_t NS, LqFrame Frame>
    struct Deviation {
        const ColVec<NS, T>* x{};     ///< The law's state: the plant's, then its delay states (any after them unread)
        const ColVec<NX, T>* x_ref{}; ///< x*
        const ColVec<NU, T>* u_ref{}; ///< u*
        const ColVec<NI, T>* xi{};    ///< ξ (none without integrators)
        const Point*         point{}; ///< The operating point a measured state is about (none without one)

        static constexpr bool kLessPoint = kPointState && Frame == LqFrame::about_point; ///< x* about the point, on a measured state: x_op off first

        /**
         * @brief @p v less entry @p I of the point's store @p p, formed (detail::formed) where the
         *        store holds one: K multiplies it, and under fast-math K·(x − x_op) with K and x_op
         *        constants of a Law's type folds to K·x − K·x_op, rounded at K·x_op's resolution
         */
        template<size_t I, typename S>
        [[nodiscard]] static constexpr T less_point(T v, const S& p) {
            if constexpr (detail::store_holds<S, I, 0>()) {
                return detail::formed(detail::less_column_entry<I>(v, p));
            } else {
                return v;
            }
        }

        /** @brief z's entry @p C: on a measured state about a point, (x − x_op) − x*, the deviation first. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            if constexpr (C < NX) {
                if constexpr (kLessPoint) {
                    return less_point<C>((*x)(C), point->x) - (*x_ref)(C);
                } else {
                    return (*x)(C) - (*x_ref)(C);
                }
            } else if constexpr (C < NXL) {
                if constexpr (kLessPoint) {
                    return less_point<(C - NX) % NU>((*x)(C), point->u) - (*u_ref)((C - NX) % NU);
                } else {
                    return (*x)(C) - (*u_ref)((C - NX) % NU);
                }
            } else {
                return (*xi)(C - NXL);
            }
        }
    };

    /** @brief No folded target: the law is about (x*, u*) alone. */
    struct NoFoldedTarget {};

    /** @brief What a folded target adds to the command at [d; y_ref] (TargetFold). */
    struct FoldedTarget {
        ColVec<NU, T>                  u{};     ///< N·[d; y_ref], added to u*
        ColVec<TargetOuter::rows(), T> outer{}; ///< What of it the demand limit's outer terms ask (no entries where they ask none)
    };

    /** @brief What a folded target is per unit of, read in place: the measured disturbance d, then y_ref, about the operating point less its value there. */
    struct TargetInput {
        const ColVec<NMD, T>* d{};     ///< d (no entries without one)
        const ColVec<NZT, T>* y_ref{}; ///< y_ref, the target's

        /** @brief Entry @p C of [d; y_ref]. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            if constexpr (C < NMD) {
                return (*d)(C);
            } else {
                return (*y_ref)(C - NMD);
            }
        }
    };

    /** @brief A folded target's store @p m times [d; y_ref]. */
    template<typename S>
    static constexpr ColVec<S::rows(), T> target_rows(const S& m, const TargetInput& w) {
        ColVec<S::rows(), T> out{};
        detail::store_rows_times<NMD + NZT>(out, m, w, damp::make_index_sequence<S::rows()>{});
        return out;
    }

    /** @brief The entries of z (@p Z, read in place) at a demand limit held as a member's outer terms, 0 at its other terms: a choice made at run time. */
    template<typename Z>
    struct OuterTerms {
        const Z*      z{};      ///< z
        const Demand* demand{}; ///< The limit, whose outer terms are the ones read

        /** @brief z's entry @p C where it is an outer term, else 0. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            static_assert(C < NX || C >= NXL, "A delay state is none of a demand limit's terms.");
            constexpr size_t j = (C < NX) ? C : (NX + (C - NXL));
            return demand->outer(j) ? static_cast<T>(detail::column_entry<C>(*z)) : T{0};
        }
    };

    /** @brief The entries of z (@p Z, read in place) at cap @p cap's own terms of a demand limit held as a member, 0 at its other terms: a choice made at run time. */
    template<typename Z>
    struct OwnTerms {
        const Z*      z{};      ///< z
        const Demand* demand{}; ///< The limit, whose cap's own terms are the ones read
        size_t        cap{};    ///< The cap, innermost first

        /** @brief z's entry @p C where it is the cap's own term, else 0. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            static_assert(C < NX || C >= NXL, "A delay state is none of a demand limit's terms.");
            constexpr size_t j = (C < NX) ? C : (NX + (C - NXL));
            return demand->own(cap, j) ? static_cast<T>(detail::column_entry<C>(*z)) : T{0};
        }
    };

    /** @brief Row @p I of K over each cap's own columns times @p z, into @p own: the caps of a `constexpr` design's Law, each at the columns of the type. */
    template<size_t I, typename Z, size_t... Cap>
    constexpr void own_rows(ColVec<NC, T>& own, const Z& z, damp::index_sequence<Cap...> /*caps*/) const {
        ((own(Cap) = detail::store_row_times<I, kOwnColumns<Cap>>(K, z)), ...);
    }

    /**
     * @brief What nested caps move one input's demand on s by: each cap's sum, @p demand its own
     *        terms' share and then the clamped sums of the caps inside it, clamped into its box in
     *        @p box, innermost first, less the same sums unclamped, over the outermost caps
     *
     * A cap's parent (@p caps, DemandTerms or ConstDemand) is after it, so its sum is whole when
     * the loop reaches it. Slot NC gathers the outermost caps. Where no cap binds, each clamp hands
     * its sum through and the two gathers are the same sums in the same order: the excess is 0
     * exactly, as k_s·(clamp(d) − d) is for one cap.
     */
    template<typename Caps>
    [[nodiscard]] static constexpr T nested_excess(const ColVec<NC, T>& demand, const Bounds<NC, T>& box, const Caps& caps) {
        damp::array<T, NC + 1> clamped{};
        damp::array<T, NC + 1> whole{};
        for (size_t c = 0; c < NC; ++c) {
            clamped[c] = demand(c);
            whole[c] = demand(c);
        }
        for (size_t c = 0; c < NC; ++c) {
            const size_t p = caps.parent(c);
            clamped[p] += damp::clamp(clamped[c], box.lower(c), box.upper(c));
            whole[p] += whole[c];
        }
        return clamped[NC] - whole[NC];
    }

    /**
     * @brief The command u = u_a − K·z, z read through @p z, then the outer terms' demand on the demand
     *        limit's state clamped: the command record() takes, and what it asked before that clamp.
     *        With @p Frame LqFrame::about_point, u_a is about the operating point and u_op adds to it; otherwise it is
     *        absolute (a target's, a trajectory's, an estimator's anchor).
     *
     * Per input, with k_s its gain on the state s the limit asks of: the outer terms make
     * o = K_outer·z, and ask d = −o/k_s of s; the command moves by k_s·(clamp(d) − d), 0 where d is
     * inside the box, so that the outer terms ask clamp(d) (k_s·clamp(d) for −o). A design's own
     * limit is structure on its Law: K splits by its mask into the outer terms' columns and the
     * others, the two products are the row's terms once, and k_s and 1/k_s are constants of the type,
     * an input that does not act on s no code at all. A limit held as a member (::Tunable with one,
     * ::Dense) takes its outer terms at run time, and k_s and 1/k_s from where K or the limit was set
     * (detail::DemandGains), 0 for an input that does not act. No division and no read of K at an
     * index the compiler does not know.
     *
     * About a folded target (TargetFold) @p u_a has the target's gain on [d; y_ref] in it, and
     * @p target_outer is what of it the outer terms ask (no entries where they ask none).
     *
     * Nested caps (DemandLimits, NC > 1) ask per cap: each cap's own terms make its share of d,
     * the clamped sums of the caps inside it add to it, and the command moves by k_s times what
     * the outermost clamps took off (nested_excess). On a `constexpr` design's Law each cap's own
     * columns are a masked product and @p target_outer holds a share per cap, rows c·NU + i.
     */
    template<LqFrame Frame, size_t NA, typename Z, size_t NO>
    constexpr ColVec<NU, T> command(const ColVec<NA, T>& u_a, const Z& z, const ColVec<NO, T>& target_outer) {
        ColVec<NU, T> asked{};
        ColVec<NU, T> u{};
        command_rows<Frame>(asked, u, u_a, z, target_outer, damp::make_index_sequence<NU>{});
        return record(asked, u);
    }

    /** @brief command()'s inputs @p I. */
    template<LqFrame Frame, size_t NA, typename Z, size_t NO, size_t... I>
    constexpr void command_rows(ColVec<NU, T>& asked, ColVec<NU, T>& u, const ColVec<NA, T>& u_a, const Z& z, const ColVec<NO, T>& target_outer, damp::index_sequence<I...> /*inputs*/) const {
        (command_row<I, Frame>(asked, u, u_a(I), z, target_outer), ...);
    }

    /** @brief The operating point a measured state reads in its deviation, none otherwise. */
    [[nodiscard]] constexpr const Point* point_state() const {
        if constexpr (kPointState) {
            return &point_;
        } else {
            return nullptr;
        }
    }

    /** @brief command()'s input @p I, at u_a's @p u_a, u_op added where it is about the point (@p Frame). */
    template<size_t I, LqFrame Frame, typename Z, size_t NO>
    constexpr void command_row(ColVec<NU, T>& asked, ColVec<NU, T>& u, T u_a_dev, const Z& z, const ColVec<NO, T>& target_outer) const {
        static_cast<void>(target_outer);
        T u_a = u_a_dev;
        if constexpr (kPoint && Frame == LqFrame::about_point) {
            u_a = detail::more_column_entry<I>(u_a_dev, point_.u); // u_op + δu
        }
        if constexpr (!Demand::constant && NC > 1) {
            asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z);
            ColVec<NC, T> demand{};
            for (size_t c = 0; c < NC; ++c) {
                demand(c) = -detail::store_row_times<I, kTermColumns>(K, OwnTerms<Z>{&z, &demand_lim_, c}) * demand_gains_.inv_k_s(I);
            }
            u(I) = asked(I) + (demand_gains_.k_s(I) * nested_excess(demand, demand_box(), demand_lim_));
        } else if constexpr (!Demand::constant) {
            const T outer = detail::store_row_times<I, kTermColumns>(K, OuterTerms<Z>{&z, &demand_lim_});
            asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z);
            const T demand = -outer * demand_gains_.inv_k_s(I);
            u(I) = asked(I) + (demand_gains_.k_s(I) * (demand_box().saturate(demand) - demand));
        } else if constexpr (Store::kDemandGains.inv_k_s(I) == T{0}) {
            asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z); // no limit, or this input does not act on its state
            u(I) = asked(I);
        } else if constexpr (NC > 1) {
            ColVec<NC, T> own{};
            own_rows<I>(own, z, damp::make_index_sequence<NC>{});
            T capped = own(0);
            for (size_t c = 1; c < NC; ++c) {
                capped += own(c);
            }
            asked(I) = u_a - (detail::store_row_times<I, kFreeColumns>(K, z) + capped);
            ColVec<NC, T> demand{};
            for (size_t c = 0; c < NC; ++c) {
                T asks = -own(c);
                if constexpr (NO > 0) {
                    asks += target_outer((c * NU) + I); // −K_own·(z − x_t)
                }
                demand(c) = asks * Store::kDemandGains.inv_k_s(I);
            }
            u(I) = asked(I) + (Store::kDemandGains.k_s(I) * nested_excess(demand, Demand::lim, Demand{}));
        } else {
            const T outer = detail::store_row_times<I, kOuterColumns>(K, z);
            asked(I) = u_a - (detail::store_row_times<I, kInnerColumns>(K, z) + outer);
            T asks = -outer;
            if constexpr (NO > 0) {
                asks += target_outer(I); // −K_outer·(z − x_t)
            }
            const T demand = asks * Store::kDemandGains.inv_k_s(I);
            u(I) = asked(I) + (Store::kDemandGains.k_s(I) * (Demand::lim.saturate(demand) - demand));
        }
    }

    /**
     * @brief The command: @p u clamped into its limits, with Holds::handover the handover's mismatch added first. The
     *        law keeps it, and @p asked (u before any clamp, the mismatch with it) for the integrators.
     */
    constexpr ColVec<NU, T> record(const ColVec<NU, T>& asked, const ColVec<NU, T>& u) {
        if constexpr (kHandover) {
            const ColVec<NU, T> e = fade(u);
            return emit(ColVec<NU, T>(asked + e), ColVec<NU, T>(u + e)); // a feedforward to the integrators, not saturation
        } else {
            return emit(asked, u);
        }
    }

    /** @brief The handover's mismatch this command carries: e = u_tracked − @p u on the first after a track, then e decayed once per command. */
    constexpr ColVec<NU, T> fade(const ColVec<NU, T>& u)
        requires kHandover
    {
        if constexpr (Store::constant) {
            return handover_.carried(u, Store::kFadeDecay);
        } else {
            return handover_.carried(u, handover_.decay);
        }
    }

    /**
     * @brief The memory a track leaves: the law's command at this state (@p law runs control), the
     *        integrators preloaded toward @p u clamped into the actuator limits and the command again
     *        at them, and @p u recorded as the input applied: the base of the next move, and the
     *        command the integrators compare it with. With Holds::handover the next command takes the mismatch
     *        with that clamped u.
     */
    template<typename Control>
    constexpr void follow(const ColVec<NU, T>& u, const Control& law) {
        const ColVec<NU, T> from = clamp_input(u); // the law cannot emit more: what it hands over from
        if constexpr (kHandover) {
            handover_.clear(); // the law's own command, with no fade
        }
        if constexpr (kRecord) {
            const Record before = applied_; // the input applied last period, which each command here moves from
            static_cast<void>(law());
            if constexpr (NI > 0) {
                if (valid_) {
                    const ColVec<NI, T> xi = integral.xi + (integral.unwind * ColVec<NU, T>(from - integral.asked));
                    integral.xi = clamp_integral(xi); // least squares with NI < NU, short of u where the limit binds
                    applied_ = before;
                    static_cast<void>(law()); // the error, the command before the clamps and the command at that ξ
                }
                integral.asked = u; // what the applied u is compared with: no excess to hold or unwind
            }
            applied_.record(u, ColVec<NU, T>{}); // all of it the law's from here: the next move is from u
        } else if constexpr (NDU > 0) {
            static_cast<void>(law); // no memory but the move's base
            last_ = u;
        } else {
            static_cast<void>(law); // no memory: the state is all update holds
        }
        if constexpr (kHandover) {
            handover_.hand_over(from);
        }
    }

    /**
     * @brief The command: @p u clamped into its move's box about u_prev (NDU > 0), then into the
     *        actuator box, which wins where the two do not meet. The law keeps it, and @p asked (u
     *        before any clamp) for the integrators.
     */
    constexpr ColVec<NU, T> emit(const ColVec<NU, T>& asked, const ColVec<NU, T>& u) {
        const ColVec<NU, T> out = clamp_input(moved(u));
        if constexpr (NI > 0) {
            integral.asked = asked;
        } else {
            static_cast<void>(asked);
        }
        if constexpr (kRecord) {
            applied_.emit(out); // the input applied until a back_calculate says otherwise
        } else if constexpr (NDU > 0) {
            last_ = out;
        }
        return out;
    }

    /**
     * @brief @p u with each move from u_prev clamped into the move limit (NDU > 0), @p u itself
     *        without one. u_prev is the law's share of the input applied last tick: the record's
     *        (back_calculate's, else the last command, as the last predict took it), or on a law
     *        that keeps no record the last command, or what back_calculate reported since.
     */
    [[nodiscard]] constexpr decltype(auto) moved(const ColVec<NU, T>& u) const {
        if constexpr (NDU == 0) {
            return (u);
        } else {
            ColVec<NU, T>       out = u;
            const Bounds<NU, T> box = move_limits(); // the rate times T_s, formed when the limit or the period was set
            for (size_t j = 0; j < NU; ++j) {
                T base{};
                if constexpr (kRecord) {
                    base = applied_.applied(j) - applied_.feedforward(j);
                } else {
                    base = last_(j);
                }
                const T move = u(j) - base; // an unbounded end is never passed, so no sum with ±max() is formed
                const T up = box.upper(j);
                const T down = box.lower(j);
                if (move > up) {
                    out(j) = base + up;
                } else if (move < down) {
                    out(j) = base + down;
                }
            }
            return out;
        }
    }

    /**
     * @brief u = u* − K·z, z = [x − x*; ξ] (Deviation), x the law's state (@p x, its first NXL
     *        entries), x* the plant's @p x_ref, each delay state's reference @p u_ref: about the
     *        operating point (@p Frame LqFrame::about_point: x the law's state as it holds it, the point added to x*
     *        and u*), or absolute (a measured state, and x* and u* absolute); with a folded target
     *        @p t the rest of its command adds to u*, x_ref already about y_ref
     */
    template<LqFrame Frame, size_t NS, typename F>
    constexpr ColVec<NU, T> reference_law(const ColVec<NS, T>& x, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const F& t) {
        const Deviation<NS, Frame> z{&x, &x_ref, &u_ref, integrator_state(), point_state()};
        if constexpr (damp::is_same_v<F, NoFoldedTarget>) {
            static_cast<void>(t);
            return command<Frame>(u_ref, z, ColVec<0, T>{});
        } else {
            return command<Frame>(ColVec<NU, T>(u_ref + t.u), z, t.outer);
        }
    }

    /**
     * @brief The law (reference_law<@p Frame>), then the integrators' error from @p y_ref and the
     *        measurement, with the feedthrough @p fed (Ci·D·u) it carries added back
     *
     * About a point each difference of large terms is formed (detail::formed) before the next term
     * meets it: on the measured state y_ref comes less its value at the point, then Ci·x, absolute, is
     * taken off it; through a filter y_ref and the reading are both absolute, and their difference is
     * formed before the feedthrough adds to it. Under fast-math (y_ref + Ci·D·u) − y would otherwise
     * round the feedthrough at y_ref's resolution every tick: 2.4e-4 at y_ref = 4096 in float.
     */
    template<LqFrame Frame, size_t NS, size_t NMeas, typename F>
    constexpr ColVec<NU, T> integral_law(
        const ColVec<NI, T>&    y_ref,
        const ColVec<NS, T>&    x,
        const ColVec<NX, T>&    x_ref,
        const ColVec<NU, T>&    u_ref,
        const ColVec<NMeas, T>& meas,
        const ColVec<NI, T>&    fed,
        const F&                t
    ) {
        const ColVec<NU, T> u = reference_law<Frame>(x, x_ref, u_ref, t);
        hold_error(y_ref, meas, fed);
        return u;
    }

    /** @brief The integrators' error from their references @p y_ref and the measurement, held for the next predict (integral_law). */
    template<size_t NMeas>
    constexpr void hold_error(const ColVec<NI, T>& y_ref, const ColVec<NMeas, T>& meas, const ColVec<NI, T>& fed)
        requires(NI > 0)
    {
        if constexpr (kPointIntegral) {
            integral.e = ColVec<NI, T>((detail::formed(y_ref) - (integral.Ci * meas)) + fed); // y_ref − y_op, formed
        } else if constexpr (kPoint) {
            integral.e = ColVec<NI, T>(detail::formed(ColVec<NI, T>(y_ref - (integral.Ci * meas))) + fed); // y_ref − y, both absolute
        } else {
            integral.e = ColVec<NI, T>((y_ref - (integral.Ci * meas)) + fed);
        }
    }

    /** @brief What K multiplies about an anchored filter's target: its stored deviation on the law's model, then ξ (the filter holds d̂ there). */
    template<typename X>
    struct AnchoredDeviation {
        const X*             x{};  ///< The filter's state, at_command()
        const ColVec<NI, T>* xi{}; ///< ξ

        /** @brief Entry @p C of [x; ξ]. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            if constexpr (C < NXL) {
                return (*x)(C);
            } else {
                return (*xi)(C - NXL);
            }
        }
    };

    /**
     * @brief u = u_a − K·(the deviation the command meets), read in the estimator, which its caller
     *        has anchored on the target for @p y_ref; with integrators ξ beside it and their error held
     *
     * About a point the anchor is the target's move from it with y_ref − y_op, which the estimator
     * holds as it is (SteadyStateTarget::anchor): K multiplies the deviation from the target
     * itself, not from a target rounded at x_op's resolution. u_a is read absolute, u_op added, so
     * it is the command at the target.
     *
     * Beside integrators the target is under d̂ on their outputs too, so a move of d̂ is no error to
     * them: the deviation from it and ξ are the plain LQI's, and the filter's error drives them
     * without hearing back. The filter's poles and the LQI's are the loop's, as without the other.
     */
    constexpr ColVec<NU, T> anchored_law(const ColVec<NZ, T>& y_ref)
        requires(ND > 0)
    {
        if constexpr (NI > 0) {
            const ColVec<NI, T> fed(integral.Ci_u * applied_.applied); // the input y was read under: before the command replaces it
            const auto&         x = detail::Access::at_command(estimator);
            const ColVec<NU, T> u = command<LqFrame::absolute>(estimator.anchor_input(), AnchoredDeviation<damp::remove_cvref_t<decltype(x)>>{&x, &integral.xi}, ColVec<0, T>{});
            hold_error(integrated_reference(y_ref), integral.y, fed);
            return u;
        } else {
            static_cast<void>(y_ref);
            return command<LqFrame::absolute>(estimator.anchor_input(), detail::Access::at_command(estimator), ColVec<0, T>{});
        }
    }

    /**
     * @brief predict() but the command asked's move: the integrators (integrate), the estimator and
     *        the delay states. What step() and track() predict with: the command their control
     *        forms next replaces the command asked, so moving it with ξ would be work for nothing.
     */
    constexpr void time_update() {
        if constexpr (NI > 0) {
            integrate();
        }
        if constexpr (kEstimated && NMD > 0) {
            estimator.predict(detail::stacked(applied_.applied, measured_)); // the measured d the last control took, held over the period
        } else if constexpr (kEstimated) {
            estimator.predict(applied_.applied);
        }
        if constexpr (NID > 0 && !kEstimated) {
            for (size_t i = NXL; i-- > NX + NU;) { // oldest first: each delay state takes the one before it
                x_(i) = x_(i - NU);
            }
            for (size_t j = 0; j < NU; ++j) {
                x_(NX + j) = applied_.applied(j);
            }
        }
    }

    /**
     * @brief The command asked moved with the integrators from @p from to where they are, by
     *        ∂u/∂ξ·Δξ (command_move): the command at the new ξ and the state the last control met
     *
     * Both anti-windups keep the command asked so. A back_calculate before the next control
     * compares the input it reports with it, and so does a second predict (a missed tick): the
     * law's own command at the new ξ is no clamp, and an excess is what the command at the new ξ
     * is past the clamp. Left at the old ξ's, it read a report of the new ξ's command as a clamp
     * of ∂u/∂ξ·Δξ, which held part of a conditional step, and a back-calculation took the old
     * excess back again (#403). Δξ is the move ξ made, after its limits; with one input and one
     * integrator its command's move is one multiply. step() and track() leave it out
     * (time_update): their control replaces the command asked.
     */
    constexpr void move_asked(const ColVec<NI, T>& from)
        requires(NI > 0)
    {
        integral.asked = ColVec<NU, T>(integral.asked + command_move(ColVec<NI, T>(integral.xi - from)));
    }

    /**
     * @brief Integrate the held error less the applied input's feedthrough Ci·D·u, into the
     *        integrators' limits, against a clamp (the input and move limits, the demand limit, or
     *        one back_calculate reported): the integrators take the part of their step h·e whose
     *        push on each input that input's excess leaves, never more than the push and never
     *        against it (conditional integration), or with a tracking time T_t > 0
     *        the whole step, less min(Ts/T_t, 1) of the excess through (∂u/∂ξ)⁺ (back-calculation,
     *        IntegralAction::tracking_time)
     *
     * The excess is the applied input less the command asked (with any feedforward a
     * back_calculate reported): negative where a clamp cut input j off from above, positive from
     * below. Where no clamp cut, the applied input is the command asked itself, bit for bit: each
     * limit hands its input through where it does not bind (the demand limit adds
     * k_s·(clamp(d) − d), an exact 0, the input and move limits select it), and the two are stored
     * and read back from memory, out of the compiler's reach, so their difference is 0 exactly on
     * every target and under any floating-point flags, not a rounding of two formulas. Neither
     * anti-windup decides on it: both take it in proportion, so an excess that rounds to a few
     * ulps moves the integrators by as little.
     *
     * The held error is left at the feedthrough Ci·D·u of the input just applied, as
     * point_error() starts it: a second predict before the next control (a missed tick) integrates
     * what a back_calculate in between moved that feedthrough by, −h·Ci·D·Δu, and 0 without one,
     * not −h·Ci·D·u. The same product forms both, so with no report between them the second
     * difference is 0 on the same operands.
     */
    constexpr void integrate()
        requires(NI > 0)
    {
        const ColVec<NI, T> fed(integral.Ci_u * applied_.applied); // no code where D = 0 on a `constexpr` design's Law: the product is masked
        const ColVec<NI, T> e = integral.e - fed;
        const T             h = integrator_step();
        if constexpr (Store::constant) {
            if constexpr (Store::kTrackingTime > T{0}) { // the design's choice: the other is no code
                unwind_against_clamp(e, h);
            } else {
                integrate_within_clamp(e, h);
            }
        } else if (tracking_time_ > T{0}) {
            unwind_against_clamp(e, h);
        } else {
            integrate_within_clamp(e, h);
        }
        integral.e = fed; // the period's error taken: a predict before the next control integrates 0, as point_error()'s start
    }

    /** @brief The change of ξ that takes the last command onto the input applied: (∂u/∂ξ)⁺ times the excess, the applied input less the command asked (0 where no clamp cut). */
    constexpr ColVec<NI, T> excess_in_xi() const {
        return ColVec<NI, T>(integral.unwind * ColVec<NU, T>(applied_.applied - integral.asked));
    }

    /** @brief The excess taken to the integrators paired with inputs: each input's, over its integrator's (∂u/∂ξ)ⱼᵢ, on that integrator alone (IntegralAction::paired_inputs). */
    constexpr ColVec<NI, T> excess_paired() const
        requires(kClipPerInput)
    {
        return ColVec<NI, T>(integral.paired * ColVec<NU, T>(applied_.applied - integral.asked));
    }

    /** @brief What back-calculation moves ξ by per unit of its share: the excess through the pairing where the integrators are paired with inputs, else through (∂u/∂ξ)⁺. */
    constexpr ColVec<NI, T> excess_taken() const {
        if constexpr (kClipPerInput && !Store::pairing_held) {
            if constexpr (Store::kPaired) {
                return excess_paired();
            } else {
                return excess_in_xi();
            }
        } else if constexpr (kClipPerInput) {
            return paired_ ? excess_paired() : excess_in_xi();
        } else {
            return excess_in_xi();
        }
    }

    /**
     * @brief Back-calculation: the integrators advance by h·e and take back min(Ts/T_t, 1) of the
     *        excess, the applied input less the command asked, through (∂u/∂ξ)⁺, into their limits
     *
     * The excess is the last command's, asked at the ξ before this predict; predict() then moves
     * the command asked with ξ (move_asked). A second predict before the next control takes back
     * what the command at the new ξ is still past the clamp:
     * at T_t ≤ Ts with at least as many integrators as inputs, nothing more after the first
     * predict's step, so the command rests on the limit, where the old excess taken again put it
     * as far past the limit's other side.
     */
    constexpr void unwind_against_clamp(const ColVec<NI, T>& e, T h) {
        integral.xi = clamp_integral(ColVec<NI, T>((integral.xi + (h * e)) + (back_calculation_share() * excess_taken()))); // a limit narrowed at run time pulls ξ in
    }

    /**
     * @brief Conditional integration: the integrators advance by the part of their step h·e whose
     *        push on each input leaves that input at the clamp it was past, decided per input:
     *        never more and never backward, and an input no clamp cut takes the whole push
     *
     * The step is decided on the command it moves, not held whole or taken whole. The last
     * command, asked at ξ, was past a limit by an excess εⱼ on input j (the applied input less the
     * asked: εⱼ < 0 where a clamp cut it from above). The whole step's push on input j is
     * pⱼ = (∂u/∂ξ·h·e)ⱼ, and the input keeps pⱼ + εⱼ of it, kept between 0 and pⱼ: pⱼ + cⱼ, with the
     * cut cⱼ = clamp(εⱼ, −pⱼ, 0) (between −pⱼ and 0, whichever way pⱼ points). What the inputs keep
     * goes back to ξ through (∂u/∂ξ)⁺, and a direction of ξ no input sees keeps its whole step:
     * @f[ \Delta\xi = \left(\tfrac{\partial u}{\partial \xi}\right)^{+} (p + c) + N\,h\,e,
     *     \qquad N = I - \left(\tfrac{\partial u}{\partial \xi}\right)^{+} \tfrac{\partial u}{\partial \xi}. @f]
     * Per input:
     * - no clamp cut: εⱼ = 0 exactly, so cⱼ = 0, the whole push;
     * - the push leads the command away from the clamp: cⱼ = 0, the whole push;
     * - the push leads into the clamp further than the command was past it: the excess comes off
     *   it, so the next command at this state asks for the limit plus the rest, and sits on it;
     * - an excess larger than the push: the input's push is held whole, pⱼ + cⱼ = 0 exactly, and
     *   what was held before is never given up (a jump of another term through the limit does not
     *   reset it, as back-calculation of a short tracking time would).
     *
     * N, the projector on the directions of ξ no input sees, is formed where (∂u/∂ξ)⁺ is (the
     * design and set_gains, detail::integrator_maps), from the same SVD, and is exactly 0 where
     * ∂u/∂ξ has full column rank. Every design's has: a direction of ξ that moved no input would
     * hold an integrator's mode at 1, which no stabilizing gain leaves, so N has a nonzero only
     * after a set_gains(K) of such a K. With every input held, then, p + c is 0 entry by entry and
     * ξ does not move, exactly, as with one input and one integrator. Written as h·e + (∂u/∂ξ)⁺·c, the same in exact arithmetic, a held tick
     * moved ξ by (I − (∂u/∂ξ)⁺·∂u/∂ξ)·h·e rounded: about cond(∂u/∂ξ)·ε·|h·e|, the same every tick
     * while y_ref stays out of reach, a drift of 0.014 over 20000 ticks at cond 1000 in float with both
     * inputs on their limits. The price is on the free tick: its step is (∂u/∂ξ)⁺·∂u/∂ξ·h·e + N·h·e,
     * h·e to rounding (cond(∂u/∂ξ)·ε of it), no longer exactly; at rest, e = 0, it is 0 exactly.
     *
     * With as many integrators as inputs and ∂u/∂ξ of full rank, the push on input j after the cut
     * is pⱼ + cⱼ: an input that is free takes its whole push, whatever the others' clamps, and the
     * integrators move however that needs, an integrator past its own step or against it. A last
     * clamp of each integrator into [0, h·eᵢ] would put back the coupling this rule removes, and
     * there is none. (∂u/∂ξ)⁺ maps what the inputs keep by least squares where it cannot be met
     * exactly: with fewer integrators than inputs a held input still takes part of the push (the
     * integrators cannot move one input alone).
     *
     * Clipping each integrator's step after the excess was taken through (∂u/∂ξ)⁺ (#389) let the
     * excess of an input held on its limit take from the step of an integrator whose input was
     * free: the free channel kept a steady error that depended on how the law got there (#393),
     * 4 times back-calculation's on a coupled 2 × 2 law, and on one integrator with two inputs it
     * held the integrator with the second input free. Per input, a steady state with input j held
     * and the others free has (∂u/∂ξ·e)ₖ = 0 on each free input k: the gain's own cross-coupling of
     * the held channel's error, e₁ = −(J₁₀/J₁₁)·e₀ on two, back-calculation's steady state too.
     * Clearing it needs a pairing of integrators with inputs, which the gain does not carry:
     * IntegralAction::paired_inputs gives one, and with it each integrator holds against its own
     * input's clamp alone (hold_paired), and back-calculation takes each input's excess off its own
     * integrator (excess_taken).
     *
     * Holding the whole step whenever the last command was clamped, and taking it whole whenever it
     * was not, made the command hunt across its limit (#362): taking the part the excess leaves keeps
     * the unclamped command at the limit plus one step's push, less what the feedback fell since,
     * so the command rests on the limit while the error drives it there and leaves it once the
     * push no longer covers the fall. It is the PID's hold (detail::hold_against_clamp), per input.
     *
     * With one input and one integrator the rule is clipped in ξ, h·e + ε/(∂u/∂ξ) between 0 and
     * h·e, the same in exact arithmetic, with a held step 0 and a free one h·e, both exactly: no
     * product with ∂u/∂ξ. With several the tick makes NU × NI products over the stores: the push
     * ∂u/∂ξ·h·e (command_move), (∂u/∂ξ)⁺ of what the inputs keep, and N·h·e, which is no code on a
     * `constexpr` design's Law or ::Tunable whose ∂u/∂ξ has full column rank (N on the design's
     * structure, all of it 0) and NI × NI multiply-adds on ::Dense. predict() then moves the
     * command asked with ξ (move_asked), one more NU × NI product; step() leaves it out.
     *
     * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: conditional integration
     * @see "Conditioning technique, a general anti-windup and bumpless transfer method" (Hanus,
     *      Kinnaert & Henrotte, 1987): the controller state moved so it asks for the input applied
     * @see "Conditioning technique for multiinput multioutput processes with input saturation"
     *      (Walgama & Sternby, 1993): the conditioning in several inputs, each one's realizable
     *      input, and the windup one saturation leaves on the others
     */
    constexpr void integrate_within_clamp(const ColVec<NI, T>& e, T h) {
        if constexpr (!kClipPerInput) {
            const T step = h * e(0);
            const T up = damp::max(step, T{0}); // the step's ends are 0 and step: up the upper, step − up the lower, exactly
            integral.xi(0) += damp::max(step - up, damp::min(up, step + excess_in_xi()(0)));
        } else if constexpr (!Store::pairing_held) {
            if constexpr (Store::kPaired) {
                hold_paired(ColVec<NI, T>(h * e));
            } else {
                clip_per_input(ColVec<NI, T>(h * e));
            }
        } else if (paired_) {
            hold_paired(ColVec<NI, T>(h * e));
        } else {
            clip_per_input(ColVec<NI, T>(h * e));
        }
        integral.xi = clamp_integral(integral.xi); // held or not: a limit narrowed at run time pulls ξ in
    }

    /**
     * @brief Conditional integration per input, through (∂u/∂ξ)⁺ and N: the integrators move by
     *        what the inputs keep of the push of @p step (integrate_within_clamp)
     */
    constexpr void clip_per_input(const ColVec<NI, T>& step)
        requires(kClipPerInput)
    {
        const ColVec<NU, T> push = command_move(step);
        ColVec<NU, T>       kept{};
        for (size_t j = 0; j < NU; ++j) {
            const T back = -push(j);
            const T up = damp::max(back, T{0});                                                               // the cut's ends are 0 and −pⱼ: up the upper, back − up the lower, exactly
            kept(j) = push(j) + damp::max(back - up, damp::min(up, applied_.applied(j) - integral.asked(j))); // pⱼ + cⱼ: 0 exactly where the input is held whole
        }
        ColVec<NI, T> dxi(integral.unwind * kept);
        if constexpr (detail::store_holds_any<UnseenStore>()) { // none on a `constexpr` design's Law of full column rank
            dxi += ColVec<NI, T>(integral.unseen * step);
        }
        integral.xi += dxi;
    }

    /**
     * @brief Conditional integration on integrators paired with inputs: integrator i takes its
     *        @p step hᵢ·eᵢ, less its input's excess over (∂u/∂ξ)ⱼᵢ, kept between 0 and the step
     *        (IntegralAction::paired_inputs)
     *
     * Each integrator is the one-input, one-integrator rule on its own input, the PID's hold
     * (detail::hold_against_clamp): held whole while its input's excess covers the push of its
     * step, the whole step on a free input, and never against its error. A free channel's
     * integrator then takes its whole step whatever the other inputs' clamps, so with another
     * input held for good it settles where its own error is 0. Another integrator's step can move
     * a held input further past its limit: its integrator holds, and does not take that back.
     */
    constexpr void hold_paired(const ColVec<NI, T>& step)
        requires(kClipPerInput)
    {
        const ColVec<NI, T> cut = excess_paired();
        for (size_t i = 0; i < NI; ++i) {
            const T up = damp::max(step(i), T{0}); // the step's ends are 0 and step: up the upper, step − up the lower, exactly
            integral.xi(i) += damp::max(step(i) - up, damp::min(up, step(i) + cut(i)));
        }
    }
};

} // namespace detail
} // namespace damp
