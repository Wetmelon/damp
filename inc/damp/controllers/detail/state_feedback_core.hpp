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
#include "damp/controllers/detail/lq_demand.hpp"
#include "damp/controllers/detail/lq_integrators.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/update_status.hpp"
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
    absolute,    ///< x* and u* in x's and u's own units: a trajectory's on a measured state
    about_point, ///< x* and u* about the operating point: u_op adds to u*, and a measured state's x_op comes off first
};

/** @brief The fade of an LQ law designed with a Handover (HandoverFade): its mismatch a column of the inputs, its factor in @p Store's slot. */
template<size_t NU, typename T, typename Store>
using LqHandoverFade = HandoverFade<ColVec<NU, T>, T, typename Store::template FadeDecay<T>>;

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
    static constexpr bool    integral_limited = true;        ///< The range of the integrators' share of u is held, unbounded by default
    static constexpr bool    disturbance_limited = true;     ///< The box on d̂ is held, unbounded by default
    static constexpr bool    feedforward = true;             ///< The reference's feedforward beside the integrators is held, at a reference weight of 0 too: set_gains(res) may install another

    using TargetOwn = Matrix<0, 0>;   ///< None: the target is not folded
    using TargetGain = Matrix<0, 0>;  ///< None: the target is not folded
    using TargetOuter = Matrix<0, 0>; ///< None: the target is not folded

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
    using TargetR = Matrix<R, C, T>; ///< The target per unit y_ref

    template<size_t N, typename T>
    using TargetOffset = ColVec<N, T>; ///< The target's offset about an operating point

    template<size_t N, typename T>
    using Demand = detail::DemandTerms<N, T>; ///< The limit on the reference of a state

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

    template<typename T>
    using Period = HeldValue<T>; ///< The law's period, on a law no part of which holds it

    template<typename T>
    using IntegratorStep = HeldValue<T>; ///< The integrators' per-sample gain, the design's Ts

    template<typename T>
    using TrackingTime = HeldValue<T>; ///< The integrators' back-calculation tracking time

    template<typename T>
    using TrackingShare = HeldValue<T>; ///< The share of a clamp's excess back-calculation takes per tick

    template<typename T>
    using FadeDecay = HeldValue<T>; ///< The handover fade's factor per tick

    using Pairing = HeldValue<bool>; ///< Whether the integrators are paired with inputs, as a redesign's set_gains(res) sets it

    template<size_t N, typename T>
    using ActuatorBox = HeldValue<Bounds<N, T>>; ///< The box on u, which set_limits moves

    template<size_t N, typename T>
    using IntegralBox = HeldValue<Bounds<N, T>>; ///< The range of the integrators' share of u

    template<size_t N, typename T>
    using DisturbanceBox = HeldValue<Bounds<N, T>>; ///< The box on d̂

    template<size_t N, typename T>
    using RateBox = HeldValue<MoveLimit<N, T>>; ///< The move limit: its rate per second, and its move at the period
};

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
 * | a measured disturbance d: the target under it, and the filter's known input after u | NM | 0 |
 * | limits on the command and on the integrators' share of it | `set_limits`: ActuatorLimits, IntegralLimits | unbounded |
 * | a limit on the command's rate, per second (ActuatorRateLimits) | NDU, then `set_limits`: ActuatorRateLimits | 0: none |
 * | back-calculation for the integrators against a clamp | @ref tracking_time (the design's; a redesign's through set_gains) | 0: conditional integration |
 * | a limit on the disturbance estimate d̂ (ND > 0) | `set_limits`: DisturbanceLimits | unbounded |
 * | a limit on the reference of one state, which the outer terms ask for (StateLimits) | `set_limits`: StateLimits | off |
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
 * plant and point), and the law runs on its move from the point with y_ref − y_op, under d̂ with a
 * disturbance model, which d̂ has no point to add to. Integrators on the measured state take the reference's
 * value at the point off y_ref (point_reference) and integrate y_ref − y with y the model's output there;
 * through a filter they read the reading itself, y_ref − y, which needs no offset. In a form with y_ref,
 * x_ref and u_ref add to the target's steady state (to the point on a law with no
 * target): a difference, in x's and u's units, with no point in it. In a form without y_ref they are
 * the planned trajectory itself, absolute (the trajectory forms, LqRef::trajectory), and without them the law
 * regulates to the point. The limits are absolute too: those on u and the integrators'
 * anti-windup are the absolute command's, unchanged, and a StateLimits' ends are values of x_s,
 * which the law holds less x_op on that state, formed where the limit or the point is set
 * (detail::demand_box_about); IntegralLimits are on the integrators' share, beside u_op; d̂ is a difference and has no point. A `constexpr` design's Law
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
 * u's units) with fewer, then their share held in its IntegralLimits, which leaves the command short
 * of u by what that took. They compare the applied u with u itself at the next predict, so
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
 * states of its model, shifted by its own predict. With an x_ref on the plant's states the reference
 * of a delay state is u*, the input that holds the point; an x_ref on the law's whole model gives
 * each delay state its own, the inputs a moving trajectory sent.
 *
 * The law:
 * - about a reference point (x*, u*): u = u* − K·[x̂ − x*; xi]; x* = 0, u* = 0 is the regulator
 *   (the operating point about one);
 * - with a target and no disturbance model (TrackedOutputs): the target's steady state for y_ref,
 *   x_t = Nₓ·y_ref and u_t = Nᵤ·y_ref, adds to (x*, u*);
 * - with a disturbance model (ND > 0): the target is the steady state that holds the controlled
 *   outputs at y_ref under d̂, taken about (x*, u*), and u = u_t − K·(x̂ − x_t) on the filter's
 *   estimate as it stores it, d̂ read in place: the filter holds no anchor, so no tick moves one, and
 *   a `constexpr` design's Law folds the target into one gain on [d̂; y_ref] as without d̂. Where d̂
 *   enters before an input's delay, each delay state's reference is the target's own, not u_t;
 * - with integral action, on the tracked outputs its design lists (NI ≤ NR, the others in
 *   feedforward alone or under a disturbance model): the target's steady state for y_ref, the
 *   integrated entries scaled by the design's reference weight
 *   (SetpointWeights::b, folded into the target's map), adds to (x*, u*) in
 *   feedforward, outside the loop, and xi integrates y_ref − Ci·y, xi += Ts·(y_ref − Ci·y) per tick (xi ≈ ∫e dt),
 *   y = C·x + D·u the output over the period, u the input applied over it (the design's model):
 *   control holds the part it knows, y_ref − Ci·C·x (from the measured state, or from the
 *   measurement less the feedthrough D·u of the input it was taken under), and @ref predict
 *   subtracts Ci·D·u for the input applied, then advances xi by the part of its step that the
 *   applied input leaves it where the actuator clamped (conditional integration, decided per
 *   input: none of the step's push on an input past its limit by more than that push, so the
 *   command rests on the limit, and all of it on an input no clamp cut), or
 *   with a @ref tracking_time advances it and pulls it toward the value that asks for the input
 *   applied (back-calculation), and holds the integrators' share of the command, −K_ξ·ξ, in the IntegralLimits;
 * - with a measured disturbance (NM > 0): the target is the steady state under it too, x_t and
 *   u_t moving with d (under [d̂; d] with a disturbance model, which then estimates only what d
 *   does not account for); a regulator takes the steady state under d that holds every output at 0. The control and step that take d record it, and a filter's next
 *   @ref predict holds it over the period with the input, as the plant does;
 * - within limits: @ref control returns the command clamped into
 *   the ActuatorLimits, and that is the input the next @ref predict takes as applied unless @ref back_calculate
 *   recorded another. With a move limit (NDU > 0) the command is first clamped into
 *   u_prev + actuator_rate·Ts, actuator_rate in u's units per second (move_bound, formed where the
 *   limit or Ts is set, not on each tick: MoveLimit), u_prev the law's
 *   share of the input applied last tick (back_calculate's, else the last command; 0 after
 *   construction and @ref reset, u_op about a point, as an MPC's held input), and where the two boxes do not meet the
 *   actuator box wins. The integrators compare the applied input with
 *   the command before either clamp, so they hold against the law's own limits as against a clamp
 *   downstream, and a filter and the delay states move on the clamped command. `set_limits(opts...)`
 *   moves the limits at run time, for a rail that moves, and refuses one that is not a box; a getter per
 *   kind reads them. A StateLimits clamps the reference of one state, x*_s and what the outer terms ask, and the integrators
 *   hold against it the same way. With a disturbance model,
 *   @ref update clamps d̂ into the DisturbanceLimits, so a load past them (a wall the plant is held
 *   against) does not wind d̂, and with it the target, up the way an integrator would.
 *
 * A failed or continuous design leaves the law invalid at run time: valid() is false and control
 * returns 0, as every law does (when constant-evaluated it does not compile). So does default
 * construction, which gives a law with no design: it runs once a design is assigned, or a
 * set_gains installs one (set_gains(K) where K is all the law runs on, an LQR's).
 *
 * The law does not test its arguments: a NaN or ±Inf in one reaches its memory, as in any filter's
 * recursion (docs/guide.md, "Tick"). A reading is the exception on a law with a filter, which tests its own:
 * one it refuses costs that reading alone. Time goes on: the filter predicts, the delay states move, and the
 * law commands from the prediction. The integrators, which would read it, hold for that tick
 * (LqIntegrators::integrate).
 *
 * @ref reset clears the integrators and the input memory and returns a filter's estimate
 * to its start (the design's InitialEstimate, else 0 or the operating point); a filter restarts
 * elsewhere with estimator.reset(x0, d0) (absolute, as state_estimate() reports it), or the whole
 * law with `law = decltype(law){}`.
 *
 * @see "Optimal Control" (Anderson & Moore, 1990), §4.1 and §8
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation anti-windup
 *
 * @tparam S   The sizes and parts (LQShape): states, inputs, integrators, outputs (with no estimator, the
 *             outputs the integrators read through C), held outputs, input delay states, the
 *             filter's disturbance states (Est's), measured disturbances (a filter takes them after
 *             u), move limits, the operating point's outputs, and a Handover's fade
 * @tparam Est Estimator: FixedGainObserver (design::observer's fixed gain: Kalman, placed or given), or NoEstimator for a measured state
 * @tparam T   Scalar
 * @tparam Store Where the matrices live: HeldGains (dense members), or a `constexpr` design's: its
 *               nonzeros as members (Law<kRes, T>::Tunable) or as constants of the type (Law<kRes, T>),
 *               detail::LqStore, each product masked by the design's zeros (detail::sparse_mul)
 */
template<LQShape S, typename Est, typename T, typename Store = HeldGains>
struct StateFeedbackCore {
    // the shape's sizes, by the names the body reads
    static constexpr size_t NX = S.nx;       ///< Plant states
    static constexpr size_t NU = S.nu;       ///< Inputs
    static constexpr size_t NI = S.ni;       ///< Integrators (0: none)
    static constexpr size_t NY = S.ny;       ///< Measured outputs (with no estimator, the outputs the integrators read through C)
    static constexpr size_t NZ = S.nz;       ///< Controlled outputs of the steady-state target (0: none)
    static constexpr size_t NID = S.nid;     ///< Input delay states the law holds, NID·NU states after the plant's (0: none)
    static constexpr size_t NM = S.nm;       ///< Measured-disturbance inputs (0: none): a filter takes them after u
    static constexpr size_t NDU = S.ndu;     ///< Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
    static constexpr size_t NYP = S.nyp;     ///< The operating point's outputs, the plant's NY, for a design about one (0: none)
    static constexpr Holds  Parts = S.parts; ///< What the law holds beyond its gains: Holds::handover, the fade of the mismatch after a track

    // the sizes
    using Traits = detail::estimator_traits<Est>;
    static constexpr bool   kEstimated = Traits::present;                                                                                                  ///< A filter estimates the state
    static constexpr bool   kGated = kEstimated && requires(Est& e, const ColVec<NY, T>& y, const design::InnovationGate<T>& gate) { e.update(y, gate); }; ///< The design took an InnovationGate
    static constexpr size_t NXL = S.nxl();                                                                                                                 ///< The law's model: the plant, then its input delay states
    static constexpr size_t ND = Traits::ND;                                                                                                               ///< Disturbance states of the estimator
    static constexpr size_t NXE = kEstimated ? Traits::NXE : NXL;                                                                                          ///< The filter's model before d: the law's, then the delay states of late readings (the law's without a filter)
    static constexpr size_t NIn = kEstimated ? NY : NX;                                                                                                    ///< What update takes: y, or the plant state
    static constexpr size_t NR = S.nr();                                                                                                                   ///< The reference y_ref: the tracked outputs (0: none)

    /** @brief What the ticks take: the forms of detail::TickForms. */
    using TickShape = detail::TickShape<T, NU, NX, NXL, NM, NIn, part_if(NR > 0, TickParts::reference), ColVec<NR, T>>;

    static_assert(!has(Parts, Holds::point), "An LQ law's operating point is its NYP, the point's outputs: its Holds names a Handover alone, Holds::handover.");
    static_assert(!kEstimated || Traits::NXE >= NXL, "The estimator is on the law's model, the delay states of late readings after it.");
    static_assert(NI <= NR, "Each integrator is on a tracked output.");
    static_assert(NI == 0 || ND == 0 || NI < NR, "Integral action and a disturbance model each remove the offset of their own tracked outputs.");
    static_assert(ND == 0 || NZ > 0, "A disturbance model tracks through its steady-state target.");
    static_assert(!kEstimated || Traits::NUK == NU + NM, "The filter takes the inputs, then the measured disturbance: design::state_feedback's with a MeasuredDisturbance.");
    static_assert(NDU == 0 || NDU == NU, "A move limit bounds every input: an ActuatorRateLimits on the plant's NU.");
    static_assert(ND == S.nd, "The shape's nd is the filter's disturbance states.");

    // what the law runs
    /** @brief The target takes y_ref: beside integrators, unless a `constexpr` design fixes their reference weight at 0. */
    static constexpr bool kFeedforward = NI == 0 || NM > 0 || ND > 0 || Store::feedforward;

    static constexpr bool   kSelected = NI > 0 && NI < NR;                 ///< The integrators are on some of the tracked outputs: they read their entries of y_ref (integrated_)
    static constexpr bool   kHandover = has(Parts, Holds::handover);       ///< The command fades the mismatch after a track (design::Handover)
    static constexpr size_t NZT = kFeedforward ? NZ : 0;                   ///< The outputs the target holds at y_ref
    static constexpr bool   kTarget = (NZT > 0) || (NM > 0);               ///< A steady-state target: for y_ref, or under a measured d
    static constexpr bool   kFolded = Store::constant && kTarget;          ///< The target is folded into a gain on [d̂; d; y_ref] (TargetFold): constants of the type
    static constexpr bool   kRecord = (NI > 0) || kEstimated || (NID > 0); ///< The law keeps the applied input

    /** @brief The law keeps its last command beside the input applied: an ADRC, on the SISO contract (SISOLaw). */
    static constexpr bool kKeepsCommand = kRecord && S.family == LQFamily::adrc;

    /** @brief K is all the law runs on: no filter, integrators, target, move limit (its period is a design's T_s), or handover fade. */
    static constexpr bool kGainOnly = !kEstimated && (NI == 0) && !kTarget && (NDU == 0) && !kHandover;

    /** @brief The input applied, the feedforward where the move reads it, and the last command where the law keeps it apart. */
    using Record = damp::conditional_t<
        kRecord,
        detail::AppliedRecord<NU, T, part_if(NDU > 0, LqParts::applied_feedforward) | part_if(kKeepsCommand, LqParts::last_command)>,
        detail::NoAppliedRecord>;

    // the matrices' stores
    using KStore = Store::template K<NU, NXL + NI, T>;                  ///< The gain's store: dense, its nonzeros as members, or constants of the type
    using TargetDStore = Store::template TargetD<NXE + NU, ND + NM, T>; ///< The target's map of d̂ (then d)
    using TargetRStore = Store::template TargetR<NXE + NU, NZT, T>;     ///< The target's map of y_ref

    // the target
    /**
     * @brief The target's stores about a point where the law holds them as members: the offset, and
     *        y_ref at the point only where the target is under a filter's d̂ (ND > 0), which takes it
     *        off y_ref itself (SteadyStateTarget::reference_at); with a measured d alone nothing reads it.
     */
    struct HeldTargetPoint {
        using Offset = Store::template TargetOffset<NXE + NU, T>; ///< The offset

        using Reference = detail::maybe<(ND > 0), ColVec<NZT, T>, detail::LqSlot::target_reference>; ///< y_ref at the point
    };

    /** @brief The target's offset about an operating point: on a `constexpr` design's Law, the type that names its store and the store of y_ref at the point. */
    using TargetOffsetStore = damp::conditional_t<Store::constant, typename Store::template TargetOffset<NXE + NU, T>, HeldTargetPoint>;

    using TargetOwn = Store::TargetOwn;     ///< A folded target's entries that are y_ref or d itself (TargetFold)
    using TargetGain = Store::TargetGain;   ///< The rest of it, as a gain on [d; y_ref]
    using TargetOuter = Store::TargetOuter; ///< What of that gain a StateLimits' reference takes

    /** @brief The steady-state target, where the law has one. */
    using Target = detail::maybe<
        kTarget,
        detail::SteadyStateTarget<NXE, NU, ND + NM, NZT, T, TargetDStore, TargetRStore, part_if(NYP > 0, TargetParts::point), TargetOffsetStore>,
        detail::LqSlot::target>;

    // the integrators
    /** @brief The integral action (lq_integrators.hpp): its stores, its scalars' slots, and the tick that integrates. */
    using Integrators = detail::LqIntegrators<S, Est, T, Store>;

    using Integral = detail::maybe<(NI > 0), Integrators, detail::LqSlot::integral>; ///< The integral action, where the law has integrators

    /** @brief The store of the entries of y_ref the integrators read. */
    using Integrated = detail::maybe<kSelected, typename Store::template Entries<NI>, detail::LqSlot::law_integrated>;

    // the limits
    static constexpr bool kLimitsHeld = !Store::constant; ///< The limits are members, which set_limits moves; a `constexpr` design's Law's are constants of the type

    /** @brief The box on d̂, where the store bounds it: its slot, a member or a constant of the type. */
    using DisturbanceLim = detail::maybe<(ND > 0 && Store::disturbance_limited), typename Store::template DisturbanceBox<ND, T>, detail::LqSlot::disturbance_lim>;

    /** @brief The range of the integrators' share of u, where the store bounds it: its slot, a member or a constant of the type. */
    using IntegralLim = detail::maybe<(NI > 0 && Store::integral_limited), typename Store::template IntegralBox<NU, T>, detail::LqSlot::integral_lim>;

    /** @brief The box on u, where the store bounds it: its slot, a member or a constant of the type. */
    using ActuatorLim = detail::maybe<Store::actuator_limited, typename Store::template ActuatorBox<NU, T>, detail::LqSlot::actuator_limit>;

    static constexpr bool kPeriodSlot = !kEstimated && NI == 0; ///< The law holds its period itself: a filter's model has it, and so has the integrators' step

    /** @brief The law's period, where it holds one itself: its slot, a member or a constant of the type. */
    using Period = detail::maybe<kPeriodSlot, typename Store::template Period<T>, detail::LqSlot::law_period>;

    /** @brief The move limit, where the design has one: its slot, a member or a constant of the type. */
    using RateLim = detail::maybe<(NDU > 0), typename Store::template RateBox<NDU, T>, detail::LqSlot::actuator_rate>;

    /** @brief The base of a move limit where no record keeps the input applied. */
    using HeldCommand = detail::maybe<(NDU > 0 && !kRecord), ColVec<NU, T>, detail::LqSlot::held_command>;
    using MoveCut = detail::maybe<(NDU > 0), bool, detail::LqSlot::move_cut>;

    /** @brief The limit on a state's reference (lq_demand.hpp): as the store holds it, a member or constants of the type, and the clamp the command makes per input. */
    using Demand = detail::LqDemand<S, T, typename Store::template Demand<NX + NI, T>>;

    static constexpr bool kDemandTaken = S.family != LQFamily::adrc; ///< Its design takes a StateLimits: design::state_feedback, not design::adrc

    // what the law holds between ticks
    /** @brief The measured state from the last update, where no filter estimates it. */
    using HeldX = detail::maybe<!kEstimated, ColVec<NXL, T>, detail::LqSlot::held_x>;

    /** @brief The measured disturbance the last control took, for the filter's next predict. */
    using HeldMeasured = detail::maybe<(kEstimated && NM > 0), ColVec<NM, T>, detail::LqSlot::held_measured>;

    /** @brief The fade of the mismatch after a track, where the design took a Handover. */
    using Fade = detail::maybe<kHandover, LqHandoverFade<NU, T, Store>, detail::LqSlot::handover>;

    // the operating point
    static constexpr bool kPoint = NYP > 0;                    ///< The law runs about an operating point
    static constexpr bool kPointState = kPoint && !kEstimated; ///< It holds x_op itself: a measured state (a filter holds its own)

    /** @brief y_ref reads an offset at the point: a target's (its offset), or integrators on the measured state. */
    static constexpr bool kPointReference = kPoint && NR > 0 && (NZT > 0 || !kEstimated);

    /** @brief The integrators on the measured state take y_ref's value at the point off y_ref (point_reference). */
    static constexpr bool kPointIntegral = kPoint && NI > 0 && !kEstimated;

    /** @brief Beside integrators the target takes its own y_ref at the point off y_ref (with a disturbance model the target does, SteadyStateTarget::reference_at). */
    static constexpr bool kPointFeedforward = kPoint && NI > 0 && NZT > 0 && ND == 0;

    /**
     * @brief y_ref comes to the law less its value at the point: those integrators, or a target with
     *        no disturbance model (with one the target takes it off y_ref itself:
     *        SteadyStateTarget::reference).
     */
    static constexpr bool kPointShift = kPointIntegral || (kPointReference && NI == 0 && ND == 0);

    /** @brief The point's stores: x_op on a measured state, u_op, y_ref at the point, the feedforward's y_ref there, and y_ref's map of y. */
    using LawPointOf = LawPoint<
        detail::maybe<kPointState, typename Store::template PointX<NX, T>, detail::LqSlot::law_point_x>,
        typename Store::template PointU<NU, T>,
        detail::maybe<kPointShift, typename Store::template PointR<(NI > 0 ? NI : NR), T>, detail::LqSlot::law_point_r>,
        detail::maybe<kPointFeedforward, typename Store::template PointZ<NZT, T>, detail::LqSlot::law_point_z>,
        detail::maybe<kPointReference && !Store::constant, typename Store::template PointMap<NR, (kPoint ? NYP : 1), T>, detail::LqSlot::law_point_map>>;

    using Point = detail::maybe<kPoint, LawPointOf, detail::LqSlot::law_point>; ///< The operating point, where the design took one

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] KStore K{}; ///< Gain on [x; xi]: set it with set_gains, which forms what is derived from it (the integrators' unwind, a StateLimits' k_s and 1/k_s)

    [[no_unique_address]] Est      estimator{}; ///< The filter (none for a measured state)
    [[no_unique_address]] Target   target{};    ///< The steady-state target (NZ > 0, or NM > 0: under the measured d)
    [[no_unique_address]] Integral integral{};  ///< The integrators (NI > 0)

private:
    friend struct Access; // set_limits(opts...) and the laws that run this one, on its limits as it stores them

    [[no_unique_address]] ActuatorLim    u_lim_{};           ///< Limits on the command control returns (default unbounded): none where a `constexpr` design leaves them out
    [[no_unique_address]] Period         period_{};          ///< [s] The design's Ts, where no part holds it (0 on a law built from a gain alone)
    [[no_unique_address]] RateLim        rate_lim_{};        ///< Limits on the command's rate per second, and on its move at the period (NDU > 0; default unbounded)
    [[no_unique_address]] HeldCommand    last_{};            ///< The base of the next move where no record keeps it: the last command, or back_calculate's share (NDU > 0)
    [[no_unique_address]] IntegralLim    integral_lim_{};    ///< Limits on the integrators' share of the command, ∂u/∂ξ·ξ (NI > 0; default unbounded)
    [[no_unique_address]] DisturbanceLim disturbance_lim_{}; ///< Limits on the disturbance estimate d̂, in d's units (ND > 0; default unbounded)
    [[no_unique_address]] Demand         demand_{};          ///< The limit on a state's reference, what it takes of K, and its box about the point (default off)

    [[no_unique_address]] Record       applied_{};  ///< The input applied: the last command, or what back_calculate recorded
    [[no_unique_address]] HeldX        x_{};        ///< The measured state from the last update (no estimator)
    [[no_unique_address]] HeldMeasured measured_{}; ///< The measured disturbance the last control took, for the filter's next predict (NM > 0)
    [[no_unique_address]] Fade         handover_{}; ///< The mismatch the command fades after a track (Holds::handover)

    [[no_unique_address]] MoveCut                  move_cut_{};   ///< The move limit cut the last command, on an input: saturated(), as the base is overwritten with it (NDU > 0)
    [[no_unique_address]] Validity<Store::checked> valid_{false}; ///< False with no design (default-constructed) and from a refused one; true, in no storage, on a `constexpr` design's Law and ::Tunable
    [[no_unique_address]] Integrated               integrated_{}; ///< The entry of y_ref each integrator reads (kSelected)
    [[no_unique_address]] Point                    point_{};      ///< The operating point the law works about (NYP > 0): members, or constants of the type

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
     * limit that is not a box does not compile when constant-evaluated; at run time the first two,
     * and a filter whose matrices have an entry that is not finite, leave the law invalid.
     */
    template<LQShape RS, typename U, typename Observer>
    constexpr StateFeedbackCore(const design::StateFeedbackResult<RS, U, Observer>& result) { // NOLINT
        constexpr bool same = RS == S && damp::is_same_v<detail::held_estimator_t<Est>, detail::lq_estimator_t<Observer, T>>;
        constexpr bool refused = requires { Store::lq_kind_refused; }; // an alias's law of a design of another kind: its store said so (LQKindRefused)
        static_assert(same || refused,
                      "This law is not the design's, in its sizes or its kind: let it deduce, StateFeedback law{res} or its kind's name (LQG law{res}), "
                      "or Law<res, T> for a member.");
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
                estimator = Est(result.estimator);
                valid_ = valid_ && estimator.valid(); // a filter its design's matrices leave invalid (an entry not finite) leaves the law so too
            }
            if constexpr (NI > 0 && !Store::constant) {
                integral.take_timing(static_cast<T>(result.integral.step), static_cast<T>(result.tracking_time));
            }
            if constexpr (NI > 0 && Store::integral_limited && kLimitsHeld) {
                integral_lim_.set(damp::as<T>(result.limits.integral));
            }
            if constexpr (NDU > 0 && kLimitsHeld) {
                rate_lim_.set(MoveLimit<NDU, T>(damp::as<T>(result.limits.actuator_rate), static_cast<T>(result.Ts)));
            }
            if constexpr (Store::actuator_limited && kLimitsHeld) {
                u_lim_.set(damp::as<T>(result.limits.actuator));
            }
            if constexpr (ND > 0 && Store::disturbance_limited && kLimitsHeld) {
                disturbance_lim_.set(damp::as<T>(result.limits.disturbance));
            }
            demand_.take(result.limits.demand); // nothing where it is a constant of the type
            refresh_demand();
            start_memory(); // the input applied so far is the point's, as the deviation law's 0
            const bool boxes = result.limits.actuator.valid() && held_rate().valid() && result.limits.integral.valid()
                            && result.limits.disturbance.valid() && demand_.terms().template valid<NX>() && tracking_time_usable();
            if (!boxes && damp::is_constant_evaluated()) {
                detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a result whose limits or tracking time were edited by hand
            }
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Time update with the input the plant received over the last period (back_calculate's,
     *        else the last command): the integrators advance by what of their step a clamp
     *        leaves them (LqIntegrators::integrate), the estimator predicts, and the command
     *        asked moves with the integrators to the command at their new value
     *        (LqIntegrators::move_asked).
     */
    constexpr void predict() {
        if constexpr (NI > 0) {
            const ColVec<NI, T> from = integral.xi;
            time_update();
            integral.move_asked(K, from);
        } else {
            time_update();
        }
    }

    /**
     * @brief Measurement update: the filter's with the outputs @p m (the integrators read them at
     *        the next control), or, with no filter, the plant state @p m held for the next control
     *        (the input delay states after it are the law's own). A reading the filter refuses
     *        reaches neither it nor the integrators.
     */
    constexpr void update(const ColVec<NIn, T>& m) {
        if constexpr (kEstimated) {
            estimator.update(m);
            read(m);
        } else if constexpr (NID == 0) {
            x_ = m;
        } else {
            for (size_t i = 0; i < NX; ++i) {
                x_(i) = m(i);
            }
        }
    }

    /**
     * @brief update(@p m) behind the gate @p gate in place of the design's InnovationGate: a reading past it is
     *        rejected, and reaches neither the filter nor the integrators, as one it refuses
     */
    constexpr void update(const ColVec<NIn, T>& m, const design::InnovationGate<T>& gate)
        requires(kGated)
    {
        estimator.update(m, gate);
        read(m);
    }

    /**
     * @brief The law at the last update's measurement, about the reference point (@p x_ref, @p u_ref),
     *        clamped into its limits: integral action on @p y_ref (NI > 0), or the steady-state target for
     *        @p y_ref (NZ > 0, under d̂ when ND > 0).
     *
     * @p x_ref and @p u_ref add to what the law holds without them: the target's steady state, or
     * the operating point (0 without one). With @p Ref LqRef::trajectory (a law with no y_ref: StateFeedback's
     * control(x_ref, u_ref) and the forms after it) they are the planned trajectory itself, in
     * absolute units, and the point is not added: the same law without a point. A tick that got
     * neither passes columns of no entries (NXR = NUR = 0), here and in every form below.
     */
    template<LqRef Ref = LqRef::offset, size_t NXR, size_t NUR>
    constexpr ColVec<NU, T> control(const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref)
        requires(NM == 0)
    {
        return control_at<Ref>(law_x(), y_ref, x_ref, u_ref);
    }

    /**
     * @brief control(@p y_ref, @p x_ref, @p u_ref) under the measured disturbance @p d (NM > 0): the target
     *        for @p y_ref (none on a regulator; an LQI's integrators keep y_ref) under d, and under d̂ too
     *        with a disturbance model, about (x*, u*). @p d is held for a filter's next predict.
     */
    template<LqRef Ref = LqRef::offset, size_t NXR, size_t NUR>
    constexpr ColVec<NU, T> control(const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<NM, T>& d)
        requires(NM > 0)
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
    template<LqRef Ref = LqRef::offset, size_t NXR, size_t NUR>
    constexpr ColVec<NU, T> step(const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<NIn, T>& m)
        requires(NM == 0)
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
    template<LqRef Ref = LqRef::offset, size_t NXR, size_t NUR>
    constexpr ColVec<NU, T> step(const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<NM, T>& d, const ColVec<NIn, T>& m)
        requires(NM > 0)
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
     * @brief Record the input the plant received, @p u_sat (after the actuator's clamp), and the
     *        feedforward @p u_ff added outside the law, for the next @ref predict.
     *
     * The integrators compare @p u_sat with u_cmd + @p u_ff, u_cmd the law's last command before its
     * own limits, so a feedforward is not taken for saturation (LqIntegrators::integrate): a report
     * within 4·eps of that sum, a rounding of its own (the feedforward added in another order or
     * through another stage), is taken as that sum, no clamp after the law. Call it once after a
     * command: the feedforward goes into what the integrators compare with, and that tolerance is
     * the only one, here, on a value the caller formed; the tick compares the stored operands as
     * they are.
     * The estimator moves on @p u_sat, and a move limit's next box is
     * about u_sat − u_ff, the law's share of it. A law that keeps no memory (no integrator,
     * estimator or move limit) ignores it. Without it the applied input is the command control
     * returned, clamped into its limits.
     */
    constexpr void back_calculate(const ColVec<NU, T>& u_sat, const ColVec<NU, T>& u_ff = ColVec<NU, T>{}) {
        if constexpr (NDU > 0 && !kKeepsCommand) { // last_command() reads the report from here: another input is no command that the move limit cut
            for (size_t j = 0; j < NU; ++j) {
                const T tol = T{4} * eps<T>() * (damp::abs(u_sat(j)) + damp::abs(u_ff(j)));
                move_cut_ = move_cut_ && damp::abs((u_sat(j) - u_ff(j)) - move_base(j)) <= tol;
            }
        }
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
     * @brief In place of step(@p y_ref, @p x_ref, @p u_ref, @p m) while another source drives the plant:
     *        predict(), update(@p m), then the memory that makes the next command start from @p u,
     *        the input applied now (the class comment).
     */
    template<LqRef Ref = LqRef::offset, size_t NXR, size_t NUR>
    constexpr void track(const ColVec<NU, T>& u, const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<NIn, T>& m)
        requires(NM == 0)
    {
        time_update(); // the command follow forms replaces the command asked: no move of it with ξ
        update(m);
        follow(u, [&] { return control<Ref>(y_ref, x_ref, u_ref); });
    }

    /** @brief track(@p u, @p y_ref, @p x_ref, @p u_ref, @p m) under the measured disturbance @p d, held for the filter's next predict. */
    template<LqRef Ref = LqRef::offset, size_t NXR, size_t NUR>
    constexpr void track(
        const ColVec<NU, T>& u, const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<NM, T>& d, const ColVec<NIn, T>& m
    )
        requires(NM > 0)
    {
        time_update(); // the command follow forms replaces the command asked: no move of it with ξ
        update(m);
        follow(u, [&] { return control<Ref>(y_ref, x_ref, u_ref, d); });
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief The limits on the command in force, the design's or the last ones set_limits took: absolute, and ∓max() at an end without one. */
    [[nodiscard]] constexpr design::ActuatorLimits<NU, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<NU, T>>(limits()); }

    /** @brief The limits on the command's rate in force, in u's units per second (a design with an ActuatorRateLimits): the design's, or the last ones set_limits took. */
    [[nodiscard]] constexpr design::ActuatorRateLimits<NDU, T> actuator_rate_limits() const
        requires(NDU > 0)
    {
        return detail::limit_option<design::ActuatorRateLimits<NDU, T>>(limits());
    }

    /** @brief The limits in force on the integrators' share of the command, −K_ξ·ξ, an entry per input in u's units: the design's, or the last ones set_limits took. About an operating point they are without u_op. */
    [[nodiscard]] constexpr design::IntegralLimits<NU, T> integral_limits() const
        requires(NI > 0)
    {
        return detail::limit_option<design::IntegralLimits<NU, T>>(limits());
    }

    /** @brief The limits on the disturbance estimate d̂ in force, in d's units: the design's, or the last ones set_limits took. */
    [[nodiscard]] constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const
        requires(ND > 0)
    {
        return detail::limit_option<design::DisturbanceLimits<ND, T>>(limits());
    }

    /**
     * @brief The limit in force on the reference of one state: the design's, or the last one set_limits took, absolute about an operating point
     *
     * Its `.outer` has a place for each term of the gain, the plant's states then the integrators: the
     * list, then `size_t(-1)` in the places left over, which set_limits skips. A limit that is off has
     * `size_t(-1)` for its state, and ∓max() at its ends.
     */
    [[nodiscard]] constexpr auto state_limits() const
        requires(kDemandTaken)
    {
        return demand_.terms().option();
    }

    /**
     * @brief Changes the limits given, from the next tick on, and keeps the others.
     *
     * It takes the options of the design call, one or more, in any order: ActuatorLimits,
     * ActuatorRateLimits, IntegralLimits, DisturbanceLimits, and StateLimits, whose state and outer terms may
     * be others than the design's. The next control clamps into the new limits on the command,
     * on its rate, and on the state's reference, the next predict the integrators' share, and the next update d̂.
     * An end left out is unbounded, and a StateLimits without outer terms and ends, `design::StateLimits{.states = {2}}`, turns that limit off. To
     * move one end, change it on what the getter returns: `auto lim = law.actuator_limits(); lim.upper[0] = 0.8F;`.
     *
     * Refused as a whole (false, nothing changed) when an end is NaN or ±Inf, a lower end is above its
     * upper one, or the StateLimits is not one this law can hold (a state that is not the plant's or that is
     * among its own outer terms, no outer term, one past the gain's or listed twice, or a softness). A limit that the design of a
     * `Law<kRes, T>::Tunable` left out does not compile, nor does one of a term the law does not have, or an
     * ActuatorRateLimits on a law whose design took none. `Law<kRes, T>::Dense` takes every other. A
     * `constexpr` design's Law, whose limits are constants of the type, has no set_limits.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kLimitsHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<lq_limit_kinds>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /**
     * @brief The command of the last control or step, or the input the last track handed over from; a number on a law with one input
     *
     * A law keeps one record, of the input applied, which the next predict takes: its command, until a
     * back_calculate reports another, which is then what this reads. An ADRC, on the SISO contract, keeps
     * the command apart. A law whose only memory is its move limit's base keeps the input less its
     * feedforward, and an LQR without one keeps nothing.
     */
    [[nodiscard]] constexpr decltype(auto) last_command() const
        requires(kRecord || NDU > 0)
    {
        if constexpr (kKeepsCommand) {
            return detail::held_command(applied_.command);
        } else if constexpr (kRecord) {
            return detail::held_command(applied_.applied);
        } else {
            return detail::held_command(last_);
        }
    }

    /**
     * @brief Whether the last command is at a limit of the law's, on one of its inputs: at an end of its
     *        ActuatorLimits, or cut by its ActuatorRateLimits
     *
     * It is about what last_command() reads: after a back_calculate the input reported, and after a track the one
     * tracked. An LQR that keeps no command has none.
     */
    [[nodiscard]] constexpr bool saturated() const
        requires(kRecord || NDU > 0)
    {
        bool at = Store::actuator_limited && at_an_end(held_actuator(), ColVec<NU, T>(last_command()));
        if constexpr (NDU > 0) {
            at = at || move_cut_;
        }
        return at;
    }

    /**
     * @brief The integrators' share of the command, −K_ξ·ξ, an entry per input in u's units, a number on a law with
     *        one input: what the IntegralLimits bound, without u_op, as a PID's i_term()
     */
    [[nodiscard]] constexpr detail::reported_t<NU, T> i_term() const
        requires(NI > 0)
    {
        const ColVec<NU, T> w = integral.share(K);
        if constexpr (NU == 1) {
            return w(0);
        } else {
            return w;
        }
    }

    /**
     * @brief What the filter did with the last reading: ok, refused where it was not finite, or rejected by an InnovationGate. The law
     *        then commands from the filter's prediction, and its integrators hold for that tick
     */
    constexpr UpdateStatus last_status() const
        requires kEstimated
    {
        return estimator.last_status();
    }

    /** @brief The estimated plant state x̂ (absolute). */
    constexpr ColVec<NX, T> state_estimate() const
        requires kEstimated
    {
        return plant_estimate();
    }

    /** @brief The estimated disturbance d̂, a number where there is one. */
    [[nodiscard]] constexpr detail::reported_t<ND, T> disturbance_estimate() const
        requires(ND > 0)
    {
        return estimator.disturbance_estimate();
    }

    /** @brief Clear the integrators and the input memory, to u_op about a point, and return an estimate to its start. */
    constexpr void reset() {
        if constexpr (kRecord) {
            start_record();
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
        if constexpr (NID > 0 && !kEstimated) {
            x_ = point_state_start(); // the plant at the point and the delay states at its u: the deviation law's 0
        }
        if constexpr (kEstimated && NM > 0) {
            measured_ = ColVec<NM, T>{};
        }
        if constexpr (NDU > 0 && !kRecord) {
            last_ = point_input(); // the next move from 0, as an MPC's (the point's u about one)
        }
        if constexpr (NDU > 0) {
            move_cut_ = false;
        }
        if constexpr (kHandover) {
            handover_.clear(); // the factor is the design's
        }
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief [s] The period the law ticks at, its design's Ts: 0 with no design, and on a law built from a gain alone. */
    [[nodiscard]] constexpr T sample_time() const {
        if constexpr (kEstimated) {
            return estimator.sample_time();
        } else if constexpr (NI > 0) {
            return integral.step.value();
        } else {
            return period_.value();
        }
    }

    /**
     * @brief False when default-constructed, until a design is assigned or a set_gains installs one,
     *        and when built from a design it refuses (failed, or continuous): control returns 0
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief The gain in force, K on [x; xi], dense: the design's, or the last set_gains. */
    constexpr Matrix<NU, NXL + NI, T> gains() const { return detail::dense_of(K); }

    /**
     * @brief [s] The integrators' back-calculation tracking time in force (NI > 0): the design's
     *        AntiWindup::tracking_time, or the last redesign's set_gains(res). 0: conditional
     *        integration; up to Ts: the whole excess each tick.
     */
    [[nodiscard]] constexpr T tracking_time() const
        requires(NI > 0)
    {
        return integral.tracking_time();
    }

    /**
     * @brief Retune the gain: K ← @p K_new on [x; xi], the rest of the design kept
     *
     * For new weights on the same plant: the integrated outputs, the target's maps and the filter
     * are the plant's and the noise's, not K's, and stay. What is derived from K is recomputed:
     * with integrators, the maps their anti-windup moves them through, (∂u/∂ξ)⁺, the pseudo-inverse
     * of −K on them, N = I − (∂u/∂ξ)⁺·∂u/∂ξ, the directions no input sees (detail::integrator_maps),
     * and with integrators paired with inputs their map on the same pairing. The integrators, the filter's estimate, the limits and the
     * tracking time stay, so a new K moves the next command by the change in K at the state it meets.
     * One share is K's: on integrators on some of the tracked outputs with a reference weight other
     * than 1, the target leaves them what the designed gain's supply (design::SetpointWeights), and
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
     * an ∂u/∂ξ that has lost the full column rank the design's had, whose N, all 0 in the design,
     * would need a nonzero. That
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
            if (!integral.take_gain(K_new)) { // the integrators' maps, all or none
                return false;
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
     * integrators' tracking time (AntiWindup::tracking_time), the target's maps, the handover's
     * fade factor, and the filter's model and gain (FixedGainObserver::set_gains). The limits
     * (set_limits) and the law's memory (the integrators, the filter's estimate, the
     * input record) stay. A law that was not valid() has neither: it starts as one built from
     * @p result, with its limits (redesign_on, every law's rule).
     *
     * Refused (false, nothing changed) for a failed or continuous result, one for another
     * sample_time() than a running law's, a matrix with an entry
     * that is not finite, a tracking time that is negative or not finite, and on a `constexpr`
     * design's Law<kRes, T> a matrix with a nonzero where the Law's design has an exact 0. A law
     * running on a gain alone has no period, and takes that of the first design it is given.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U, typename Observer>
        requires(!Store::constant && damp::is_same_v<detail::held_estimator_t<Est>, detail::lq_estimator_t<Observer, T>>)
    [[nodiscard]] constexpr bool set_gains(const design::StateFeedbackResult<S, U, Observer>& result) {
        if (!result.success || !damp::finite_positive(result.Ts) || !admits(result)) {
            return false;
        }
        const bool             on_gain_alone = valid_ && sample_time() == T{0};
        const detail::Redesign redesign = on_gain_alone ? detail::Redesign::retunes : detail::redesign_on(*this, result);
        if (redesign != detail::Redesign::retunes) {
            return redesign == detail::Redesign::started;
        }
        if constexpr (kEstimated) {
            if (!estimator.set_gains(result.estimator)) {
                return false; // all or none: nothing of the law's is installed yet
            }
        }
        install(result);
        return true;
    }

    // ---- operating point ----------------------------------------------------------------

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
     * For a law whose point is found at start-up (trimmed and linearized there) or a point that moves
     * while the gain holds: the law takes x, y and y_ref in absolute units and returns u, about the new
     * point. @p op is the plant's point, as every runtime's set_operating_point takes it. A field
     * left out is 0 (x and u); a law that reads the point's y (one with a filter, a
     * target, or integrators on the measured state) does not compile without it. A filter's
     * estimate stays where it is, and a target's offset moves with the point, so its steady state
     * is the one about the new point (target_offset). The limits stay absolute: a StateLimits'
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
        static_assert(
            (GX == 0 || GX == NX) && (GU == 0 || GU == NU) && (GY == 0 || GY == NYP),
            "The point is the plant's: .x one entry per state, .u one per input, .y one per output."
        );
        static_assert(
            GY == NYP || !(kEstimated || kPointReference),
            "This law reads the point's y (its filter's readings, or y_ref in y's units): give .y, as linearize's point holds it."
        );
        design::OperatingPoint<NX, NU, NYP, T> p{};
        if constexpr (GX > 0) {
            p.x = damp::as<T>(op.x);
        }
        if constexpr (GU > 0) {
            p.u = damp::as<T>(op.u);
        }
        if constexpr (GY > 0) {
            p.y = damp::as<T>(op.y);
        }
        if (!detail::point_finite(p)) {
            return false;
        }
        if constexpr (kEstimated) {
            if (!estimator.set_operating_point(p)) { // the plant's point: the filter places it on its own model
                return false;
            }
        }
        take_point(p, point_map());
        if constexpr (kTarget) {
            move_target(p);
        }
        return true;
    }

private:
    // ---- installing a design ------------------------------------------------------------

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

    /** @brief Whether every matrix of @p result has a place in the law's stores: finite, and on a masked store zero off its mask. */
    template<typename R>
    [[nodiscard]] static constexpr bool admits(const R& result) {
        bool ok = detail::store_admits<KStore>(damp::as<T>(result.K));
        if constexpr (NI > 0) {
            ok = ok && Integrators::admits(result.integral, result.tracking_time);
        }
        if constexpr (kSelected) {
            ok = ok && Integrated::fits(result.integrated_entries, NR);
        }
        if constexpr (kTarget) {
            ok = ok && detail::store_admits<TargetDStore>(damp::as<T>(result.target.target_d))
              && detail::store_admits<TargetRStore>(damp::as<T>(result.target.target_y_ref));
        } else if constexpr (NZ > NZT) {
            // a Law whose design has no feedforward takes none
            ok = ok && detail::store_admits<typename Store::template TargetR<NXE + NU, NZ, T>>(damp::as<T>(result.target.target_y_ref));
        }
        if constexpr (kHandover) {
            ok = ok && damp::finite_positive(result.fade_time);
        }
        return ok && admits_point(result);
    }

    /** @brief @p result's matrices into the law's stores, which admits() has checked they fit. */
    template<typename R>
    constexpr void install(const R& result)
        requires(!Store::constant)
    {
        K = KStore(damp::as<T>(result.K));
        if constexpr (NI > 0) {
            integral.take(result.integral, result.tracking_time);
        }
        if constexpr (kSelected) {
            integrated_.take(result.integrated_entries);
        }
        refresh_demand(); // K moved
        if constexpr (kTarget) {
            target = Target(result.target);
        }
        if constexpr (kHandover) {
            handover_.decay.set(static_cast<T>(detail::fade_decay(result.Ts, result.fade_time))); // admits(): fade_time > 0
        }
        if constexpr (kPeriodSlot) {
            if constexpr (!Period::constant) {
                period_.set(static_cast<T>(result.Ts));
            }
        }
        install_point(result); // after Ci: a measured state's y_ref reads it
    }

    // ---- the tick: the law --------------------------------------------------------------

    /** @brief What the law keeps of the reading @p m after its filter's update: the integrators' y where the filter took it, and d̂ in its limits. */
    constexpr void read(const ColVec<NIn, T>& m)
        requires kEstimated
    {
        if constexpr (NI > 0) {
            if (estimator.last_status() == UpdateStatus::ok) {
                integral.y = m;
            }
        } else {
            static_cast<void>(m);
        }
        if constexpr (ND > 0 && Store::disturbance_limited) {
            detail::Access::limit_disturbance(estimator, held_disturbance());
        }
    }

    /**
     * @brief predict() but the command asked's move: the integrators (LqIntegrators::integrate),
     *        the estimator and the delay states. What step() and track() predict with: the command
     *        their control forms next replaces the command asked, so moving it with ξ would be work
     *        for nothing.
     */
    constexpr void time_update() {
        if constexpr (NI > 0) {
            if constexpr (kEstimated) {
                integral.integrate(K, applied_.applied, held_integral(), estimator.last_status() == UpdateStatus::ok);
            } else {
                integral.integrate(K, applied_.applied, held_integral());
            }
        }
        if constexpr (kEstimated && NM > 0) {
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

    constexpr ColVec<NX, T> plant_estimate() const
        requires kEstimated
    {
        return detail::leading<NX>(estimator.state_estimate());
    }

    /**
     * @brief The law's state where it is kept, not copied: the measured state with the law's delay
     *        states (absolute), or the state the filter stores (at_command(): a deviation from the
     *        operating point about one, d̂ after its model's states), whose first NXL entries are the
     *        law's model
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
    template<LqRef Ref, size_t NXR, size_t NUR, typename X>
    constexpr ColVec<NU, T> control_at(const X& x, const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref)
        requires(NM == 0)
    {
        static_assert(Ref == LqRef::offset || NR == 0, "A planned trajectory in absolute units is a law's without y_ref: with y_ref, x_ref and u_ref add to the target.");
        if (!valid_) {
            return ColVec<NU, T>{}; // a refused design: no command
        }
        return record(law_about<Ref>(x, y_ref, x_ref, u_ref, ColVec<0, T>{}), integral_error(x, y_ref));
    }

    /**
     * @brief control's law under the measured disturbance @p d at the state @p x, as control_at's: the
     *        target's move from the point with y_ref and d (SteadyStateTarget::shift); with
     *        @p Ref LqRef::trajectory (no y_ref) its move under d added to the planned trajectory, absolute.
     */
    template<LqRef Ref, size_t NXR, size_t NUR, typename X>
    constexpr ColVec<NU, T> control_at(const X& x, const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<NM, T>& d)
        requires(NM > 0)
    {
        static_assert(Ref == LqRef::offset || NR == 0, "A planned trajectory in absolute units is a law's without y_ref: with y_ref, x_ref and u_ref add to the target.");
        if (!valid_) {
            return ColVec<NU, T>{}; // a refused design: no command
        }
        return record(law_about<Ref>(x, y_ref, x_ref, u_ref, d), integral_error(x, y_ref));
    }

    /** @brief What the law forms of a tick's arguments, before record() writes any memory. */
    struct Formed {
        ColVec<NU, T> asked{}; ///< The command before any clamp
        ColVec<NU, T> u{};     ///< The command with the state's reference clamped, before the law's other limits
    };

    /** @brief No folded target: the law is about (x*, u*) alone. */
    struct NoFoldedTarget {};

    /** @brief The delay states' references are the target's own: a disturbance model's d̂ that enters before the delay moves them apart from u_t. */
    static constexpr bool kDelayTarget = ND > 0 && NID > 0 && !kFolded;

    /**
     * @brief What a folded target adds to the command at [d̂; d; y_ref] (TargetFold)
     * @tparam NXR The entries of the tick's own x_ref, which x* holds beside the target's own (0: none given)
     */
    template<size_t NXR>
    struct FoldedTarget {
        static constexpr size_t kGiven = NXR; ///< The entries of the tick's own x_ref

        ColVec<NU, T>                  u{};     ///< N·[d̂; d; y_ref], added to u*
        ColVec<TargetOuter::rows(), T> outer{}; ///< k_s times what it adds to the limited state's reference (no entries where nothing)
    };

    /**
     * @brief What a target is per unit of, read in place: the filter's d̂ (in @p X, the law's state, after its
     *        model's NXE states), the measured disturbance d, then y_ref, about the operating point less its value there
     */
    template<typename X>
    struct TargetInput {
        const X*              x{};     ///< The law's state, whose entries after NXE are d̂ (none read without a disturbance model)
        const ColVec<NM, T>*  d{};     ///< d (no entries without one)
        const ColVec<NZT, T>* y_ref{}; ///< y_ref, the target's

        /** @brief Entry @p C of [d̂; d; y_ref]. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            if constexpr (C < ND) {
                return (*x)(NXE + C);
            } else if constexpr (C < ND + NM) {
                return (*d)(C - ND);
            } else {
                return (*y_ref)(C - ND - NM);
            }
        }
    };

    /** @brief A folded target's store @p m times [d̂; d; y_ref]. */
    template<typename M, typename X>
    static constexpr ColVec<M::rows(), T> target_rows(const M& m, const TargetInput<X>& w) {
        ColVec<M::rows(), T> out{};
        detail::store_rows_times<ND + NM + NZT>(out, m, w, damp::make_index_sequence<M::rows()>{});
        return out;
    }

    /** @brief What the target holds under: d̂, read in the law's state @p x after its model's NXE states, then the measured @p d. */
    template<typename X>
    [[nodiscard]] static constexpr decltype(auto) target_disturbance(const X& x, const ColVec<NM, T>& d) {
        if constexpr (ND > 0) {
            return detail::stacked(ColVec<ND, T>(mat::segment<ND>(x, NXE)), d);
        } else {
            static_cast<void>(x);
            return (d);
        }
    }

    /** @brief Whether a folded target holds an entry of x_t on the plant state @p C in x*, one of y_ref or d itself (TargetOwn). */
    template<size_t C>
    static constexpr bool kOwnEntry = []<size_t... J>(damp::index_sequence<J...>) { return (detail::store_holds<TargetOwn, C, J>() || ...); }(damp::make_index_sequence<TargetOwn::cols()>{});

    /** @brief A folded target's own entry at @p w on the plant state @p C, where it has one, added to x*, @p x_a. */
    template<size_t C, size_t NXR, typename X>
    static constexpr void add_own_entry(ColVec<NXR, T>& x_a, const TargetInput<X>& w) {
        if constexpr (kOwnEntry<C>) {
            x_a(C) += detail::store_row_times<C, detail::every_column<ND + NM + NZT>>(TargetOwn{}, w);
        } else {
            static_cast<void>(x_a);
            static_cast<void>(w);
        }
    }

    /** @brief A folded target's own entries at @p w added to x*, @p x_a, on the plant's states @p C: the rest of the target, the delay states' too, is in its command. */
    template<size_t NXR, typename X, size_t... C>
    static constexpr void add_own(ColVec<NXR, T>& x_a, const TargetInput<X>& w, damp::index_sequence<C...> /*states*/) {
        (add_own_entry<C>(x_a, w), ...);
    }

    /**
     * @brief The law about the target for @p y_ref, under the filter's d̂ and the measured @p d (none: no
     *        entries), (@p x_ref, @p u_ref) added to it where the tick got them: with no entries
     *        (NXR = 0) there is no zero to build and add
     *
     * The target's move from the point, (x_t, u_t), reaches the command only as u_t + K·x_t. A
     * constexpr design's Law folds that into one gain on [d̂; d; y_ref] (kFolded, TargetFold) and adds to
     * x* only the entries of x_t that are y_ref itself; a law that holds its matrices forms the
     * target, each delay state's reference u_t. A planned trajectory about a point comes less the
     * point first: x_t added to an absolute x_ref would round at x_op's resolution.
     *
     * With a disturbance model the filter's estimate is read as it is, a deviation from the operating
     * point about one, d̂ after it, and no anchor moves each tick: x − x_t is formed once, at K's
     * columns, from two deviations, as without one.
     */
    template<LqRef Ref, size_t NXR, size_t NUR, typename X>
    constexpr Formed law_about(const X& x, const ColVec<NR, T>& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref, const ColVec<NM, T>& d) const {
        if constexpr (Ref == LqRef::trajectory && kTarget && kPoint) {
            return law_about<LqRef::offset>(x, y_ref, state_about_point(x_ref), input_about_point(u_ref), d);
        } else if constexpr (kFolded) {
            const auto&             r_t = target_reference(y_ref);
            const TargetInput<X>    w{&x, &d, &r_t};
            const FoldedTarget<NXR> t{target_rows(TargetGain{}, w), target_rows(TargetOuter{}, w)};
            if constexpr (NXR == 0) {
                return law_at<Ref>(x, target_rows(TargetOwn{}, w), u_ref, t);
            } else {
                ColVec<NXR, T> x_a = x_ref;
                add_own(x_a, w, damp::make_index_sequence<NX>{});
                return law_at<Ref>(x, x_a, u_ref, t);
            }
        } else if constexpr (kDelayTarget && NXR == NX) {
            return law_about<Ref>(x, y_ref, detail::on_law_model<NID>(x_ref, u_ref), u_ref, d); // u* adds to each delay state's own target, as to the input
        } else if constexpr (kTarget) {
            const auto p = target.shift(target_reference(y_ref), target_disturbance(x, d));
            if constexpr (NXR == 0) {
                return law_at<Ref>(x, detail::leading<(kDelayTarget ? NXL : NX)>(p.x), p.u, NoFoldedTarget{});
            } else {
                return law_at<Ref>(x, ColVec<NXR, T>(x_ref + detail::leading<NXR>(p.x)), ColVec<NU, T>(u_ref + p.u), NoFoldedTarget{});
            }
        } else {
            return law_at<Ref>(x, x_ref, u_ref, NoFoldedTarget{});
        }
    }

    /** @brief The law about (@p x_a, @p u_a), a folded target @p t with it: a planned trajectory's (absolute: no point added), or about the point. */
    template<LqRef Ref, size_t NXR, size_t NUR, typename X, typename F>
    constexpr Formed law_at(const X& x, const ColVec<NXR, T>& x_a, const ColVec<NUR, T>& u_a, const F& t) const {
        if constexpr (Ref == LqRef::trajectory) {
            return reference_law<kTrajectoryFrame>(x, state_reference(x_a), input_reference(u_a), t);
        } else {
            return reference_law<LqFrame::about_point>(x, x_a, u_a, t);
        }
    }

    /**
     * @brief z = [x − x*; ξ], what K multiplies, read in its pieces at K's columns and never built:
     *        x − x* on the plant's states, x − u* on the delay states (each one's reference is the input
     *        that holds the point; x*'s own entry where it has them), ξ after. With @p Frame LqFrame::about_point x* and u* are about the operating
     *        point, and a measured state's x_op and u_op come off first.
     */
    template<size_t NS, size_t NXR, size_t NUR, LqFrame Frame, typename F>
    struct Deviation {
        const ColVec<NS, T>*  x{};     ///< The law's state: the plant's, then its delay states (any after them unread)
        const ColVec<NXR, T>* x_ref{}; ///< x*: the plant's states (each delay state's reference is u*), or the delay states too (no entries: 0)
        const ColVec<NUR, T>* u_ref{}; ///< u* (no entries: 0)
        const ColVec<NI, T>*  xi{};    ///< ξ (none without integrators)
        const Point*          point{}; ///< The operating point a measured state is about (none without one)

        static constexpr bool kLessPoint = kPointState && Frame == LqFrame::about_point; ///< x* about the point, on a measured state: x_op off first

        /**
         * @brief @p v less entry @p I of the point's store @p p, formed (detail::formed) where the
         *        store holds one: K multiplies it, and under fast-math K·(x − x_op) with K and x_op
         *        constants of a Law's type folds to K·x − K·x_op, rounded at K·x_op's resolution
         */
        template<size_t I, typename P>
        [[nodiscard]] static constexpr T less_point(T v, const P& p) {
            if constexpr (detail::store_holds<P, I, 0>()) {
                return detail::formed(detail::less_column_entry<I>(v, p));
            } else {
                return v;
            }
        }

        /** @brief x*'s entry @p C on the law's model: x_ref's where it has one, else the u* that holds a delay state, or 0 where the tick got none. */
        template<size_t C>
        [[nodiscard]] constexpr T reference() const {
            if constexpr (C < NXR) {
                return (*x_ref)(C);
            } else if constexpr (C < NX || NUR == 0) {
                return T{0};
            } else {
                return (*u_ref)((C - NX) % NU);
            }
        }

        /** @brief Whether the tick can move x*'s entry @p C off the point: by its own x_ref, or by a target's steady state, on a folded one the entries it holds in x* (TargetOwn). */
        template<size_t C>
        static constexpr bool moves = [] {
            if constexpr (requires { F::kGiven; }) {
                return F::kGiven > 0 || kOwnEntry<C>;
            } else {
                return NXR > 0;
            }
        }();

        static constexpr bool kAbsoluteReference = kPointState && Frame == LqFrame::absolute; ///< x* is absolute, the point in it

        /** @brief x*'s entry @p C, a plant state's, about the operating point: what a StateLimits' reference is formed on. */
        template<size_t C>
        [[nodiscard]] constexpr T reference_about_point() const {
            if constexpr (kAbsoluteReference) {
                return less_point<C>(reference<C>(), point->x);
            } else {
                return reference<C>();
            }
        }

        /** @brief reference_about_point of the plant state @p s, chosen at run time: on a law that holds its limit, and the point, as members. */
        [[nodiscard]] constexpr T reference_about_point(size_t s) const {
            if constexpr (kAbsoluteReference) {
                return detail::formed(static_cast<T>((*x_ref)(s)-point->x(s)));
            } else {
                return (*x_ref)(s);
            }
        }

        /**
         * @brief z's entry @p C: on a measured state about a point, (x − x_op) − x*, the deviation first,
         *        or x − x* of an absolute x*, formed (detail::formed) as every difference about a point is
         */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            if constexpr (C < NX && kLessPoint) {
                return less_point<C>((*x)(C), point->x) - reference<C>();
            } else if constexpr (C < NXL && kLessPoint) {
                return less_point<(C - NX) % NU>((*x)(C), point->u) - reference<C>();
            } else if constexpr (C < NXL && kAbsoluteReference) {
                return detail::formed(static_cast<T>((*x)(C)-reference<C>()));
            } else if constexpr (C < NXL) {
                return (*x)(C)-reference<C>();
            } else {
                return (*xi)(C - NXL);
            }
        }
    };

    /**
     * @brief u = u* − K·z, z = [x − x*; ξ] (Deviation), x the law's state (@p x, its first NXL
     *        entries), x* the plant's @p x_ref, each delay state's reference @p u_ref: about the
     *        operating point (@p Frame LqFrame::about_point: x the law's state as it holds it, the point added to x*
     *        and u*), or absolute (a measured state, and x* and u* absolute); with a folded target
     *        @p t the rest of its command adds to u*, x_ref already about y_ref
     */
    template<LqFrame Frame, size_t NS, size_t NXR, size_t NUR, typename F>
    constexpr Formed reference_law(const ColVec<NS, T>& x, const ColVec<NXR, T>& x_ref, const ColVec<NUR, T>& u_ref, const F& t) const {
        const Deviation<NS, NXR, NUR, Frame, F> z{&x, &x_ref, &u_ref, integrator_state(), point_state()};
        if constexpr (damp::is_same_v<F, NoFoldedTarget>) {
            static_cast<void>(t);
            return command<Frame>(u_ref, z, ColVec<0, T>{});
        } else if constexpr (NUR == 0) {
            return command<Frame>(t.u, z, t.outer);
        } else {
            return command<Frame>(ColVec<NU, T>(u_ref + t.u), z, t.outer);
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

    // ---- the tick: the command ----------------------------------------------------------

    /**
     * @brief The command u = u_a − K·z, z read through @p z, then the reference of a StateLimits' state
     *        clamped (LqDemand::command): the command record() takes, and what it asked
     *        before that clamp. With @p Frame LqFrame::about_point, u_a is about the operating point and
     *        u_op adds to it; otherwise it is absolute (a trajectory's on a measured state).
     *
     * About a folded target (TargetFold) @p u_a has the target's gain on [d; y_ref] in it, and
     * @p target_outer is k_s times what it adds to that reference (no entries where nothing).
     */
    template<LqFrame Frame, size_t NA, typename Z, size_t NO>
    constexpr Formed command(const ColVec<NA, T>& u_a, const Z& z, const ColVec<NO, T>& target_outer) const {
        Formed out{};
        command_rows<Frame>(out.asked, out.u, u_a, z, target_outer, damp::make_index_sequence<NU>{});
        return out;
    }

    /** @brief command()'s inputs @p I. */
    template<LqFrame Frame, size_t NA, typename Z, size_t NO, size_t... I>
    constexpr void command_rows(
        ColVec<NU, T>& asked, ColVec<NU, T>& u, const ColVec<NA, T>& u_a, const Z& z, const ColVec<NO, T>& target_outer, damp::index_sequence<I...> /*inputs*/
    ) const {
        if constexpr (NA == 0) {
            (command_row<I, Frame>(asked, u, T{0}, z, target_outer), ...); // about no u*
        } else {
            (command_row<I, Frame>(asked, u, u_a(I), z, target_outer), ...);
        }
    }

    /** @brief command()'s input @p I, at u_a's @p u_a_dev, u_op added where it is about the point (@p Frame): the limit on a state's reference forms the command and what it asked (LqDemand::command). */
    template<size_t I, LqFrame Frame, typename Z, size_t NO>
    constexpr void command_row(ColVec<NU, T>& asked, ColVec<NU, T>& u, T u_a_dev, const Z& z, const ColVec<NO, T>& target_outer) const {
        demand_.template command<I>(asked, u, absolute_input<I, Frame>(u_a_dev), K, z, target_outer);
    }

    /**
     * @brief The command: @p formed's u clamped into the law's limits, with Holds::handover the handover's
     *        mismatch added first. The law keeps it, and for the integrators what was asked (u before
     *        any clamp, the mismatch with it) and their error @p error (integral_error).
     */
    constexpr ColVec<NU, T> record(const Formed& formed, const ColVec<NI, T>& error) {
        ColVec<NU, T> asked = formed.asked;
        ColVec<NU, T> u = formed.u;
        if constexpr (kHandover) {
            const ColVec<NU, T> e = fade(u);
            asked += e; // a feedforward to the integrators, not saturation
            u += e;
        }
        if constexpr (NI > 0) {
            integral.e = error; // for the next predict
        }
        return emit(asked, u);
    }

    /** @brief The handover's mismatch this command carries: e = u_tracked − @p u on the first after a track, then e decayed once per command. */
    constexpr ColVec<NU, T> fade(const ColVec<NU, T>& u)
        requires kHandover
    {
        return handover_.carried(u, handover_.decay.value());
    }

    /**
     * @brief The command: @p u clamped into its move's box about u_prev (NDU > 0), then into the
     *        actuator box, which wins where the two do not meet. The law keeps it, and @p asked (u
     *        before any clamp) for the integrators.
     */
    constexpr ColVec<NU, T> emit(const ColVec<NU, T>& asked, const ColVec<NU, T>& u) {
        const auto&         limited = moved(u);
        const ColVec<NU, T> out = clamp_input(limited);
        if constexpr (NDU > 0) {
            move_cut_ = !(limited == u);
        }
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
            const Bounds<NU, T> box = actuator_move(); // the rate times T_s, formed when the limit or the period was set
            for (size_t j = 0; j < NU; ++j) {
                const T base = move_base(j);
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

    /** @brief u_prev of the input @p j, the base of its next move (moved). */
    [[nodiscard]] constexpr T move_base(size_t j) const
        requires(NDU > 0)
    {
        if constexpr (kRecord) {
            return applied_.applied(j) - applied_.feedforward(j);
        } else {
            return last_(j);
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
                    integral.preload(K, from, held_integral()); // least squares with NI < NU, short of u where the limit binds
                    applied_ = before;
                    static_cast<void>(law()); // the error, the command before the clamps and the command at that ξ
                }
                integral.asked = u; // what the applied u is compared with: no excess to hold or unwind
            }
            applied_.hand_over(u); // all of it the law's from here: the next move is from u
        } else if constexpr (NDU > 0) {
            static_cast<void>(law); // no memory but the move's base
            last_ = u;
        } else {
            static_cast<void>(law); // no memory: the state is all update holds
        }
        if constexpr (kHandover) {
            handover_.hand_over(from);
        }
        if constexpr (NDU > 0) {
            move_cut_ = false; // u is another source's
        }
    }

    // ---- the limits it holds ------------------------------------------------------------

    using Limits = StateFeedbackLimits<lq_limits_shape<S>, T>; ///< The limits as the design's result holds them, every kind

    /** @brief Whether the law holds a limit of the option kind @p Kind: the dense runtime does, where it has the term; a `constexpr` design's Law and its ::Tunable only where the design gives it. */
    template<typename Kind>
    static constexpr bool holds_limit = (damp::is_same_v<Kind, design::kind::ActuatorLimits> && Store::actuator_limited)
                                     || (damp::is_same_v<Kind, design::kind::ActuatorRateLimits> && NDU > 0)
                                     || (damp::is_same_v<Kind, design::kind::IntegralLimits> && NI > 0 && Store::integral_limited)
                                     || (damp::is_same_v<Kind, design::kind::DisturbanceLimits> && ND > 0 && Store::disturbance_limited)
                                     || (damp::is_same_v<Kind, design::kind::StateLimits> && kDemandTaken && !Store::template Demand<NX + NI, T>::constant);

    /** @brief The limits in force as the law stores them (Access): one it does not hold unbounded. */
    [[nodiscard]] constexpr Limits limits() const {
        return Limits{held_actuator(), held_rate(), held_integral(), demand_.terms(), held_disturbance()};
    }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const Limits& lim)
        requires kLimitsHeld
    {
        if (!lim.valid() || !demand_.set(lim.demand)) { // the limit on a state it has, where that is a constant of the type
            return false;
        }
        refresh_demand();
        if constexpr (Store::actuator_limited) {
            u_lim_.set(lim.actuator);
        }
        if constexpr (NDU > 0) {
            rate_lim_.set(MoveLimit<NDU, T>(lim.actuator_rate, sample_time()));
        }
        if constexpr (NI > 0 && Store::integral_limited) {
            integral_lim_.set(lim.integral);
        }
        if constexpr (ND > 0 && Store::disturbance_limited) {
            disturbance_lim_.set(lim.disturbance);
        }
        return true;
    }

    /**
     * @brief Whether a clamp inside the law kept the last command from what the law asked: a StateLimits held the state's
     *        reference, so the law does not hold its own (or the command's own limits, which last_command() shows too)
     *
     * It is read off what the integrators' anti-windup keeps, the command asked and the one that went
     * out, and costs the law nothing. A law without integrators keeps no command asked, and does not say.
     */
    [[nodiscard]] constexpr bool reference_cut() const
        requires(NI > 0 && kDemandTaken && !Demand::kNone)
    {
        return command_cut();
    }

    /** @brief Whether the input applied is another than the command the integrators asked for, past 4·eps of the two, on one of the inputs. */
    [[nodiscard]] constexpr bool command_cut() const
        requires(NI > 0)
    {
        bool cut = false;
        for (size_t j = 0; j < NU; ++j) {
            const T out = applied_.applied(j);
            const T asked = integral.asked(j);
            cut = cut || damp::abs(out - asked) > T{4} * eps<T>() * (damp::abs(out) + damp::abs(asked));
        }
        return cut;
    }

    /** @brief Whether every limit the law holds is a box and its tracking time one it runs with: what a design it was built from checked. */
    [[nodiscard]] constexpr bool limits_usable() const {
        return held_actuator().valid() && held_rate().valid() && held_integral().valid() && held_disturbance().valid()
            && demand_.terms().template valid<NX>() && tracking_time_usable();
    }

    /** @brief Whether the tracking time is one the integrators run with: finite and ≥ 0 (none without integrators). */
    [[nodiscard]] constexpr bool tracking_time_usable() const {
        if constexpr (NI > 0) {
            return damp::finite_non_negative(tracking_time());
        } else {
            return true;
        }
    }

    /** @brief The box on u as limits() reports it: its slot's, a member or a `constexpr` design's Law's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<NU, T> held_actuator() const {
        if constexpr (!Store::actuator_limited) {
            return Bounds<NU, T>{};
        } else {
            return u_lim_.value();
        }
    }

    /** @brief The range of the integrators' share of u as limits() reports it: its slot's, unbounded where none is held, empty without integrators. */
    [[nodiscard]] constexpr auto held_integral() const {
        if constexpr (NI == 0 || !Store::integral_limited) {
            return Bounds<(NI > 0 ? NU : 0), T>{};
        } else {
            return integral_lim_.value();
        }
    }

    /** @brief The box on d̂ as limits() reports it: its slot's, unbounded where none is held, empty without a disturbance model. */
    [[nodiscard]] constexpr Bounds<ND, T> held_disturbance() const {
        if constexpr (ND == 0 || !Store::disturbance_limited) {
            return Bounds<ND, T>{};
        } else {
            return disturbance_lim_.value();
        }
    }

    /** @brief The move limit as limits() reports it, per second (NDU > 0), or the empty box of a law without one. */
    [[nodiscard]] constexpr Bounds<NDU, T> held_rate() const {
        if constexpr (NDU == 0) {
            return Bounds<0, T>{};
        } else {
            return rate_lim_.value().rate;
        }
    }

    /** @brief The box on one tick's move at T_s (NDU > 0): formed where the limit or the period was set, a member or a `constexpr` design's Law's constant. */
    [[nodiscard]] constexpr Bounds<NDU, T> actuator_move() const
        requires(NDU > 0)
    {
        return rate_lim_.value().move;
    }

    /** @brief @p u clamped into the box on u, where held. */
    constexpr ColVec<NU, T> clamp_input(const ColVec<NU, T>& u) const {
        if constexpr (Store::actuator_limited) {
            return held_actuator().saturate(u);
        } else {
            return u;
        }
    }

    /** @brief The limit on a state formed again where K or the limit moved: what it takes of K (LqDemand::refresh: nothing where it is a constant of the type), and its box about the operating point. */
    constexpr void refresh_demand() {
        demand_.refresh(K);
        refresh_demand_box();
    }

    /**
     * @brief A limit on a state held as a member, about an operating point: its ends, absolute values
     *        of x_s, less x_op on that state (LqDemand::place), formed again where the limit or the
     *        point moved. Nothing where the part forms no such box (no point, or a constant of the
     *        type), and nothing on the tick.
     */
    constexpr void refresh_demand_box() {
        if constexpr (Demand::kPlaced && kEstimated) {
            demand_.place(detail::leading<NX>(estimator.operating_point().x)); // the filter holds x_op
        } else if constexpr (Demand::kPlaced) {
            demand_.place(ColVec<NX, T>(detail::dense_of(point_.x)));
        }
    }

    // ---- the operating point and the references -----------------------------------------

    /** @brief The law's state is a filter's deviation from the point: an absolute x* and u* come to it less the point. */
    static constexpr bool kFilterPoint = kEstimated && kPoint;

    /** @brief A planned trajectory's frame, less the point on a filter's deviation (state_reference), as it is on a measured state. */
    static constexpr LqFrame kTrajectoryFrame = kFilterPoint ? LqFrame::about_point : LqFrame::absolute;

    /** @brief Whether @p result's point is finite and its reference's map has a place in the law's store (admits); true without a point. */
    template<typename R>
    [[nodiscard]] static constexpr bool admits_point(const R& result) {
        if constexpr (kPointReference) {
            return detail::point_finite(damp::as<T>(result.operating_point)) && detail::store_admits<Matrix<NR, NYP, T>>(damp::as<T>(result.reference_map));
        } else if constexpr (kPoint) {
            return detail::point_finite(damp::as<T>(result.operating_point));
        } else {
            static_cast<void>(result);
            return true;
        }
    }

    /** @brief @p result's point and the reference's map of y into the members (take_point), after the integrators' Ci, which a measured state's y_ref reads; nothing without a point. */
    template<typename R>
    constexpr void install_point(const R& result)
        requires(!Store::constant)
    {
        if constexpr (kPointReference) {
            take_point(damp::as<T>(result.operating_point), damp::as<T>(result.reference_map));
        } else if constexpr (kPoint) {
            take_point(damp::as<T>(result.operating_point), Matrix<NR, NYP, T>{});
        } else {
            static_cast<void>(result);
        }
    }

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
            // a measured state's: Ci·C on the law's model
            point_.y_ref = detail::point_reference<NID>(integrated_reference(map), p, detail::dense_of(integral.Ci), detail::dense_of(integral.Ci_u));
        } else if constexpr (kPointShift) {
            point_.y_ref = detail::point_reference<NID>(map, p, Matrix<0, NXL, T>{}, Matrix<0, NU, T>{}); // a target's: map·y_op
        }
        if constexpr (kPointFeedforward) {
            point_.z = detail::point_reference<NID>(map, p, Matrix<0, NXL, T>{}, Matrix<0, NU, T>{}); // the target's: map·y_op
        }
        refresh_demand_box(); // the limit stays absolute: its box less the new point
    }

    /** @brief The reference's map of y the law holds, which set_operating_point keeps; 0 where it holds none. */
    constexpr Matrix<NR, NYP, T> point_map() const {
        if constexpr (kPointReference) {
            return Matrix<NR, NYP, T>(point_.map);
        } else {
            return Matrix<NR, NYP, T>{};
        }
    }

    /** @brief The target's offset at the point @p p (target_offset), and y_ref there where the target is under a filter's d̂: its maps kept, the target absolute about @p p. */
    constexpr void move_target(const design::OperatingPoint<NX, NU, NYP, T>& p)
        requires(kTarget && kPoint && !Store::constant)
    {
        if constexpr (NZT > 0) {
            target.offset = detail::target_offset<NID>(detail::dense_of(target.target_y_ref), Matrix<NZ, NYP, T>(point_.map), p); // NZ > 0: y_ref is the target's, its map held
        } else {
            target.offset = detail::target_offset<NID>(Matrix<NXE + NU, 0, T>{}, Matrix<0, NYP, T>{}, p); // a regulator's target: the point itself
        }
        if constexpr (Target::kReference) {
            target.reference = ColVec<NZ, T>(Matrix<NZ, NYP, T>(point_.map) * p.y); // y_ref at the new point, which the target takes off y_ref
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

    /** @brief The operating point a measured state reads in its deviation, none otherwise. */
    [[nodiscard]] constexpr const Point* point_state() const {
        if constexpr (kPointState) {
            return &point_;
        } else {
            return nullptr;
        }
    }

    /**
     * @brief The memory of a law about a point as it starts: the input applied, the move's base, the
     *        command the integrators compare it with and each input delay state, all u_op, and the
     *        measured state x_op until the first update; nothing without a point
     */
    constexpr void start_memory() {
        if constexpr (kPoint) {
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
    }

    /** @brief The input record started over, as reset() starts it: empty, and about a point the point's u applied. */
    constexpr void start_record()
        requires kRecord
    {
        applied_ = Record{};
        if constexpr (kPoint) {
            applied_.emit(point_input()); // the point's: the deviation law's 0
        }
    }

    /** @brief The measured state a law starts from, on its model: about a point x_op, then each input delay state at u_op; 0 without one. */
    constexpr ColVec<NXL, T> point_state_start() const
        requires(!kEstimated)
    {
        if constexpr (kPointState) {
            return detail::on_law_model<NID>(detail::plus_column(ColVec<NX, T>{}, point_.x), point_input());
        } else {
            return ColVec<NXL, T>{};
        }
    }

    /**
     * @brief The integrators' held error before any command: the feedthrough Ci·D·u_op of the
     *        input LqIntegrators::integrate() takes off it, so a predict that comes before the first
     *        control, or after reset(), integrates 0 (0 without a point, where the input applied is
     *        0 too)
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
     * gain over it; the integrators' error forms it itself (integral_error).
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

    /**
     * @brief The integrators' error on @p y_ref, which record() holds for the next predict: read on the
     *        measurement of the last update with a filter, else on the law's state @p x (no entries
     *        without integrators)
     *
     * A filter's y was measured under the input the last predict applied: its feedthrough Ci·D·u is
     * added back. Where the filter refused the reading, y is the last one it took, and the next predict
     * integrates none of this error (time_update).
     *
     * About a point each difference of large terms is formed (detail::formed) before the next term
     * meets it: on the measured state y_ref comes less its value at the point, then Ci·x, absolute, is
     * taken off it; through a filter y_ref and the reading are both absolute, and their difference is
     * formed before the feedthrough adds to it. Under fast-math (y_ref + Ci·D·u) − y would otherwise
     * round the feedthrough at y_ref's resolution every tick: 2.4e-4 at y_ref = 4096 in float.
     */
    template<typename X>
    constexpr ColVec<NI, T> integral_error(const X& x, const ColVec<NR, T>& y_ref) const {
        if constexpr (NI == 0) {
            static_cast<void>(x);
            static_cast<void>(y_ref);
            return ColVec<0, T>{};
        } else if constexpr (kEstimated) {
            const ColVec<NI, T> fed(integral.Ci_u * applied_.applied);
            const ColVec<NI, T> error(integrated_reference(y_ref) - (integral.Ci * integral.y));
            if constexpr (kPoint) {
                return ColVec<NI, T>(detail::formed(error) + fed); // y_ref − y, both absolute
            } else {
                return ColVec<NI, T>(error + fed);
            }
        } else if constexpr (kPointIntegral) {
            return ColVec<NI, T>(detail::formed(ColVec<NI, T>(reference_at(integrated_reference(y_ref)))) - (integral.Ci * x)); // y_ref − y_op, formed
        } else {
            return ColVec<NI, T>(integrated_reference(y_ref) - (integral.Ci * x));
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
        } else if constexpr (ND > 0) {
            return target.reference_at(y_ref); // the target holds y_ref at the point beside a disturbance model, integrators or not
        } else if constexpr (kPointFeedforward) {
            return detail::formed(detail::minus_column(y_ref, point_.z));
        } else if constexpr (NI > 0) {
            return (y_ref);
        } else {
            return reference_at(y_ref);
        }
    }

    /**
     * @brief A planned trajectory's state @p x_ref, given absolute, as the law's state compares with
     *        it: less the filter's x_op where the state is a filter's deviation from the point
     *        (kFilterPoint), itself otherwise
     *
     * The estimate is never taken to absolute units and back: x_op + δx̂ would round δx̂ at x_op's
     * resolution, every tick, and K multiplies what is left.
     */
    template<size_t NXR>
    constexpr ColVec<NXR, T> state_reference(const ColVec<NXR, T>& x_ref) const {
        if constexpr (kFilterPoint) {
            return state_about_point(x_ref);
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

    /**
     * @brief A planned trajectory's state @p x_ref, given absolute, less the point's x, formed first
     *        (fast-math would regroup it with δx̂): the filter's x_op, or the one a measured state's
     *        law holds. The delay states after the plant's, where it has them, are inputs: less u_op.
     */
    template<size_t NXR>
    constexpr ColVec<NXR, T> state_about_point(const ColVec<NXR, T>& x_ref) const
        requires kPoint
    {
        if constexpr (NXR > NX) {
            ColVec<NXR - NX, T> v{};
            for (size_t i = 0; i < NXR - NX; i += NU) {
                const ColVec<NU, T> dv = input_about_point(ColVec<NU, T>(mat::segment<NU>(x_ref, NX + i)));
                for (size_t j = 0; j < NU; ++j) {
                    v(i + j) = dv(j);
                }
            }
            return detail::stacked(state_about_point(detail::leading<NX>(x_ref)), v);
        } else if constexpr (kFilterPoint) {
            return detail::formed(ColVec<NX, T>(x_ref - detail::leading<NX>(estimator.operating_point().x)));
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

    /** @brief Input @p I of a command @p u_a in @p Frame, absolute: u_op + δu where it is about the point (LqFrame::about_point), @p u_a itself otherwise. */
    template<size_t I, LqFrame Frame>
    [[nodiscard]] constexpr T absolute_input(T u_a) const {
        if constexpr (kPoint && Frame == LqFrame::about_point) {
            return detail::more_column_entry<I>(u_a, point_.u); // u_op + δu
        } else {
            return u_a;
        }
    }
};

} // namespace detail
} // namespace damp
