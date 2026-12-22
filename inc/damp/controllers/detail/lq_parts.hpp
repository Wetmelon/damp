// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file lq_parts.hpp
 * @brief The parts the LQ laws, the MPC, and their designs share: the applied-input record, a move
 *        limit as an LQ law holds it, a reference point on a law's model, and a target's offset
 *        about an operating point.
 */

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief Which of the LQ laws', the MPC's, and their designs' optional members an Off stands in for (Off, maybe). */
enum class LqSlot : uint8_t {
    mpc_point,            ///< MPCResult::operating_point and MPC's (a design about no point)
    mpc_point_map,        ///< MPCResult::reference_map and MPC's (no point, or a regulator: no y_ref)
    design_integral,      ///< StateFeedbackResult::integral (NI = 0)
    design_target,        ///< StateFeedbackResult::target (NZ = 0)
    design_tracking_time, ///< StateFeedbackResult::tracking_time (NI = 0)
    design_fade_time,     ///< StateFeedbackResult::fade_time (no Handover)
    design_point,         ///< StateFeedbackResult::operating_point (a design about no point)
    design_point_map,     ///< StateFeedbackResult::reference_map (no point, or a reference with no offset at it)
    design_integrated,    ///< StateFeedbackResult::integrated_entries (no integrators, or one per reference)
    applied_feedforward,  ///< AppliedRecord's feedforward (a law that reads none: no move limit)
    applied_command,      ///< AppliedRecord's last command (a law that reports none: all but ADRC)
    disturbance_lim,      ///< StateFeedbackCore::disturbance_lim (no disturbance model)
    mpc_target_r,         ///< MPC's target per unit y_ref (a regulator: no y_ref)
    mpc_target,           ///< MPC's steady-state target (a regulator without a disturbance: x = 0, u = 0)
    held_outputs,         ///< MPC's map from the reference to the target's outputs (every output held: y_ref is the QP's reference; none for a regulator)
    held_measured,        ///< The measured disturbance a filter's next predict holds (no filter, or no MeasuredDisturbance)
    actuator_rate,        ///< A law's move limit (no ActuatorRateLimits): StateFeedbackCore's, the MPC's move box
    mpc_integers,         ///< MPCArtifacts::integer_inputs (no IntegerInputs)
    mpc_move_starts,      ///< MPCArtifacts::move_starts (no HoldSteps)
    mpc_preview,          ///< MPCArtifacts::preview (no DisturbancePreview)
    mpc_coupling,         ///< MPCArtifacts::coupling (no CoupledLimits)
    mpc_coupled_limits,   ///< MPCLimits::coupled (no CoupledLimits)
    mpc_output_scales,    ///< MPC's reciprocals of the output scales (a regulator: no reference to scale)
    held_y,               ///< LqIntegrators::y (no estimator: the measurement is not held)
    target_reference,     ///< A steady-state target's y_ref at the operating point (no point, no y_ref, or no filter's d̂ to hold it under)
    target,               ///< StateFeedbackCore::target (NZ = 0)
    integral,             ///< StateFeedbackCore::integral (NI = 0)
    held_x,               ///< StateFeedbackCore::x_ (with an estimator: the state is not held)
    integral_lim,         ///< StateFeedbackCore::integral_lim (NI = 0)
    actuator_limit,       ///< StateFeedbackCore's box on u (a design without an ActuatorLimits)
    held_command,         ///< StateFeedbackCore's base of the move limit on a law that keeps no applied record (no ActuatorRateLimits, or a record kept)
    demand_box,           ///< LqDemand's box less the operating point, on a limit held as a member (no point)
    handover,             ///< StateFeedbackCore's handover fade (no Handover)
    law_point_x,          ///< StateFeedbackCore's x_op (a filter holds it)
    law_point_r,          ///< StateFeedbackCore's y_ref at the point (a reference with no offset there)
    law_point_z,          ///< StateFeedbackCore's feedforward reference at the point (no integrators beside a target)
    law_point_map,        ///< StateFeedbackCore's map of y for y_ref at the point (none to move: a `constexpr` design's Law)
    law_integrated,       ///< StateFeedbackCore's entries of y_ref the integrators read (no integrators, or one per reference)
    law_point,            ///< StateFeedbackCore's operating point (a design about no point)
    target_offset,        ///< A steady-state target's [x_t; u_t] at the operating point (a target about no point)
    design_adrc_gains,    ///< StateFeedbackResult's ωc, ωo, and b₀ (a design of another family than design::adrc's)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::LqSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {
namespace detail {

/** @brief What the pieces of an LQ law and of the MPC hold beyond their base, each a bit (detail/parts.hpp). */
enum class LqParts : uint8_t {
    none = 0,                      ///< The base alone
    applied_feedforward = 1U << 0, ///< AppliedRecord's feedforward added outside the law, which a move limit's base reads back
    last_command = 1U << 1,        ///< AppliedRecord's last command, which an ADRC's last_command() reports
};

/** @brief LqParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<LqParts> = true;

/**
 * @brief A law's memory of the input applied this period: what its time update predicts with, and
 *        the base of its next move.
 *
 * The command is the input applied until a back_calculate says otherwise: each command writes it,
 * and a back_calculate after it overwrites it, so the time update takes it with no flag to test.
 * Back-calculation in the sense of anti-windup: the law learns the input that actually went out
 * (after the actuator's clamp, with any feedforward added outside it); its integrators compare it
 * with what they asked for, which they hold themselves with the feedforward added
 * (LqIntegrators::asked), so the record keeps the feedforward only where a move limit's base, the
 * law's share u_sat − u_ff, reads it. The command itself is not kept: no tick reads it once the
 * applied input has replaced it, and only a law that reports it (LqParts::last_command, an ADRC on
 * the SISO contract) keeps it beside. A command is once a period: a second one moves from the first.
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006): back-calculation anti-windup
 * @see "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the observer driven by the
 *      applied input
 *
 * @tparam NU Inputs
 * @tparam T  Scalar
 * @tparam Parts What it holds beyond the input applied: LqParts::applied_feedforward where the law reads the feedforward back (its move's base), reset by each command,
 *               and LqParts::last_command where it reports the command
 */
template<size_t NU, typename T, LqParts Parts = LqParts::applied_feedforward>
struct AppliedRecord {
    static constexpr bool kFeedforward = has(Parts, LqParts::applied_feedforward);           ///< The law reads the feedforward back
    using HeldFeedforward = maybe<kFeedforward, ColVec<NU, T>, LqSlot::applied_feedforward>; ///< u_ff, where the law reads it

    static constexpr bool kCommand = has(Parts, LqParts::last_command);          ///< The law keeps its last command
    using HeldCommand = maybe<kCommand, ColVec<NU, T>, LqSlot::applied_command>; ///< The last command, where the law keeps it

    ColVec<NU, T>                         applied{};     ///< The input applied this period: the last command, or what back_calculate recorded after it
    [[no_unique_address]] HeldFeedforward feedforward{}; ///< The feedforward added outside the law with it (0 after a command)
    [[no_unique_address]] HeldCommand     command{};     ///< The last command, or the input a track handed over from: no back_calculate changes it

    /** @brief The command @p u went out: the input applied, with no feedforward, until a back_calculate. */
    constexpr void emit(const ColVec<NU, T>& u) {
        applied = u;
        if constexpr (kFeedforward) {
            feedforward = ColVec<NU, T>{};
        }
        if constexpr (kCommand) {
            command = u;
        }
    }

    /** @brief The input @p u a track handed over from: the input applied, all of it the law's, and the command the law reports. */
    constexpr void hand_over(const ColVec<NU, T>& u) {
        record(u, ColVec<NU, T>{});
        if constexpr (kCommand) {
            command = u;
        }
    }

    /** @brief Record the input that went out and the feedforward added to the command. */
    constexpr void record(const ColVec<NU, T>& u_sat, const ColVec<NU, T>& u_ff) {
        applied = u_sat;
        if constexpr (kFeedforward) {
            feedforward = u_ff;
        } else {
            static_cast<void>(u_ff);
        }
    }
};

/** @brief The applied-input record of a law that keeps none (no filter or integrators to feed): an empty type. */
struct NoAppliedRecord {};

/**
 * @brief A move limit as an LQ law holds it: the ActuatorRateLimits' box, per second, its move over
 *        the period each tick moves over (MoveLimit), and that period. The tick bounds the move by
 *        the move box, formed where the rate or the period is set.
 */
template<size_t N, typename T>
struct RateLimit {
    MoveLimit<N, T> limit{};      ///< The limits on the command's rate, in u's units per second, and on one tick's move at the period (default unbounded)
    T               period{T{0}}; ///< [s] The law's T_s, the design's (a set_gains redesign's from then on)

    /** @brief Unbounded, at no period. */
    constexpr RateLimit() = default;

    /** @brief The rate box @p rate per second over the period @p Ts [s]. */
    constexpr RateLimit(const Bounds<N, T>& rate, T Ts) : limit(rate, Ts), period(Ts) {}
};

/**
 * @brief A reference point (@p x_ref, @p u_ref) on a law's model: x*, then u* in each of its NID
 *        delay states per input, the input that holds the point. Shared by the LQ and MPC runtimes.
 */
template<size_t NID, size_t NX, size_t NU, typename T>
constexpr ColVec<NX + (NID * NU), T> on_law_model(const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref) {
    if constexpr (NID == 0) {
        static_cast<void>(u_ref);
        return x_ref;
    } else {
        ColVec<NX + (NID * NU), T> out{};
        for (size_t i = 0; i < NX; ++i) {
            out(i) = x_ref(i);
        }
        for (size_t i = NX; i < NX + (NID * NU); ++i) {
            out(i) = u_ref((i - NX) % NU);
        }
        return out;
    }
}

/**
 * @brief The offset of a steady-state target about the operating point @p op: [x_t; u_t] at d = 0
 *        and y_ref at the point, @p map·y_op, which makes target_d·d + target_y_ref·y_ref + offset absolute with y_ref
 *        in y's units. The point on the target's model (filter_point, @p NID input delay states per
 *        input) less @p target_y_ref·map·y_op, @p map the outputs y_ref holds (none: the point itself).
 *        design::detail::steady_state_target's and design::state_feedback's, and set_operating_point's at
 *        run time.
 */
template<size_t NID, size_t NS, size_t NZ, size_t NX, size_t NU, size_t NY, typename T>
constexpr ColVec<NS, T> target_offset(const Matrix<NS, NZ, T>& target_y_ref, const Matrix<NZ, NY, T>& map, const design::OperatingPoint<NX, NU, NY, T>& op) {
    static_assert(NS >= NU, "The target is [x_t; u_t].");
    const auto    on_model = filter_point<NS - NU, NU, NID>(op);
    ColVec<NS, T> offset = stacked(on_model.x, on_model.u);
    if constexpr (NZ > 0) {
        offset -= target_y_ref * ColVec<NZ, T>(map * op.y);
    } else {
        static_cast<void>(target_y_ref);
        static_cast<void>(map);
    }
    return offset;
}

/** @brief A reference point @p ref on a filter's model of N states: the law's, then 0 on the delay states of late readings, which the law does not read. */
template<size_t N, size_t M, typename T>
constexpr ColVec<N, T> on_filter_model(const ColVec<M, T>& ref) {
    static_assert(M <= N, "The filter's model holds the law's.");
    if constexpr (N == M) {
        return ref;
    } else {
        ColVec<N, T> out{};
        for (size_t i = 0; i < M; ++i) {
            out(i) = ref(i);
        }
        return out;
    }
}

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::target_offset;

} // namespace detail
} // namespace design
} // namespace damp
