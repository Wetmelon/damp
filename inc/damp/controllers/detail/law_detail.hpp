// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/law.hpp"

/**
 * @file law_detail.hpp
 * @brief The parts the laws, their designs and estimators share: the applied-input record, the
 *        discrete model a design is on, and the constant Law. Law<kRes, T> itself is
 *        controllers/law.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace detail {

/**
 * @brief Which optional member an Off stands in for. Two `[[no_unique_address]]` empty members of
 *        one object must have distinct types, so each slot is used at most once per object.
 */
enum class OffSlot : uint8_t {
    target,                ///< StateFeedbackCore::target (NZ = 0)
    integral,              ///< StateFeedbackCore::integral (NI = 0)
    design_integral,       ///< StateFeedbackResult::integral (NI = 0)
    design_target,         ///< StateFeedbackResult::target (NZ = 0)
    held_y,                ///< IntegralAction::y (no estimator: the measurement is not held)
    held_x,                ///< StateFeedbackCore::x_ (with an estimator: the state is not held)
    disturbance_lim,       ///< StateFeedbackCore::disturbance_lim (no disturbance model)
    integral_lim,          ///< StateFeedbackCore::integral_lim (NI = 0)
    integral_unseen,       ///< IntegralAction::unseen (one input and one integrator: conditional integration clips in ξ)
    integrator_step,       ///< IntegralAction::step (a constant of the type on a `constexpr` design's Law)
    tracking_time,         ///< StateFeedbackCore::tracking_time (NI = 0)
    tracking_share,        ///< StateFeedbackCore's back-calculation share, min(Ts/T_t, 1) (NI = 0, or a constant of the type on a `constexpr` design's Law)
    demand_gains,          ///< StateFeedbackCore's DemandGains (a design without a DemandLimit, or a constant of the type on a `constexpr` design's Law)
    design_tracking_time,  ///< StateFeedbackResult::tracking_time (NI = 0)
    held_outputs,          ///< MPC's map from the reference to the target's outputs (every output held: r is the QP's reference; none for a regulator)
    mpc_target,            ///< MPC's steady-state target (a regulator without a disturbance: x = 0, u = 0)
    mpc_target_r,          ///< MPC's target per unit r (a regulator: no r)
    held_measured,         ///< The measured disturbance a filter's next predict holds (no filter, or no MeasuredDisturbance)
    input_rate,            ///< A law's move limit (no InputRateLimits): StateFeedbackCore's, the MPC's move box
    held_command,          ///< StateFeedbackCore's base of the move limit on a law that keeps no applied record (no InputRateLimits, or a record kept)
    handover,              ///< StateFeedbackCore's handover fade (no Handover)
    design_fade_time,      ///< StateFeedbackResult::fade_time (no Handover)
    fade_decay,            ///< The handover fade's factor (a constant of the type on a `constexpr` design's Law)
    pid_integral,          ///< PIDController's integral term (a P or a PD)
    pid_derivative,        ///< PIDController's derivative term (a P or a PI)
    pid_integral_gains,    ///< PIDGainSet's integral gains (a P or a PD)
    pid_derivative_gains,  ///< PIDGainSet's derivative gains (a P or a PI)
    pid_proportional,      ///< PIDGainSet's K_p (a structure without the P term)
    pid_setpoint_weight,   ///< PIDGainSet's b (a structure that fixes it at 1 or 0)
    pid_derivative_weight, ///< PIDGainSet's c (a structure that fixes it at 1 or 0)
    pid_filter,            ///< PIDGainSet's derivative filter (a structure without one: T_f = 0)
    pid_tracking,          ///< PIDGainSet's tracking time (a structure without one: T_t = 0)
    boundary_layer,        ///< SMCGainSet's boundary layer (a law designed with the hard relay, φ = 0)
    stsmc_linear,          ///< STSMCGainSet's k_lin (a law designed with the classic algorithm, k_lin = 0)
    stsmc_smoothing,       ///< STSMCGainSet's φ (a law designed with the true sign, φ = 0)
    pr_tracking,           ///< PRGainSet's tracking time (a law designed with T_t = 0)
    adrc_derivative,       ///< ADRCGainSet's K_d (a first-order law, NX = 1)
    siso_input,            ///< SisoCommand's box on u (a design without an InputLimits)
    siso_input_rate,       ///< SisoCommand's box on u's rate (a design without an InputRateLimits)
    siso_move_base,        ///< SisoCommand's base of the next move (no move limit held)
    pid_integral_limit,    ///< PIDIntegral's limits (a design without AntiWindup::limits)
    pid_period,            ///< PIDController's last period (no back-calculation to charge it)
    pr_resonant_limit,     ///< PRController's resonant limits (a design without AntiWindup::limits)
    input_limit,           ///< StateFeedbackCore's box on u (a design without an InputLimits)
    filter_process_noise,  ///< ObserverResult::Q (a gain placed or given: no noise)
    filter_reading_noise,  ///< ObserverResult::R (a gain placed or given: no noise)
    filter_covariance,     ///< ObserverResult::P (a gain placed or given: no covariance)
    applied_feedforward,   ///< AppliedRecord's feedforward (a law that reads none: no move limit)
    observer_input,        ///< FixedGainObserver's held input (a design whose D is 0)
    esc_operating_limit,   ///< ExtremumSeekingController's box on û (a design without an OperatingPointLimits)
    esc_low_pass,          ///< ESCGainSet's gradient low-pass (a design at lp_omega = 0)
    esc_low_pass_state,    ///< ExtremumSeekingController's low-pass state (a design at lp_omega = 0)
    smith_stale,           ///< SmithGainSet's gain on the command before the switch (a delay of whole samples)
    mpc_output_scales,     ///< MPC's reciprocals of the output scales (a regulator: no reference to scale)
    mpc_held_gradient,     ///< MPC's gradient term of a held reference (fewer outputs held than read: none)
    filter_point,          ///< ObserverResult::operating_point (a design about no point)
    observer_point,        ///< FixedGainObserver's operating point (a design about no point)
    kalman_point,          ///< KalmanFilter's operating point (a design about no point)
    design_point,          ///< StateFeedbackResult::operating_point (a design about no point)
    design_point_map,      ///< StateFeedbackResult::reference_map (no point, or a reference with no offset at it)
    law_point,             ///< StateFeedbackCore's operating point (a design about no point)
    law_point_x,           ///< StateFeedbackCore's x_op (a filter holds it)
    law_point_r,           ///< StateFeedbackCore's r at the point (a reference with no offset there)
    law_point_map,         ///< StateFeedbackCore's map of y for r at the point (none to move: a `constexpr` design's Law)
    target_offset,         ///< A steady-state target's [x_t; u_t] at the operating point (a target about no point)
    target_reference,      ///< A steady-state target's r at the operating point (no point, no r, or no disturbance to anchor a filter under)
    inverse_offset,        ///< A model inverse's offset about an operating point (an inverse about no point): StateFeedforward's u*, OutputInverse's x*
    inverse_tracked,       ///< OutputInverseResult::tracked_outputs (an inverse about no point)
    inverse_input_offset,  ///< OutputInverse's u* at y* = 0 about an operating point (an inverse about no point)
    mpc_point,             ///< MPCResult::operating_point and MPC's (a design about no point)
    mpc_point_map,         ///< MPCResult::reference_map and MPC's (no point, or a regulator: no r)
    mhe_point,             ///< MHEResult::operating_point and MHE's (a design about no point)
    demand_box,            ///< StateFeedbackCore's demand limit less the operating point (no point, or a constant of the type on a `constexpr` design's Law)
};

/**
 * @brief An absent optional feature: an empty type, so a `[[no_unique_address]]` member of it takes
 *        no storage. The slot is the unique tag; two Off of the same slot must not be members of
 *        one object.
 */
template<OffSlot Slot>
struct Off {};

/**
 * @brief Feature when @p present, else Off<slot> (no storage under `[[no_unique_address]]`).
 *
 * Alias the result (`using HeldY = maybe<…>`) so the member declaration is the short name.
 */
template<bool present, typename Feature, OffSlot slot>
using maybe = damp::conditional_t<present, Feature, Off<slot>>;

/**
 * @brief A law's memory of the input applied this period: what its time update predicts with, and
 *        the base of its next move.
 *
 * The command is the input applied until a back_calculate says otherwise: each command writes it,
 * and a back_calculate after it overwrites it, so the time update takes it with no flag to test.
 * Back-calculation in the sense of anti-windup: the law learns the input that actually went out
 * (after the actuator's clamp, with any feedforward added outside it); its integrators compare it
 * with what they asked for, which they hold themselves with the feedforward added
 * (IntegralAction::asked), so the record keeps the feedforward only where a move limit's base, the
 * law's share u_sat − u_ff, reads it. The command itself is not kept: no tick reads it once the
 * applied input has replaced it. A command is once a period: a second one moves from the first.
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006): back-calculation anti-windup
 * @see "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the observer driven by the
 *      applied input
 *
 * @tparam NU Inputs
 * @tparam T  Scalar
 * @tparam Feedforward Whether the law reads the feedforward back (its move's base): kept only then, and reset by each command
 */
template<size_t NU, typename T, bool Feedforward = true>
struct AppliedRecord {
    using HeldFeedforward = maybe<Feedforward, ColVec<NU, T>, OffSlot::applied_feedforward>; ///< u_ff, where the law reads it

    ColVec<NU, T>                         applied{};     ///< The input applied this period: the last command, or what back_calculate recorded after it
    [[no_unique_address]] HeldFeedforward feedforward{}; ///< The feedforward added outside the law with it (0 after a command)

    /** @brief The command @p u went out: the input applied, with no feedforward, until a back_calculate. */
    constexpr void emit(const ColVec<NU, T>& u) {
        applied = u;
        if constexpr (Feedforward) {
            feedforward = ColVec<NU, T>{};
        }
    }

    /** @brief Record the input that went out and the feedforward added to the command. */
    constexpr void record(const ColVec<NU, T>& u_sat, const ColVec<NU, T>& u_ff) {
        applied = u_sat;
        if constexpr (Feedforward) {
            feedforward = u_ff;
        } else {
            static_cast<void>(u_ff);
        }
    }
};

/** @brief The applied-input record of a law that keeps none (no filter or integrators to feed): an empty type. */
struct NoAppliedRecord {};

/**
 * @brief Whether a law runs, as its tick tests it: a flag the runtime sets from its design, or,
 *        @p Checked, always true in no storage and no code
 *
 * The runtime checks its design at run time and keeps the answer: valid() reports it and the tick
 * returns 0 when it is false. It starts false: a runtime default-constructed has no design to run
 * until one is assigned, or a set_gains installs everything it runs on. A `constexpr` design's
 * Law<kRes, T> and ::Tunable are checked where they are declared, a failed design not compiling,
 * so their flag is the constant true and the tick's test folds away. It reads and assigns as the
 * bool it stands for.
 */
template<bool Checked>
struct Validity {
    bool value{false}; ///< Whether the law runs

    /** @brief The flag at @p runs. */
    constexpr explicit Validity(bool runs = false) : value(runs) {}

    /** @brief Set to @p runs. */
    constexpr Validity& operator=(bool runs) {
        value = runs;
        return *this;
    }

    /** @brief Whether the law runs. */
    constexpr operator bool() const { return value; } // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): it reads as the bool it stands for
};

/** @brief A `constexpr` design's: always true, no storage. */
template<>
struct Validity<true> {
    /** @brief Checked where the law is declared: nothing to keep. */
    constexpr explicit Validity(bool /*runs*/ = false) {}

    /** @brief Nothing to set: the design was checked where the law is declared. */
    constexpr Validity& operator=(bool /*runs*/) { return *this; }

    /** @brief True. */
    constexpr operator bool() const { return true; } // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): it reads as the bool it stands for
};

/**
 * @brief The initial value of a maybe<…> member `M`: @p value where it is present (M is the
 *        value's type), the empty Off where it is absent. A member that starts at other than its
 *        type's zero (a setpoint weight at 1) is initialized with it.
 */
template<typename M, typename V>
[[nodiscard]] constexpr M held_or_off(V value) {
    if constexpr (damp::is_same_v<M, V>) {
        return value;
    } else {
        static_cast<void>(value);
        return M{};
    }
}

/** @brief Entries @p I of @p in into @p out from @p Offset on, at constant indices. */
template<size_t Offset, size_t NOut, size_t NIn, typename T, size_t... I>
constexpr void put_entries_at(ColVec<NOut, T>& out, const ColVec<NIn, T>& in, damp::index_sequence<I...> /*entries*/) {
    ((out(Offset + I) = in(I)), ...);
}

/** @brief The first @p N entries of @p in into @p out from @p Offset on: at constant indices up to kConstantIndexEntries (core.hpp), a loop past it. */
template<size_t Offset, size_t N, size_t NOut, size_t NIn, typename T>
constexpr void put_entries(ColVec<NOut, T>& out, const ColVec<NIn, T>& in) {
    static_assert(Offset + N <= NOut && N <= NIn, "The entries fit both vectors.");
    if constexpr (NOut <= kConstantIndexEntries) {
        put_entries_at<Offset>(out, in, damp::make_index_sequence<N>{});
    } else {
        for (size_t i = 0; i < N; ++i) {
            out(Offset + i) = in(i);
        }
    }
}

/** @brief Entries @p I of @p in added to @p out's from @p Offset on, at constant indices. */
template<size_t Offset, size_t NOut, size_t NIn, typename T, size_t... I>
constexpr void add_entries_at(ColVec<NOut, T>& out, const ColVec<NIn, T>& in, damp::index_sequence<I...> /*entries*/) {
    ((out(Offset + I) += in(I)), ...);
}

/** @brief The first @p N entries of @p in added to @p out's from @p Offset on: at constant indices up to kConstantIndexEntries (core.hpp), a loop past it. */
template<size_t Offset, size_t N, size_t NOut, size_t NIn, typename T>
constexpr void add_entries(ColVec<NOut, T>& out, const ColVec<NIn, T>& in) {
    static_assert(Offset + N <= NOut && N <= NIn, "The entries fit both vectors.");
    if constexpr (NOut <= kConstantIndexEntries) {
        add_entries_at<Offset>(out, in, damp::make_index_sequence<N>{});
    } else {
        for (size_t i = 0; i < N; ++i) {
            out(Offset + i) += in(i);
        }
    }
}

/** @brief The law's state [x; xi] from the state @p x and the integrators @p tail. */
template<size_t NX, size_t NI, typename T>
[[nodiscard]] constexpr ColVec<NX + NI, T> stacked(const ColVec<NX, T>& x, const ColVec<NI, T>& tail) {
    ColVec<NX + NI, T> z{};
    put_entries<0, NX>(z, x);
    put_entries<NX, NI>(z, tail);
    return z;
}

/** @brief The leading N entries of `z`: the plant part of a law's or a filter's state. */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr ColVec<N, T> leading(const ColVec<M, T>& z) {
    static_assert(N <= M, "The leading part is at most the whole vector.");
    ColVec<N, T> x{};
    put_entries<0, N>(x, z);
    return x;
}

/**
 * @brief A reference point (@p x_ref, @p u_ref) on a law's model: x*, then u* in each of its NID
 *        delay states per input, the input that holds the point. Shared by the LQ and MPC runtimes.
 */
template<size_t NID, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr ColVec<NX + (NID * NU), T> on_law_model(const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref) {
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
 * @brief The plant behind a filter's model, for a filter about an operating point: what places the
 *        plant's point on the model (filter_point) and sizes the point the filter reports.
 *
 * A filter's sizes are its model's, which holds more than the plant with an input delay, a late
 * reading or a measured disturbance. So a filter about a point names its plant in its type: the
 * last parameter of design::ObserverResult, and of the stores HeldObserver and HeldKalman, is the
 * PointPlant of a design about a point and `false` for one about none (about_point, plant_about).
 */
struct PointPlant {
    size_t states{0};       ///< The plant's states
    size_t inputs{0};       ///< The plant's inputs, before a measured disturbance's
    size_t input_delays{0}; ///< Input delay states per input

    /** @brief Whether two points are of the same plant. */
    [[nodiscard]] friend constexpr bool operator==(const PointPlant&, const PointPlant&) = default;
};

/** @brief Whether @p About, the point parameter of a filter design or of a filter's store, names a plant: the PointPlant of a design about an operating point, `false` for one about none. */
template<auto About>
inline constexpr bool about_point = damp::is_same_v<damp::remove_cvref_t<decltype(About)>, PointPlant>;

/** @brief Whether @p About is a point parameter at all: `false`, or a PointPlant. */
template<auto About>
[[nodiscard]] consteval bool point_parameter() {
    if constexpr (about_point<About>) {
        return true;
    } else if constexpr (damp::is_same_v<damp::remove_cvref_t<decltype(About)>, bool>) {
        return !About;
    } else {
        return false;
    }
}

/** @brief The plant the point parameter @p About names; no plant (zeros) for a design about no point. */
template<auto About>
[[nodiscard]] consteval PointPlant plant_about() {
    if constexpr (about_point<About>) {
        return About;
    } else {
        return PointPlant{};
    }
}

/** @brief Whether the point parameters @p A and @p B agree: both about no point, or about a point of the same plant. */
template<auto A, auto B>
[[nodiscard]] consteval bool same_about() {
    if constexpr (about_point<A> && about_point<B>) {
        return A == B;
    } else {
        return !about_point<A> && !about_point<B>;
    }
}

/** @brief The point parameter of a filter about a point of the plant of these sizes where @p Point, of one about none (`false`) otherwise. */
template<bool Point, size_t NX, size_t NU, size_t NID>
inline constexpr auto about_plant = false;

/** @brief About a point: the plant's sizes. */
template<size_t NX, size_t NU, size_t NID>
inline constexpr PointPlant about_plant<true, NX, NU, NID> = PointPlant{.states = NX, .inputs = NU, .input_delays = NID};

/**
 * @brief A plant's operating point @p op on a filter's model of @p NXE states before its
 *        disturbance and @p NUK inputs, the plant @p plant: x, then the point's u in each of its
 *        delay states per input, then its y in each delay state of a late reading, which holds a
 *        reading already taken; the inputs u, then 0 for a measured disturbance's after them. An
 *        @p op without .x or without .u (@p GX or @p GU of 0) reads 0 there.
 */
template<size_t NXE, size_t NUK, size_t GX, size_t GU, size_t NY, typename T>
[[nodiscard]] constexpr design::OperatingPoint<NXE, NUK, NY, T> filter_point(const design::OperatingPoint<GX, GU, NY, T>& op, const PointPlant& plant) {
    const size_t                            nxl = plant.states + (plant.input_delays * plant.inputs);
    design::OperatingPoint<NXE, NUK, NY, T> out{};
    for (size_t i = 0; i < NXE; ++i) {
        if (i < plant.states) {
            if constexpr (GX > 0) {
                out.x(i) = (i < GX) ? op.x(i) : T{0};
            }
        } else if (i < nxl) {
            if constexpr (GU > 0) {
                out.x(i) = op.u((i - plant.states) % GU);
            }
        } else if constexpr (NY > 0) {
            out.x(i) = op.y((i - nxl) % NY);
        }
    }
    if constexpr (GU > 0) {
        for (size_t j = 0; j < GU && j < NUK; ++j) {
            out.u(j) = op.u(j);
        }
    }
    out.y = op.y;
    return out;
}

/**
 * @brief The plant's own point of the point @p on_model on a filter's model: its first @p NX
 *        states, its first @p NU inputs and its y, what filter_point placed there. What a filter
 *        about a point reports as its operating_point().
 */
template<size_t NX, size_t NU, size_t NXE, size_t NUK, size_t NY, typename T>
[[nodiscard]] constexpr design::OperatingPoint<NX, NU, NY, T> plant_point(const design::OperatingPoint<NXE, NUK, NY, T>& on_model) {
    static_assert(NX <= NXE && NU <= NUK, "The filter's model holds the plant's states and inputs first.");
    design::OperatingPoint<NX, NU, NY, T> out{};
    for (size_t i = 0; i < NX; ++i) {
        out.x(i) = on_model.x(i);
    }
    for (size_t j = 0; j < NU; ++j) {
        out.u(j) = on_model.u(j);
    }
    out.y = on_model.y;
    return out;
}

/**
 * @brief A plant's operating point @p op on a filter's model of @p NXE states before its
 *        disturbance and @p NUK inputs, @p NID delay states per input (filter_point on the
 *        PointPlant of these sizes). design::observer's and design::state_feedback's, and
 *        set_operating_point's at run time.
 */
template<size_t NXE, size_t NUK, size_t NID, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr design::OperatingPoint<NXE, NUK, NY, T> filter_point(const design::OperatingPoint<NX, NU, NY, T>& op) {
    constexpr size_t NXL = NX + (NID * NU);
    static_assert(NXE >= NXL && NUK >= NU && (NXE - NXL) % (NY > 0 ? NY : 1) == 0, "The filter's model holds the plant's, its input delay states, then its late readings'.");
    return filter_point<NXE, NUK>(op, PointPlant{.states = NX, .inputs = NU, .input_delays = NID});
}

/**
 * @brief The offset of a steady-state target about the operating point @p op: [x_t; u_t] at d = 0
 *        and r at the point, @p map·y_op, which makes target_d·d + target_r·r + offset absolute with r
 *        in y's units. The point on the target's model (filter_point, @p NID input delay states per
 *        input) less @p target_r·map·y_op, @p map the outputs r holds (none: the point itself).
 *        design::detail::steady_state_target's and design::state_feedback's, and set_operating_point's at
 *        run time.
 */
template<size_t NID, size_t NS, size_t NZ, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr ColVec<NS, T> target_offset(const Matrix<NS, NZ, T>& target_r, const Matrix<NZ, NY, T>& map, const design::OperatingPoint<NX, NU, NY, T>& op) {
    static_assert(NS >= NU, "The target is [x_t; u_t].");
    const auto    on_model = filter_point<NS - NU, NU, NID>(op);
    ColVec<NS, T> offset = stacked(on_model.x, on_model.u);
    if constexpr (NZ > 0) {
        offset -= target_r * ColVec<NZ, T>(map * op.y);
    } else {
        static_cast<void>(target_r);
        static_cast<void>(map);
    }
    return offset;
}

/** @brief A reference point @p ref on a filter's model of N states: the law's, then 0 on the delay states of late readings, which the law does not read. */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr ColVec<N, T> on_filter_model(const ColVec<M, T>& ref) {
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

/** @brief A design result holds an optional feature as a runtime does: maybe<present, Feature, OffSlot::…>. */
using ::damp::detail::about_plant;
using ::damp::detail::about_point;
using ::damp::detail::filter_point;
using ::damp::detail::maybe;
using ::damp::detail::OffSlot;
using ::damp::detail::plant_about;
using ::damp::detail::point_parameter;
using ::damp::detail::PointPlant;
using ::damp::detail::stacked;
using ::damp::detail::target_offset;

/**
 * @brief The time domain of a design: the plant's own (fn(sys, …): a discrete plant at its Ts, or
 *        a continuous one for a continuous gain), or sampled at Ts from a continuous plant
 *        (fn(plant, Ts, …)).
 */
enum class Domain : uint8_t {
    plant,   ///< The plant's own domain
    sampled, ///< Sampled at Ts from the continuous plant
};

/** @brief The discrete model a design is on, and whether the plant was accepted. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
struct SampledModel {
    StateSpace<NX, NU, NY, T, NW, NV> law{};                    ///< The discrete model
    DesignStatus                      status{DesignStatus::ok}; ///< ok, invalid_sample_time, bad_weights or not_converged
};

/**
 * @brief Whether a design takes `sys`: in its own time domain (@p domain plant) or continuous
 *        with a usable @p Ts (sampled), every entry finite.
 * @return invalid_sample_time for a plant in the other time domain or a Ts that is not finite and
 *         positive; bad_weights for a non-finite entry of A, B, C, D, G or H; else ok
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr DesignStatus plant_status(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, Domain domain) {
    if ((domain == Domain::plant) ? !damp::finite_positive(sys.Ts) : (!damp::isfinite(sys.Ts) || sys.Ts != T{0} || !damp::finite_positive(Ts))) {
        return DesignStatus::invalid_sample_time; // the plant's own time domain, one discretization
    }
    const auto finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(sys.A, finite) || !mat::all_of(sys.B, finite) || !mat::all_of(sys.C, finite) || !mat::all_of(sys.D, finite)
        || !mat::all_of(sys.G, finite) || !mat::all_of(sys.H, finite)) {
        return DesignStatus::bad_weights; // a non-finite plant entry, which discretize would not see on C, D or H
    }
    return DesignStatus::ok;
}

/** @brief No input delay: a design's model is the plant's own (sampled_model). */
struct NoDelay {};

/** @brief The delay states an InputDelay adds to the model, per input: none without one. */
template<typename Delay>
inline constexpr size_t input_delay_states = 0;

/** @brief InputDelay<N>: N delay states per input. */
template<size_t N, typename S>
inline constexpr size_t input_delay_states<InputDelay<N, S>> = N;

/** @brief A design's delays when its reading arrives late: the input's (NoDelay or an InputDelay), then the OutputDelay. */
template<typename In, typename Out>
struct PlantDelays {
    In  input{};  ///< NoDelay, or the InputDelay
    Out output{}; ///< The OutputDelay
};

/** @brief PlantDelays: the input's delay states, the ones a law holds. */
template<typename In, typename Out>
inline constexpr size_t input_delay_states<PlantDelays<In, Out>> = input_delay_states<In>;

/** @brief The delay states per output a late reading adds (NOD): none without an OutputDelay. */
template<typename Delay>
inline constexpr size_t output_delay_states = 0;

/** @brief PlantDelays with an OutputDelay<N>: N per output. */
template<typename In, size_t N, typename S>
inline constexpr size_t output_delay_states<PlantDelays<In, OutputDelay<N, S>>> = N;

/** @brief The delay states a design's delay adds after the plant's NX: NID per input, then NOD per output. */
template<typename Delay, size_t NU, size_t NY>
inline constexpr size_t delay_states = (input_delay_states<Delay> * NU) + (output_delay_states<Delay> * NY);

/** @brief The input part of a design's delay, the one its law holds: NoDelay or an InputDelay. */
template<typename Delay>
[[nodiscard]] constexpr const Delay& input_delay_of(const Delay& delay) {
    return delay;
}

/** @brief PlantDelays: its InputDelay, or NoDelay. */
template<typename In, typename Out>
[[nodiscard]] constexpr const In& input_delay_of(const PlantDelays<In, Out>& delay) {
    return delay.input;
}

/** @brief The delays among a design's options: NoDelay, the InputDelay, or PlantDelays when an OutputDelay is there. */
template<typename... Opts>
[[nodiscard]] constexpr auto delays_of(const Opts&... opts) {
    const auto input = option<kind::InputDelay>(NoDelay{}, opts...);
    if constexpr (option_count<kind::OutputDelay, Opts...> == 0) {
        return input;
    } else {
        return PlantDelays<option_t<kind::InputDelay, NoDelay, Opts...>, option_t<kind::OutputDelay, NoDelay, Opts...>>{input, the<kind::OutputDelay>(opts...)};
    }
}

/**
 * @brief The compile-time check of a design's delays, the same in every design: an InputDelay or
 *        an OutputDelay among @p Opts only on its sampled form (@p D sampled), fn(plant, Ts, …), whose
 *        continuous plant the delay is sampled with.
 * @return They are
 */
template<Domain D, typename... Opts>
consteval bool check_delays() {
    constexpr bool ok = (D == Domain::sampled) || (option_count<kind::InputDelay, Opts...> + option_count<kind::OutputDelay, Opts...> == 0);
    static_assert(ok, "A delay is sampled with the plant: give the continuous plant and Ts, fn(plant, Ts, ..., InputDelay<N>{theta}, OutputDelay<M>{theta}).");
    return ok;
}

/**
 * @brief The compile-time check of what a filter estimates, carries or keeps, the same in every
 *        design: a disturbance model and an OutputDelay among @p Opts only with a filter
 *        (@p Filtered).
 * @return They are
 */
template<bool Filtered, typename... Opts>
consteval bool check_filtered() {
    constexpr bool spec = Filtered || given_count<kind::Disturbance, Opts...> == 0;
    constexpr bool late = Filtered || option_count<kind::OutputDelay, Opts...> == 0;
    static_assert(spec, "A disturbance model is estimated by the law's filter: give one among the options, a KalmanNoise, ObserverPoles or an ObserverGain.");
    static_assert(late, "An OutputDelay is a late reading: it needs a filter to carry it among the options, a KalmanNoise, ObserverPoles or an ObserverGain.");
    return spec && late;
}

/**
 * @brief The discrete model a design on @p sys is on: itself in the plant's own domain (@p domain
 *        plant), else sampled at @p Ts (ZOH) by discretize, with the delay states of `delay`: an
 *        InputDelay's v(k−1) … v(k−N) after the plant's, then a late reading's (PlantDelays with an
 *        OutputDelay).
 * @return status plant_status's; invalid_sample_time for a delay in the plant's own domain, which
 *         has no delayed model; else discretize's: not_converged for a model that overflows within
 *         one period, its refusal of a delay
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay = NoDelay>
[[nodiscard]] constexpr SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV> sampled_model(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    Domain                                   domain,
    const Delay&                             delay = Delay{}
) {
    constexpr bool kDelayed = !damp::is_same_v<Delay, NoDelay>;

    SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV> out{
        .status = (kDelayed && domain == Domain::plant) ? DesignStatus::invalid_sample_time : plant_status(sys, Ts, domain)
    };
    if (out.status != DesignStatus::ok) {
        return out;
    }
    if constexpr (!kDelayed) {
        if (domain == Domain::plant) {
            out.law = sys;
            return out;
        }
    }
    const auto d = [&] {
        if constexpr (!kDelayed) {
            return ::damp::discretize(sys, Ts);
        } else if constexpr (OptionOf<Delay, kind::InputDelay>) {
            return ::damp::discretize(sys, Ts, delay);
        } else if constexpr (input_delay_states<Delay> == 0) {
            return ::damp::discretize(sys, Ts, delay.output); // a late reading alone
        } else {
            return ::damp::discretize(sys, Ts, delay.input, delay.output);
        }
    }();
    if (!d) {
        out.status = d.status;
        return out;
    }
    out.law = *d;
    return out;
}

} // namespace detail
} // namespace design

namespace detail {

/** @brief The type of the design @p Res that a Law runs, without its const: the result type its runtime is looked up by. */
template<const auto& Res>
using design_t = damp::remove_cvref_t<decltype(Res)>;

/** @brief Whether a design's numbers can be part of a type: it is `constexpr`, not initialized at start-up. */
template<const auto& Res>
concept constant_design = requires { typename damp::bool_constant<(Res.success || true)>; }; // reads it: a discarded read would pass for any object

/**
 * @brief Whether a design a Law runs on constants succeeded (@p Success, its @p Status) and, for a
 *        result with a T_s, is discrete (@p Discrete, T_s > 0): anything else does not compile,
 *        and the first error names the status and what it means in words.
 *
 * Its arguments are template arguments so that each refusal is a static_assert with its own
 * message: a status read at run time can only be named through the function a refusal calls
 * (refuse_failed_design), which a compiler reports after a "non-constant condition" error.
 */
template<bool Success, design::DesignStatus Status, bool Discrete = true>
[[nodiscard]] consteval bool constant_design_runs() {
    using enum design::DesignStatus;
    if constexpr (Success) {
        static_assert(Discrete, "Law<kRes, T>: kRes is a continuous design, with no sample time to run at (DesignStatus::invalid_sample_time). Design it at one, design::fn(plant, kTs, ...) on the continuous plant, or on a plant discretized first.");
    } else if constexpr (Status == not_stabilizable) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::not_stabilizable: (A, B) cannot be stabilized, or the closed loop failed its stability test.");
    } else if constexpr (Status == not_detectable) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::not_detectable: (A, C) cannot be detected, or the model with its disturbance states cannot.");
    } else if constexpr (Status == not_converged) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::not_converged: an iteration cap was reached, the Schur form did not split, or a result overflowed the scalar.");
    } else if constexpr (Status == singular) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::singular: B, R + B'SB or an innovation covariance is rank-deficient, or the target has no unique steady state.");
    } else if constexpr (Status == bad_weights) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::bad_weights: a weight is not symmetric, Q is not positive semidefinite or R positive definite, an output index is out of range, or a model or noise entry is not finite.");
    } else if constexpr (Status == not_placeable) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::not_placeable: pole placement cannot assign the poles given.");
    } else if constexpr (Status == invalid_sample_time) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::invalid_sample_time: Ts is 0 or not finite, given with a discrete plant, or missing where the design needs one. A continuous plant's design takes one, design::fn(plant, kTs, ...); a discrete plant's takes none.");
    } else if constexpr (Status == invalid_parameter) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::invalid_parameter: a scalar input is outside its domain, or a limit is not a box.");
    } else if constexpr (Status == not_at_rest) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::not_at_rest: its plant is a linearization at a point where the model does not rest, f(x_op, u_op) is not 0 (LinearizationResult::drift), and a law about it would hold a point the plant leaves. Linearize at the point design::trim finds, design::linearize(f, h, design::trim(f, h, ...).operating_point). Where terms of f that cancel at the point round past the bound, give linearize the drift you take for rest, design::RestTolerance{.drift = {...}}.");
    } else if constexpr (Status == output_offset) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::output_offset: its plant is a linearization without an OperatingPoint, at the origin and about no point, whose output there, h(0, 0), is not 0 (LinearizationResult::reads_zero): a law about no point reads y as it is and would take that offset for a deviation. Name the origin as the point: design::linearize(f, h, design::OperatingPoint{}).");
    } else {
        static_assert(Success, "Law<kRes, T>: kRes failed.");
    }
    return true;
}

/**
 * @brief Whether the Law of the design @p Res runs, for a runtime that keeps the design's data in
 *        members (MPC, MHE): a `constexpr` design only when it succeeded (a failed one does not
 *        compile, and the error names its status), one initialized at start-up always (valid()
 *        reports it).
 */
template<const auto& Res>
[[nodiscard]] consteval bool member_law_runs() {
    if constexpr (constant_design<Res>) {
        return constant_design_runs<Res.success, Res.status>();
    } else {
        return true;
    }
}

/**
 * @brief Whether the design @p Res a Law is declared with runs: a `constexpr` one that failed, or
 *        has a Ts that is not positive, does not compile, and the error names its status; one
 *        initialized at start-up is checked by its runtime, at run time.
 */
template<const auto& Res>
[[nodiscard]] consteval bool constant_design_checked() {
    if constexpr (!constant_design<Res>) {
        return true;
    } else if constexpr (requires { Res.Ts; }) {
        return constant_design_runs<Res.success, Res.status, (Res.Ts > 0)>();
    } else {
        return constant_design_runs<Res.success, Res.status>();
    }
}

/**
 * @brief Law<kRes, T> of a `constexpr` design, its base: @p Base, the family's runtime reading its
 *        gains and limits from constants of the type, built from @p Res, with nothing assigned to it
 *
 * @p Base takes its gains from the family's constant gain source (detail::ConstantPIDGains,
 * ConstantPRGains, …, and for the matrix families the design's nonzeros as constants,
 * detail::ConstantGains, ConstantObserver, ConstantEso: detail::ConstantMasked): they take no RAM,
 * sit in flash and fold into the tick, and its set_gains is absent because there is nothing to set.
 * So are its limits, read with limits() and with no set_limits (an MPC's, whose QP data are
 * members, excepted). Its memory is members. The design's checks are Law<kRes, T>'s own, which
 * derives from it, so a failed design does not compile.
 */
template<const auto& Res, typename Base>
struct ConstantLaw : Base {
    /** @brief The design's law: its gains and limits the type's, its memory members. */
    constexpr ConstantLaw() : Base{Res} {}

    /** @brief There is nothing to replace: the gains and the limits are in the type. */
    template<typename Other>
        requires(!damp::is_base_of_v<ConstantLaw, damp::remove_cvref_t<Other>>)
    constexpr ConstantLaw& operator=(const Other& other) {
        static_assert(
            sizeof(Other) == 0,
            "This Law<kRes, T> holds its gains and limits as constants of the type, so there is nothing to replace. Law<kRes, T>::Tunable holds them as members and "
            "retunes them with set_gains and set_limits; a member a redesign assigns is Law<kRes, T>::Dense law{kRes.as<T>()};"
        );
        static_cast<void>(other);
        return *this;
    }
};

/**
 * @brief Law<kRes, T> of a design made at start-up: refused where it is constructed, with a message
 *        that names `::Dense`, the runtime such a design runs as
 *
 * A design initialized when the program starts has no structure and no constants to fold, so the
 * Law, constant by default, has nothing to be: `Law<kRes, T>::Dense law{kRes.as<T>()};` deploys it.
 * The type itself forms, so `::Dense` (and an observer's `::Recursive`) can be named from it.
 *
 * @tparam Res     The design, initialized at start-up
 * @tparam Runtime The family's runtime on dense members, the design's `::Dense`
 */
template<const auto& Res, typename Runtime>
struct StartUpLaw {
    using Dense = Runtime; ///< The runtime a design made at start-up runs as: `Law<kRes, T>::Dense law{kRes.as<T>()};`

    /** @brief Refused: a design made at start-up deploys as its runtime, `::Dense`. */
    template<typename Unused = void>
    constexpr StartUpLaw() {
        static_assert(
            sizeof(Unused*) == 0,
            "Law<kRes, T>: kRes is initialized at start-up, so it has no structure or constants to fold into a Law. Deploy it as its runtime: "
            "Law<kRes, T>::Dense law{kRes.as<T>()};, or make kRes constexpr."
        );
    }
};

/**
 * @brief Law<kRes, T>::Tunable of a `constexpr` design: @p Base, the family's runtime on the
 *        design's structure with its values as members, built from @p Res, with nothing assigned to it
 *
 * @p Base holds what its design has (the terms, the nonzeros, the limits it gives) as members:
 * set_gains and set_limits retune them within that structure, and refuse a gain or a limit that
 * needs what the design left out. The design's checks are those of Law<kRes, T>, which naming
 * `Law<kRes, T>::Tunable` instantiates first, so a failed design does not compile.
 */
template<const auto& Res, typename Base>
struct TunableLaw : Base {
    /** @brief The design's law: its structure the type's, its gains, limits and memory members. */
    constexpr TunableLaw() : Base{Res} {}

    /** @brief Nothing replaces the design's structure: new gains are a set_gains, new limits a set_limits. */
    template<typename Other>
        requires(!damp::is_same_v<damp::remove_cvref_t<Other>, TunableLaw>)
    constexpr TunableLaw& operator=(const Other& other) {
        static_assert(
            sizeof(Other) == 0,
            "This is Law<kRes, T>::Tunable, on the design's structure: retune it with set_gains and set_limits, which keep it. A member a redesign assigns, or one "
            "that needs a term, a nonzero or a limit the design does not have, is Law<kRes, T>::Dense law{kRes.as<T>()};"
        );
        static_cast<void>(other);
        return *this;
    }
};

} // namespace detail

} // namespace damp
