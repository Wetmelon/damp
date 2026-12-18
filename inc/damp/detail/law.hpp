// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/law.hpp"

/**
 * @file law.hpp
 * @brief What Law<kRes, T> is built from, for every family: the optional members (maybe, Off), the
 *        validity flag, the design a Law runs (design_t, design_for), and the Law on constants, on
 *        members, and of a design made at start-up. Law itself is damp/law.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/matrix/colvec.hpp"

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
    held_outputs,          ///< MPC's map from the reference to the target's outputs (every output held: y_ref is the QP's reference; none for a regulator)
    mpc_target,            ///< MPC's steady-state target (a regulator without a disturbance: x = 0, u = 0)
    mpc_target_r,          ///< MPC's target per unit y_ref (a regulator: no y_ref)
    held_measured,         ///< The measured disturbance a filter's next predict holds (no filter, or no MeasuredDisturbance)
    actuator_rate,         ///< A law's move limit (no ActuatorRateLimits): StateFeedbackCore's, the MPC's move box
    held_command,          ///< StateFeedbackCore's base of the move limit on a law that keeps no applied record (no ActuatorRateLimits, or a record kept)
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
    siso_actuator,         ///< SisoCommand's box on u (a design without an ActuatorLimits)
    siso_actuator_rate,    ///< SisoCommand's box on u's rate (a design without an ActuatorRateLimits)
    siso_move_base,        ///< SisoCommand's base of the next move (no move limit held)
    pid_integral_limit,    ///< PIDIntegral's limits (a design without AntiWindup::limits)
    pid_period,            ///< PIDController's last period (no back-calculation to charge it)
    pr_resonant_limit,     ///< PRController's resonant limits (a design without AntiWindup::limits)
    actuator_limit,        ///< StateFeedbackCore's box on u (a design without an ActuatorLimits)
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
    filter_point,          ///< ObserverResult::operating_point (a design about no point)
    observer_point,        ///< FixedGainObserver's operating point (a design about no point)
    kalman_point,          ///< KalmanFilter's operating point (a design about no point)
    design_point,          ///< StateFeedbackResult::operating_point (a design about no point)
    design_point_map,      ///< StateFeedbackResult::reference_map (no point, or a reference with no offset at it)
    design_integrated,     ///< StateFeedbackResult::integrated_entries (no integrators, or one per reference)
    law_integrated,        ///< StateFeedbackCore's entries of y_ref the integrators read (no integrators, or one per reference)
    law_point,             ///< StateFeedbackCore's operating point (a design about no point)
    law_point_x,           ///< StateFeedbackCore's x_op (a filter holds it)
    law_point_z,           ///< StateFeedbackCore's feedforward reference at the point (no integrators beside a target)
    law_point_r,           ///< StateFeedbackCore's y_ref at the point (a reference with no offset there)
    law_point_map,         ///< StateFeedbackCore's map of y for y_ref at the point (none to move: a `constexpr` design's Law)
    target_offset,         ///< A steady-state target's [x_t; u_t] at the operating point (a target about no point)
    target_reference,      ///< A steady-state target's y_ref at the operating point (no point, no y_ref, or no disturbance to anchor a filter under)
    inverse_offset,        ///< A model inverse's offset about an operating point (an inverse about no point): StateFeedforward's u*, OutputInverse's x*
    inverse_tracked,       ///< OutputInverseResult::tracked_outputs (an inverse about no point)
    inverse_input_offset,  ///< OutputInverse's u* at y* = 0 about an operating point (an inverse about no point)
    mpc_point,             ///< MPCResult::operating_point and MPC's (a design about no point)
    mpc_point_map,         ///< MPCResult::reference_map and MPC's (no point, or a regulator: no y_ref)
    mhe_point,             ///< MHEResult::operating_point and MHE's (a design about no point)
    mhe_hessian,           ///< MHE's Hessian (the default solver, which runs on the factor of its blocks)
    estimate_limit,        ///< A scalar estimator's box on its estimate (DOBGainSet, ClassicalDOBGainSet, RLSGainSet: a design without one)
    biquad_input,          ///< Biquad's x[n−2] (a `constexpr` design's Law whose b₂ is 0)
    biquad_output,         ///< Biquad's y[n−2] (a `constexpr` design's Law whose a₂ is 0)
    sogi_washout,          ///< QuadratureGenerator's washout state (a generator that keeps the DC offset)
    mahony_integral,       ///< MahonyFilter's integral of the error (a design with Ki = 0)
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
 * @brief set_gains(res) of a runtime that set_gains(g) retunes: the gains of @p design, in the
 *        runtime's scalar, with its memory and its limits kept
 *
 * A runtime that is not valid() has neither to keep: it starts on the design, as one built from it.
 * @return false, nothing changed, for a failed design, one set_gains(g) refuses, or one for another
 *         sample_time() than a running one's, where the design has a period
 */
template<typename Runtime, typename Result>
[[nodiscard]] constexpr bool install_redesign(Runtime& runtime, const Result& design) {
    if (!design.success) {
        return false;
    }
    if (!runtime.valid()) {
        const Runtime started{design};
        if (!started.valid()) {
            return false;
        }
        runtime = started;
        return true;
    }
    if constexpr (requires { design.Ts; }) {
        if (design.Ts != runtime.sample_time()) {
            return false;
        }
    }
    return runtime.set_gains(design.gains);
}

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

/** @brief The design of type @p D known by its type alone, as an object to name where a family takes a design: what a design made at start-up gives, whose values no type can hold. */
template<typename D>
struct DesignType {};

/** @brief The one object of it. */
template<typename D>
inline constexpr DesignType<D> design_type{};

/** @brief The type of a design object: its own. */
template<typename R>
struct design_type_of {
    using type = R; ///< The type
};

/** @brief A DesignType's: the design it stands for. */
template<typename D>
struct design_type_of<DesignType<D>> {
    using type = D; ///< The type
};

/** @brief The type of the design @p Res that a Law runs, without its const: the result type its runtime is looked up by. */
template<const auto& Res>
using design_t = design_type_of<damp::remove_cvref_t<decltype(Res)>>::type;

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
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::bad_weights: a weight is not symmetric, Q is not positive semidefinite or R positive definite, or a model or noise entry is not finite.");
    } else if constexpr (Status == not_placeable) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::not_placeable: pole placement cannot assign the poles given.");
    } else if constexpr (Status == invalid_sample_time) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::invalid_sample_time: Ts is 0 or not finite, given with a discrete plant, or missing where the design needs one. A continuous plant's design takes one, design::fn(plant, kTs, ...); a discrete plant's takes none.");
    } else if constexpr (Status == invalid_parameter) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::invalid_parameter: a scalar input is outside its domain, or a limit is not a box.");
    } else if constexpr (Status == bad_output_lists) {
        static_assert(Success, "Law<kRes, T>: kRes failed, DesignStatus::bad_output_lists: a TrackedOutputs or an .outputs lists an output the plant does not have, or one twice, an IntegralAction's or a disturbance model's .outputs lists an output the TrackedOutputs does not, or both list the same one. Each lists its own share of the tracked outputs: TrackedOutputs{{0, 1}}, IntegralAction{.Q = ..., .outputs = {0}}, InputDisturbance{{1}}. An IntegralAction on every tracked output follows the TrackedOutputs' order, or leaves .outputs out.");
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
    } else if constexpr (requires { Res.sys.Ts; }) { // a filter's, whose model holds it
        return constant_design_runs<Res.success, Res.status, (Res.sys.Ts > 0)>();
    } else {
        return constant_design_runs<Res.success, Res.status>();
    }
}

/**
 * @brief The design @p D without the rows of the limits it leaves out, `of(res)`: specialized by the
 *        results whose Law holds no row for them (an MPC's and an MHE's). One that bounds what the
 *        rows hold is refused, so a limit never leaves with its rows.
 */
template<typename D>
struct WithoutUnboundedRows;

/**
 * @brief The design @p res as its runtime @p Base takes it: itself, in the runtime's scalar @p T
 *        where that is what it is built from (an MPC), or that without the rows of the limits it
 *        leaves out, where the runtime holds none (an MPC's or an MHE's Law)
 */
template<typename Base, typename T, typename D>
[[nodiscard]] constexpr decltype(auto) design_for(const D& res) {
    if constexpr (damp::is_constructible_v<Base, const D&>) {
        return (res);
    } else if constexpr (damp::is_constructible_v<Base, decltype(res.template as<T>())>) {
        return res.template as<T>();
    } else {
        const auto scaled = res.template as<T>();
        return WithoutUnboundedRows<damp::remove_cvref_t<decltype(scaled)>>::of(scaled);
    }
}

/**
 * @brief Law<kRes, T> of a `constexpr` design, its base: @p Base, the family's runtime reading its
 *        gains and limits from constants of the type, built from @p Res, with nothing assigned to it
 *
 * @p Base reads its gains from the family's store on constants (ConstantGainSet, or for the matrix
 * families the design's nonzeros, ConstantMasked): they take no RAM, sit in flash and fold into the
 * tick, and its set_gains is absent because there is nothing to set. So are its limits, read with
 * limits() and with no set_limits (an MPC's, whose QP data are members, excepted). Its memory is
 * members. The design's checks are Law<kRes, T>'s own, which derives from it, so a failed design
 * does not compile.
 */
template<const auto& Res, typename Base, typename T>
struct ConstantLaw : Base {
    /** @brief The design's law: its gains and limits the type's, its memory members. */
    constexpr ConstantLaw() : Base{design_for<Base, T>(Res)} {}

    /** @brief There is nothing to replace: the gains and the limits are in the type. */
    template<typename Other>
        requires(!damp::is_base_of_v<ConstantLaw, damp::remove_cvref_t<Other>>)
    constexpr ConstantLaw& operator=(const Other& other) {
        static_assert(
            sizeof(Other) == 0,
            "This Law<kRes, T> holds its gains and limits as constants of the type, so there is nothing to replace. Law<kRes, T>::Tunable holds them as members and "
            "retunes them with set_gains and set_limits (an MPC's filter through its estimator); a member a redesign assigns is Law<kRes, T>::Dense law{kRes.as<T>()};"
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
 * `Law<kRes, T>::Tunable` instantiates first, so a failed design does not compile. @p Extras are
 * the family's names beside the runtime's (law_extras).
 */
template<const auto& Res, typename Base, typename T, typename Extras>
struct TunableLaw : Base, Extras {
    /** @brief The design's law: its structure the type's, its gains, limits and memory members. */
    constexpr TunableLaw() : Base{design_for<Base, T>(Res)} {}

    /** @brief Nothing replaces the design's structure: new gains are a set_gains, new limits a set_limits. */
    template<typename Other>
        requires(!damp::is_same_v<damp::remove_cvref_t<Other>, TunableLaw>)
    constexpr TunableLaw& operator=(const Other& other) {
        static_assert(
            sizeof(Other) == 0,
            "This is Law<kRes, T>::Tunable, on the design's structure: retune it with set_gains and set_limits (an MPC's filter through its estimator), which keep it. A member a redesign assigns, or one "
            "that needs a term, a nonzero or a limit the design does not have, is Law<kRes, T>::Dense law{kRes.as<T>()};"
        );
        static_cast<void>(other);
        return *this;
    }
};

} // namespace detail

namespace design {
namespace detail {

/** @brief A design result holds an optional feature as a runtime does: maybe<present, Feature, OffSlot::…>. */
using ::damp::detail::maybe;
using ::damp::detail::OffSlot;
using ::damp::detail::stacked;

} // namespace detail
} // namespace design
} // namespace damp
