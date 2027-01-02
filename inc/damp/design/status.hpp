// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file status.hpp
 * @brief Says why a design failed: the status every design result carries.
 *
 * A design result keeps `bool success` (so `static_assert(res.success)` reads plainly) and
 * adds `DesignStatus status`, which says what to change when it is false. Both are set in
 * one place, detail::set_status, so they cannot disagree: `success == (status == ok)`.
 *
 * ok means this design's own checks passed: finite inputs, weights, solver convergence, and,
 * where the design runs one, a closed-loop pole test (Hurwitz or Schur). It is not a
 * robustness certificate. The Riccati residual lives on RiccatiResidual, not as a separate
 * status: a small residual is necessary, not sufficient, for a usable gain.
 */


#include "damp/backend.hpp"

namespace damp {
namespace design {

/**
 * @brief Why a design failed, one value per cause class (not per code branch)
 *
 * Estimator designs solve the dual Riccati equation, so a dual that cannot be stabilized is
 * reported as `not_detectable`: (A, C) is what to change.
 */
enum class [[nodiscard]] DesignStatus : uint8_t {
    /** @brief The design passed its checks. They say nothing of its margins, unless a Require asked for them. */
    ok = 0,
    /** @brief No input reaches an unstable mode of the plant (A and B), or the loop that came out is unstable. */
    not_stabilizable,
    /** @brief No reading shows an unstable mode of the plant (A and C), or the disturbance that a disturbance model adds to it. */
    not_detectable,
    /**
     * @brief The design's iteration ran to its limit, or a number passed the range of the scalar type, as an unstable mode sampled
     *        over a long period does.
     */
    not_converged,
    /**
     * @brief A matrix that the design divides by is singular: two inputs that do the same, an R + BᵀSB or an innovation covariance
     *        without an inverse, or a target with no one steady state.
     */
    singular,
    /**
     * @brief A weight or a noise that cannot be one: not symmetric, not finite, a Q that is not positive semidefinite, or an R or an
     *        integrator's Q that is not positive definite. Or a mode on the stability boundary, such as an integrator, that Q does not weight.
     */
    bad_weights,
    /** @brief The poles asked for cannot be placed on this plant, or rounding moves the loop's poles away from them. */
    not_placeable,
    /**
     * @brief A Ts that is not finite and positive, one given for a plant that is discrete already, or a continuous plant without one where the design needs it.
     *        Empty braces in its place, fn(plant, {}, …), are a Ts of 0.
     */
    invalid_sample_time,
    /**
     * @brief A number out of its range: a cutoff past half the sample rate, a gain, a time constant, a damping ratio, or a bandwidth that is not
     *        positive, or a limit whose lower end is above its upper one or that no command meets.
     */
    invalid_parameter,
    /**
     * @brief A list of indices (TrackedOutputs, InnerOutputs, OuterOutputs, DrivenReferences,
     *        FixedStates, FixedInputs, the .states or .outputs of a limit, an .outputs, an
     *        IntegralAction's .paired_inputs) holds an index past what it indexes or one twice; an
     *        IntegralAction's or a disturbance model's .outputs lists an output a TrackedOutputs
     *        beside it does not, both list the same one, or an IntegralAction lists every tracked
     *        output in another order; an MPC's TrackedOutputs lists every output in another order
     *        than the plant's; an IntegralAction pairs an integrator with an input it does not
     *        move.
     */
    bad_index_lists,
    /**
     * @brief The plant is a linearization whose point is not an equilibrium of its model,
     *        ẋ = f(x_op, u_op) ≠ 0 (LinearizationResult::drift): a law or a filter about it would
     *        hold a point the plant leaves. design::trim finds a point at rest.
     */
    not_at_rest,
    /**
     * @brief The plant is a linearization about no point (no OperatingPoint, so at the origin)
     *        whose output there, h(0, 0), is not 0 (LinearizationResult::reads_zero): a law about
     *        no point reads y as it is and would take that offset for a deviation. OperatingPoint{}
     *        names the origin as the point, and its law subtracts it.
     */
    output_offset,
    /**
     * @brief An entry of the model is NaN or ±Inf: A, B, C, D, G, or H, a transfer function's
     *        coefficient, a ZPK's root or gain, a disturbance model's B_d or C_d, a measured
     *        disturbance's B_d, or a nonlinear model's f, h, or Jacobian at the point.
     */
    non_finite_model,
    /**
     * @brief The loop misses a margin its design::Require asks for: the gain, phase, or delay margin,
     *        the peak sensitivity Ms, or the disk margin, at the plant's inputs (the result's margins
     *        say which). Or the inner loop of a cascade is not as many times faster than the outer one as its
     *        design::Separation asks for (the result's separation says how many).
     */
    margins_not_met,
    /**
     * @brief The designs of a schedule (design::schedule) differ in more than their gains: their
     *        sample period, their limits, the outputs y_ref holds or their integrators read, or an MPC's bounded
     *        outputs and states or its integer inputs. ScheduleResult::failed_point names the first that differs from point 0.
     */
    not_schedulable,
    /**
     * @brief A filter does not fit its place in the loop: it is not stable, or its gain at DC is not 1
     *        ahead of a law (design::prefilter), where it would scale the setpoint, or not above 0 after
     *        one (design::series), where a constant command would not reach the plant, or it is a
     *        design::MeasurementFilter that blocks DC or leads, which no dead time stands for on an FOPDT.
     */
    bad_filter,
};

} // namespace design

namespace detail {

/** @brief Set a design result's status and success together: success == (status == ok). */
template<typename Result>
constexpr Result& set_status(Result& result, design::DesignStatus status) {
    result.status = status;
    result.success = (status == design::DesignStatus::ok);
    return result;
}

/** @brief A result of type @p Result refused with @p status. */
template<typename Result>
[[nodiscard]] constexpr Result refused(design::DesignStatus status) {
    Result result{};
    set_status(result, status);
    return result;
}

/** @brief The estimator's dual Riccati status: a dual that cannot be stabilized is an undetectable (A, C). */
constexpr design::DesignStatus dual_status(design::DesignStatus status) {
    return status == design::DesignStatus::not_stabilizable ? design::DesignStatus::not_detectable : status;
}

} // namespace detail

/**
 * @brief The status helpers under the designs' own detail, which their code calls: refused,
 *        set_status, and dual_status read `detail::refused<R>(status)` in design and
 *        `refused<R>(status)` in design::detail, as in damp::detail.
 */
namespace design::detail {

using ::damp::detail::dual_status;
using ::damp::detail::refused;
using ::damp::detail::set_status;

/**
 * @brief The status of a design whose checks are its sample time and its parameters:
 *        invalid_sample_time when the sample time fails, else invalid_parameter when a parameter
 *        does, else ok
 */
constexpr DesignStatus checked_status(bool sample_time_ok, bool parameters_ok) {
    if (!sample_time_ok) {
        return DesignStatus::invalid_sample_time;
    }
    return parameters_ok ? DesignStatus::ok : DesignStatus::invalid_parameter;
}

} // namespace design::detail

namespace detail {

/**
 * @brief One refusal per DesignStatus, so a refused constant-evaluated law names its cause
 *
 * None is constexpr: reached under constant evaluation (`static constinit LQR law{res};` on a
 * failed design), the call is the compile error, and the compiler's "call to non-constexpr
 * function" line carries the function's name, e.g. design_refused::not_stabilizable(). Its note
 * quotes the line that declares it, so a comment there prints too. At run time each does nothing,
 * as refuse_failed_design() does: Damp never faults.
 */
namespace design_refused {

/** @brief Refused: (A, B) cannot be stabilized, or the closed-loop certificate failed. */
inline void not_stabilizable() noexcept {
    refuse_failed_design();
}

/** @brief Refused: (A, C) cannot be detected. */
inline void not_detectable() noexcept {
    refuse_failed_design();
}

/**
 * @brief Refused: an iteration cap was reached, the Schur form did not isolate the stable subspace,
 *        or the result overflowed the range of T.
 */
inline void not_converged() noexcept {
    refuse_failed_design();
}

/** @brief Refused: the plant or the numerics are singular. */
inline void singular() noexcept {
    refuse_failed_design();
}

/** @brief Refused: the weights are inconsistent (Q / R not symmetric, Q not PSD, R not PD, …), or one is not finite. */
inline void bad_weights() noexcept {
    refuse_failed_design();
}

/** @brief Refused: pole placement cannot assign the requested spectrum. */
inline void not_placeable() noexcept {
    refuse_failed_design();
}

/**
 * @brief Refused: Ts ≤ 0 or non-finite, a Ts for a discrete plant, or a continuous design for a discrete runtime.
 *
 * Plain braces in the second argument are the sample time: fn(plant, {}, spec) is the sampled
 * form with Ts = 0, whichever plant it is given. A discrete plant's design takes no Ts,
 * fn(plant, spec, options…); a continuous plant's takes one above 0, fn(plant, Ts, spec, options…).
 */
inline void invalid_sample_time() noexcept { // a continuous plant takes a Ts above 0, fn(plant, kTs, spec, opts...), and a discrete one takes none
    refuse_failed_design();
}

/** @brief Refused: a scalar design input outside its domain. */
inline void invalid_parameter() noexcept {
    refuse_failed_design();
}

/**
 * @brief Refused: a list of indices holds one past what it indexes or one twice, or two lists do not share out the tracked outputs.
 *
 * A TrackedOutputs, InnerOutputs, OuterOutputs, DrivenReferences, FixedStates, FixedInputs, a limit's .states or
 * .outputs, an .outputs, and an IntegralAction's .paired_inputs each list indices into the plant's
 * outputs, states, or inputs. Beside a TrackedOutputs each of the .outputs of an IntegralAction and of a
 * disturbance model lists outputs the TrackedOutputs beside it lists (every output without one), none
 * listed by both, and an IntegralAction that integrates every tracked output lists them in the
 * TrackedOutputs' order, or leaves .outputs out. An IntegralAction pairs each integrator with an input it
 * moves.
 */
inline void bad_index_lists() noexcept {
    refuse_failed_design();
}

/**
 * @brief Refused: the plant is a linearization at a point that is not an equilibrium of its model.
 *
 * ẋ = f(x_op, u_op) is not 0 there (LinearizationResult::drift), and a law or a filter about the
 * point would treat it as a rest point. Find one with design::trim and linearize there, give
 * linearize a RestTolerance where terms of f that cancel at the point round past the bound, or give
 * the Jacobians as a StateSpace with an OperatingPoint option, which states that the model is the
 * deviation's about that point.
 */
inline void not_at_rest() noexcept {
    refuse_failed_design();
}

/**
 * @brief Refused: the plant is a linearization about no point whose output at the origin is not 0.
 *
 * Without an OperatingPoint, design::linearize is at the origin and about no point, and the law
 * reads y as it is: an output h(0, 0) that is not 0 there (LinearizationResult::reads_zero), a
 * sensor's bias or an accelerometer's g·cos θ, would be taken for a deviation. `OperatingPoint{}`
 * linearizes about the origin as a point, and its law subtracts that output.
 */
inline void output_offset() noexcept {
    refuse_failed_design();
}

/** @brief Refused: an entry of the model is NaN or ±Inf (A, B, C, D, G, H, a disturbance's channels, or a nonlinear model at the point). */
inline void non_finite_model() noexcept {
    refuse_failed_design();
}

/**
 * @brief Refused: the loop misses a margin its Require asks for, or a cascade the ratio of its Separation.
 *
 * The design's result carries the margins it found (its `margins`): retune for more margin, or
 * relax the Require, then check the margins again on the plant the law runs on. A cascade's carries the ratio of
 * its loops' bandwidths (its `separation`): slow the outer loop, or speed up the inner one.
 */
inline void margins_not_met() noexcept {
    refuse_failed_design();
}

/** @brief Refused: the designs of a schedule differ in more than their gains (sample period, limits, the outputs held or integrated, or what an MPC's options list). */
inline void not_schedulable() noexcept {
    refuse_failed_design();
}

/** @brief Refused: a filter is not stable, or its gain at DC is not 1 ahead of a law, where it would scale the setpoint, or not above 0 after one, or a MeasurementFilter blocks DC or leads. */
inline void bad_filter() noexcept {
    refuse_failed_design();
}

} // namespace design_refused

/**
 * @brief Refuse a failed design under constant evaluation, naming @p status in the compile error
 *
 * Dispatches to the design_refused function of @p status. A status of ok (a refusal for a
 * reason the status does not carry) takes the generic refuse_failed_design().
 */
constexpr void refuse_failed_design(design::DesignStatus status) noexcept {
    switch (status) {
        case design::DesignStatus::not_stabilizable:
            design_refused::not_stabilizable();
            return;
        case design::DesignStatus::not_detectable:
            design_refused::not_detectable();
            return;
        case design::DesignStatus::not_converged:
            design_refused::not_converged();
            return;
        case design::DesignStatus::singular:
            design_refused::singular();
            return;
        case design::DesignStatus::bad_weights:
            design_refused::bad_weights();
            return;
        case design::DesignStatus::not_placeable:
            design_refused::not_placeable();
            return;
        case design::DesignStatus::invalid_sample_time:
            design_refused::invalid_sample_time();
            return;
        case design::DesignStatus::invalid_parameter:
            design_refused::invalid_parameter();
            return;
        case design::DesignStatus::bad_index_lists:
            design_refused::bad_index_lists();
            return;
        case design::DesignStatus::not_at_rest:
            design_refused::not_at_rest();
            return;
        case design::DesignStatus::output_offset:
            design_refused::output_offset();
            return;
        case design::DesignStatus::non_finite_model:
            design_refused::non_finite_model();
            return;
        case design::DesignStatus::margins_not_met:
            design_refused::margins_not_met();
            return;
        case design::DesignStatus::not_schedulable:
            design_refused::not_schedulable();
            return;
        case design::DesignStatus::bad_filter:
            design_refused::bad_filter();
            return;
        case design::DesignStatus::ok:
        default:
            refuse_failed_design(); // inside the switch: a trailing call would make every path non-constant
            return;
    }
}

/**
 * @brief Whether a runtime built from a design result runs: the result's @p success. A failed
 *        design does not compile where the runtime is constant-evaluated, the error naming
 *        @p status; at run time the runtime is not valid().
 */
[[nodiscard]] constexpr bool design_runs(bool success, design::DesignStatus status) noexcept {
    if (!success && damp::is_constant_evaluated()) {
        refuse_failed_design(status); // constant-evaluated (constinit / constexpr): a failed design does not compile
    }
    return success;
}

/**
 * @brief The same for a runtime that holds the design's numbers in its own scalar and storage:
 *        whether the design succeeded and they were @p taken, checked as the runtime's set_gains
 *        checks them (a double that overflows a float, more taps than it has room for). Ones that
 *        were not are refused as invalid_parameter.
 */
[[nodiscard]] constexpr bool design_runs(bool success, design::DesignStatus status, bool taken) noexcept {
    return design_runs(success, status) && design_runs(taken, design::DesignStatus::invalid_parameter);
}

} // namespace detail
} // namespace damp
