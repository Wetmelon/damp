// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file nmpc.hpp
 * @brief Designs and runs nonlinear MPC, a model predictive controller on the plant's nonlinear
 *        equations: design::nmpc → design::NMPCResult → NMPC.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/controllers/detail/state_feedback_design.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/nmpc_shape.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/bryson_weights.hpp"  // IWYU pragma: export
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/linearization.hpp" // IWYU pragma: export
#include "damp/design/lqr_cost.hpp"      // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/qp_types.hpp"     // IWYU pragma: export
#include "damp/design/state_limits.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"        // IWYU pragma: export
#include "damp/systems/operating_point.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/** @brief The limits of a nonlinear MPC, as it holds them: on u, on u's rate per second, and on the states that its StateLimits lists. */
template<NMPCShape S, typename T>
struct NMPCLimits {
    Bounds<S.nu, T>  actuator{};      ///< On the command (ActuatorLimits)
    Bounds<S.ndu, T> actuator_rate{}; ///< On the command's rate (ActuatorRateLimits)
    Bounds<S.nxc, T> state{};         ///< On the listed states (StateLimits)

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid() && state.valid(); }

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr NMPCLimits<S, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief The kinds of limits a nonlinear MPC takes at run time, its design's. */
using nmpc_limit_kinds = option_set<design::kind::ActuatorLimits, design::kind::ActuatorRateLimits, design::kind::StateLimits>;

/** @brief The price of the soft limits' slack, design::mpc's default. */
inline constexpr double kNMPCSlackWeight = 1e5;

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::NMPCLimits;

/** @brief The options design::nmpc takes. */
using nmpc_options = option_set<
    kind::OperatingPoint, kind::ActuatorLimits, kind::ActuatorRateLimits, kind::StateLimits, kind::QPIterations, kind::RestTolerance>;

/** @brief Whether @p Spec is a cost that design::nmpc takes: an LQRCost, or BrysonWeights, which give one. Poles and a Gain say nothing of a plan. */
template<typename Spec>
inline constexpr bool nmpc_cost = is_lq_cost<Spec> || is_bryson<Spec>;

/** @brief Whether @p Opts names the point that a nonlinear MPC brings its plant to. */
template<typename... Opts>
inline constexpr bool nmpc_point_given = option_count<kind::OperatingPoint, Opts...> > 0;

} // namespace detail

/**
 * @struct NMPCResult
 * @brief Holds the design of a nonlinear MPC: the model, the cost of a step and of the plan's end, and the limits.
 *
 * @tparam F The model ẋ = f(x, u)
 * @tparam S The sizes (an NMPCShape)
 * @tparam T Scalar type
 */
template<typename F, NMPCShape S, typename T = double>
struct [[nodiscard]] NMPCResult {
    F                                model{};                                 ///< The model ẋ = f(x, u)
    LQRCost<S.nx, S.nu, T>           cost{};                                  ///< The cost of one step, the integral of the design's over a period at the operating point
    Matrix<S.nx, S.nx, T>            terminal{};                              ///< The cost of the plan's end, xᵀPx: what the LQR at the operating point pays from there on
    Matrix<S.nu, S.nx, T>            K{};                                     ///< That LQR's gain, which the law has near the point while no limit is active
    OperatingPoint<S.nx, S.nu, 0, T> operating_point{};                       ///< The point that the law brings the plant to, where it is given no reference
    detail::NMPCLimits<S, T>         limits{};                                ///< The limits
    damp::array<size_t, S.nxc>       limited_states{};                        ///< The states that the StateLimits lists
    Softness<S.nxc, T>               softness{};                              ///< How readily each of their ends gives way
    T                                Ts{0};                                   ///< Sample time [s]
    size_t                           max_iterations{0};                       ///< The QP's iterations per tick, at most
    bool                             success{false};                          ///< status == DesignStatus::ok
    DesignStatus                     status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the design in another scalar, with its model where that has an `as<U>()`. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        using Model = decltype(detail::member_as<T, U>(damp::declval<const F&>()));
        const NMPCResult<Model, S, damp::remove_const_t<U>> out = detail::convert<T, U>(*this);
        return out;
    }
};

namespace detail {

/** @brief The model linearized at the OperatingPoint among @p opts, with their RestTolerance where they have one. */
template<typename F, typename... Opts>
[[nodiscard]] constexpr auto nmpc_linearized(const F& model, const Opts&... opts) {
    if constexpr (option_count<kind::RestTolerance, Opts...> > 0) {
        return design::linearize(model, the<kind::OperatingPoint>(opts...), the<kind::RestTolerance>(opts...));
    } else {
        return design::linearize(model, the<kind::OperatingPoint>(opts...));
    }
}

/** @brief design::nmpc, once its call is checked. */
template<size_t NP, typename F, typename Cost, typename... Opts>
[[nodiscard]] constexpr auto nmpc_of(const F& model, double period, const Cost& cost, const Opts&... opts) {
    const auto lin = nmpc_linearized(model, opts...);
    const auto plant = lin.to_state_space();
    using Plant = damp::remove_cvref_t<decltype(plant)>;
    using T = Plant::scalar;
    constexpr size_t NX = Plant::states;
    constexpr size_t NU = Plant::inputs;
    constexpr size_t NXC = listed_by<kind::StateLimits, Opts...>;

    constexpr NMPCShape S{
        .nx = NX,
        .nu = NU,
        .np = NP,
        .nuc = (option_count<kind::ActuatorLimits, Opts...> > 0) ? NU : 0,
        .ndu = rate_limited_inputs<NU, Opts...>,
        .nxc = NXC
    };
    using Result = NMPCResult<F, S, T>;
    const auto refuse = [&model](DesignStatus status) {
        Result failed{.model = model};
        return set_status(failed, status);
    };

    const T    Ts = static_cast<T>(period);
    const auto lqr = design::state_feedback(lin, Ts, cost); // the law near the point, and what it pays from the plan's end on
    if (!lqr.success) {
        return refuse(lqr.status);
    }
    LQRCost<NX, NU, T> weights{};
    if constexpr (is_bryson<Cost>) {
        weights = bryson_cost<NX, NU>(cost, plant.C, plant.D).cost;
    } else {
        weights = damp::as<T>(cost);
    }
    const auto per_step = cost_per_step(plant.A, plant.B, weights.Q, weights.R, Ts, weights.N);
    if (!per_step || !mat::cholesky(per_step->R)) {
        return refuse(DesignStatus::bad_weights);
    }

    Result out{
        .model = model,
        .cost = *per_step,
        .terminal = lqr.S,
        .K = lqr.K,
        .operating_point = {.x = lin.operating_point.x, .u = lin.operating_point.u, .y = {}},
        .Ts = Ts,
        .max_iterations = 4 * NP * NU,
    };
    if constexpr (S.nuc > 0) {
        out.limits.actuator = actuator_limits_of<NU, T>(opts...);
    }
    if constexpr (S.ndu > 0) {
        out.limits.actuator_rate = actuator_rate_limits_of<NU, T>(opts...);
    }
    if constexpr (NXC > 0) {
        const auto limits = the<kind::StateLimits>(opts...);
        copy_states(out.limited_states, limits);
        out.limits.state = box_of<T>(limits.lower, limits.upper);
        out.softness = damp::as<T>(limits.softness);
        if (!indices_valid<NX>(out.limited_states)) {
            return refuse(DesignStatus::bad_index_lists);
        }
    }
    if constexpr (option_count<kind::QPIterations, Opts...> > 0) {
        out.max_iterations = the<kind::QPIterations>(opts...).max_iterations;
    }
    bool soft = true;
    for (size_t i = 0; i < NXC; ++i) {
        soft = soft && damp::finite_non_negative(out.softness.lower(i)) && damp::finite_non_negative(out.softness.upper(i));
    }
    if (!out.limits.valid() || !soft || out.max_iterations == 0) {
        return refuse(DesignStatus::invalid_parameter);
    }
    return set_status(out, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Designs a nonlinear MPC, which plans ahead on the plant's nonlinear equations, inside its limits, on every tick.
 *
 * Designs a model predictive controller for a plant that one linear model does not describe, such as a
 * pendulum that swings up, a vehicle, or a quadrotor that flips. On each tick the law predicts
 * the plant over the next NP periods from its equations @f$ \dot x = f(x, u) @f$, and finds the inputs that
 * bring it to its reference at the least cost without passing a limit. It applies the first of them.
 *
 * Its cost is an LQR's. Near the operating point, and while no limit is active, the law is
 * design::state_feedback's with the same cost. Give it the model, the sample time, that cost, the point to bring the plant to, and the limits.
 *
 * @code
 * // A cart with a pendulum on it: x = [position, speed, angle from upright, its rate], u = the force [N]
 * struct CartPole {
 *     template<typename T>
 *     constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<1, T>& u) const {
 *         constexpr T M{0.5}, l{0.3}, g{9.81}, m = static_cast<T>(0.2);
 *         const auto [s, c] = damp::sincos(x[2]);
 *         const T per_mass = T{1} / (M + (m * s * s));
 *         const T a = (u[0] + (m * s * ((l * x[3] * x[3]) - (g * c)))) * per_mass;
 *         return {x[1], a, x[3], ((g * s) - (a * c)) / l};
 *     }
 * };
 * constexpr double kTs = 0.03;
 * constexpr auto   kSwingUp = design::nmpc<40>( // 1.2 s ahead
 *     CartPole{}, kTs, design::LQRCost{.Q = diag(5.0, 0.1, 10.0, 0.1), .R = 0.05}, design::OperatingPoint{.x = {0.0, 0.0, 0.0, 0.0}, .u = 0.0},
 *     design::ActuatorLimits{.lower = -5.0, .upper = 5.0}, design::StateLimits{.states = {0}, .lower = -0.5, .upper = 0.5});
 *
 * static constinit Law<kSwingUp, float> law;
 * // each tick, from the measured or the estimated state: u = law.step(x);
 * @endcode
 *
 * @tparam NP   Prediction horizon [steps]. NP·Ts is how far ahead the law sees: long enough for the whole maneuver, or for its next part.
 * @param model The plant's equations ẋ = f(x, u): a struct with a `constexpr` call operator, or a lambda. The tick calls it in
 *              its own scalar, so its call operator is a template, or it has an `as<U>()`. With a `jacobian(x, u)` of its own, a `DynamicsJacobian`, the
 *              tick takes no differences.
 * @param Ts    Sample time [s]. The input is held over each period.
 * @param cost  The cost, as `design::state_feedback` takes it: an `LQRCost`, with the weights of the integral
 *              of xᵀQx + uᵀRu about the reference, or `BrysonWeights`.
 * @param opts  The `OperatingPoint` that the law brings the plant to, which every design needs, and the other options, in any
 *              order, at most one of each kind.
 * @return The design, a @ref NMPCResult. `Law<kRes, T>` and NMPC run it.
 *
 * @par Options
 * - `OperatingPoint`: a point where the plant can rest, in `.x` and `.u`. The law's reference where a tick
 *   gives none, and where the cost of the plan's end is computed.
 * - `ActuatorLimits`: hold all along the plan, and on every command.
 * - `ActuatorRateLimits`: the same, on the command's rate.
 * - `StateLimits`: hold all along the plan. They are soft by default: see `.softness`.
 * - `QPIterations`: 4 for each of the plan's NP·NU inputs when left out. A tick that runs out applies the best plan that it
 *   has, inside the limits on the command.
 * - `RestTolerance`: for a model that does not come to rest at the point within rounding.
 *
 * @par Errors
 * - `not_at_rest`: the model moves at the operating point.
 * - `bad_weights`: a weight that is not symmetric and positive semidefinite, or a cost that leaves an input free.
 * - `not_stabilizable`: the model at the operating point has an unstable mode that the input does not reach.
 * - `bad_index_lists`: a state that the model does not have, or one listed twice.
 * - `invalid_parameter`: a limit that is not a box, a `.softness` that is negative, or no iterations.
 * - `invalid_sample_time`: a `Ts` that is not finite and positive.
 *
 * @par Algorithm
 * A tick takes one Newton step of sequential quadratic programming, the real-time iteration of Diehl, Bock, and
 * Schlöder. The plan of the last tick, moved on by a period, is the guess. The Jacobians of the model's step, one step of the
 * classical Runge-Kutta method a period, are taken along it. They give a linear time-varying system for the correction of the plan.
 *
 * The correction is found in two parts. A Riccati recursion back along the plan gives the
 * answer without the limits, a feedback @f$ \delta u_k = -K_k\,\delta x_k - \kappa_k @f$ around the plan. What the limits add to it is the QP
 * @f[
 *   \min_w\; \tfrac12 \lVert w \rVert^2 \quad \text{s.t. the limits at } \delta u_k = -K_k\,\delta x_k - \kappa_k + L_k^{-\top} w_k ,
 * @f]
 * with @f$ L_k @f$ the Cholesky factor of the recursion's @f$ R + B_k^\top P_{k+1} B_k @f$. Its Hessian is the identity, and its
 * rows come from the closed loop, which is stable. So the tick keeps its digits in `float` on an unstable plant and over a long horizon, where
 * the Hessian of a QP on the inputs themselves loses them: it grows with the square of what the plant's fastest mode
 * does over the horizon. While no limit is active, @f$ w = 0 @f$ and the QP takes no iteration.
 *
 * The new plan is then what the model itself does under that feedback, with each input inside its limits. So every plan is a motion of the
 * model. Where the whole step would cost more than the last plan does when it goes on, a half, a quarter, or an eighth of it is taken, or none. So the
 * cost of the plan goes down from tick to tick, and the work of a tick stays bounded. Of 100 cart-poles at random states, this brings every one upright. A
 * Newton step without the two brings about half of them, as its plan runs away from what the equations can do.
 *
 * @note It finds a plan near the last one, not the best of all. Where two ways around lead to the reference, such as left and
 *       right of an obstacle, the first tick's plan decides, and it may stay on the longer one. Check a maneuver in simulation from every start that
 *       matters. The first plan starts from what the plant does under the LQR of the operating point, with its command inside the limits.
 *
 * @note Leave the actuators something to spare. A plan that takes all that they have leaves nothing for what the model leaves out, such as a
 *       friction, and a maneuver that only just works on the model may then fail each time.
 *
 * @note Compare with MATLAB®'s nlmpc and with acados' SQP_RTI.
 * @see "A real-time iteration scheme for nonlinear optimization in optimal feedback control" (Diehl, Bock & Schlöder, 2005),
 *      SIAM J. Control Optim. 43(5), https://doi.org/10.1137/S0363012902400713
 * @see "A Family of Iterative Gauss-Newton Shooting Methods for Nonlinear Optimal Control" (Giftthaler, Neunert, Stäuble, Buchli &
 *      Diehl, 2018), IEEE/RSJ IROS: the new plan from the model under the feedback
 * @see design::mpc, for a linear model
 */
template<size_t NP, typename F, typename TTs, typename Cost = detail::Unspelled, typename... Opts>
constexpr auto nmpc(F model, TTs Ts, const Cost& cost, const Opts&... opts) {
    detail::nmpc_options::check<Opts...>();
    detail::check_planned_states<Opts...>();
    static_assert(NP > 0, "design::nmpc<NP> plans NP steps ahead: one at least.");
    constexpr bool kObject = __is_class(F);
    static_assert(
        kObject,
        "design::nmpc takes its model as an object, whose type the law is made on: a struct with a constexpr operator()(x, u), or a lambda. Call a function from a "
        "lambda: [](const auto& x, const auto& u) { return plant(x, u); }."
    );
    constexpr bool kCost = detail::nmpc_cost<Cost>;
    static_assert(
        kCost,
        "design::nmpc's cost, after the model and Ts, is an LQR's: LQRCost{.Q = ..., .R = ...}, or BrysonWeights{.x_max = {...}, .u_max = {...}} with its weights "
        "from tolerances. Bare braces name none."
    );
    constexpr bool kPoint = detail::nmpc_point_given<Opts...>;
    static_assert(kPoint, "design::nmpc needs the point that it brings the plant to, where the model is at rest: OperatingPoint{.x = {...}, .u = {...}}.");
    if constexpr (!(NP > 0 && kObject && kCost && kPoint)) {
        return NMPCResult<F, NMPCShape{.nx = 1, .nu = 1, .np = 1}, double>{.model = model}; // the message says why: nothing further
    } else {
        return detail::nmpc_of<NP>(model, static_cast<double>(Ts), cost, opts...);
    }
}

} // namespace design

namespace detail {

/** @brief What an NMPC's ticks take: the state, and a planned trajectory; no y_ref and no measured disturbance. */
template<NMPCShape S, typename T>
using NMPCTickShape = TickShape<T, S.nu, S.nx, S.nx, 0, S.nx, TickParts::none, ColVec<0, T>>;

/** @brief Where an NMPC keeps its design: in the object, any value at run time. */
template<typename Design>
struct HeldNMPC {
    static constexpr bool constant = false; ///< The design is a member
    using Slot = HeldValue<Design>;         ///< It
};

/** @brief A `constexpr` design in the runtime's scalar. */
template<const auto& Res, typename T>
struct NMPCDesign {
    static constexpr auto design = damp::as<T>(Res); ///< The design
};

/** @brief A `constexpr` design's: constants of the type. */
template<const auto& Res, typename T>
struct ConstantNMPC {
    static constexpr bool constant = true;                 ///< The design is a constant of the type
    using Slot = TypeConstant<NMPCDesign<Res, T>::design>; ///< It
};


/**
 * @brief The Jacobians A = ∂x⁺/∂x and B = ∂x⁺/∂u of rk4_step: those of f at the step's four points, by the chain rule.
 *
 * The slope of the plan's cost is formed on them, so what they miss moves the plan off its optimum: one Jacobian of f held over the step would.
 */
template<size_t NX, size_t NU, typename T, typename F>
[[nodiscard]] constexpr DynamicsJacobian<NX, NU, T> rk4_jacobian(const F& f, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T Ts) {
    constexpr T                 rel = default_jacobian_step<T>();
    const T                     sixth = Ts * (T{1} / T{6});
    ColVec<NX, T>               at = x;
    DynamicsJacobian<NX, NU, T> J = dynamics_jacobian<NX, NU, T>(f, x, u, rel); // of this stage's ẋ, in the step's x and u
    DynamicsJacobian<NX, NU, T> out{.A = J.A * sixth, .B = J.B * sixth};
    for (size_t stage = 1; stage < 4; ++stage) {
        const T h = (stage == 3) ? Ts : Ts / T{2};
        const T weight = (stage == 3) ? sixth : T{2} * sixth;
        at = x + (f(at, u) * h);
        const DynamicsJacobian<NX, NU, T> there = dynamics_jacobian<NX, NU, T>(f, at, u, rel);
        J.B = ((there.A * J.B) * h) + there.B;
        J.A = ((there.A * J.A) * h) + there.A;
        out.A = out.A + (J.A * weight);
        out.B = out.B + (J.B * weight);
    }
    for (size_t i = 0; i < NX; ++i) {
        out.A(i, i) += T{1};
    }
    return out;
}

/** @brief L⁻¹ of the lower triangular @p L. */
template<size_t N, typename T>
constexpr Matrix<N, N, T> lower_inverse(const Matrix<N, N, T>& L) {
    Matrix<N, N, T> out{};
    for (size_t j = 0; j < N; ++j) {
        out(j, j) = T{1} / L(j, j);
        for (size_t i = j + 1; i < N; ++i) {
            T sum{0};
            for (size_t k = j; k < i; ++k) {
                sum += L(i, k) * out(k, j);
            }
            out(i, j) = -sum / L(i, i);
        }
    }
    return out;
}

} // namespace detail

/**
 * @brief Runs a nonlinear MPC, which plans ahead on the plant's nonlinear equations on every tick.
 *
 * Runs a design of `design::nmpc`, on the measured state or an estimate of it, such as an
 * `ExtendedKalmanFilter`'s on the same model:
 *
 * @code
 * // kSwingUp: as on design::nmpc's page
 * static constinit Law<kSwingUp, float> law;
 *
 * float tick(const ColVec<4, float>& x) {
 *     return law.step(x); // the force, inside its limits
 * }
 * @endcode
 *
 * `step(x)` is `predict()`, `update(x)`, and `control()`. Call them apart for the least delay from the reading to the command: `update` and `control` right after
 * the reading, and `predict` once the command is out. `predict` holds most of the work, the model along the plan, and `control` solves the QP.
 *
 * | Member | What it is |
 * | --- | --- |
 * | `step(x)` | one tick: the command that brings the plant to the operating point |
 * | `step(x_ref, u_ref, x)` | one tick toward @p x_ref, a state where the plant rests under @p u_ref |
 * | `step(x_ref, u_ref, x)` with a `StatePreview` and an `InputPreview` | one tick along a planned trajectory: the references now and at every step of the plan |
 * | `track(u, x)` | in place of `step` while another source drives the plant |
 * | `predict()`, `update(x)`, `control(…)` | the parts of a tick |
 * | `planned_states()`, `planned_inputs()` | the plan of the last tick, from now on |
 * | `last_iterations()`, `last_qp_status()` | what the last tick's QP took, and how it ended |
 *
 * A tick on a Cortex-M4F executes 0.23 million instructions for a cart-pole (4 states) over 10 steps, and 0.7 million over 40, where the worst one, after a
 * blow, takes 3.8 million: 23 ms at 168 MHz at the least. `-O3` halves the usual tick. Its stack is about as large as the law itself.
 *
 * The law's memory is its plan: NP·(NX² + 2·NX·NU + NU²) numbers for the model along it and the law about it, and (NP·NU)² or so for each kind of limit.
 *
 * @tparam S     The sizes (an NMPCShape)
 * @tparam F     The model ẋ = f(x, u), callable in T
 * @tparam T     Scalar type
 * @tparam Store Where the design lives: in the object (the default), or in the type, as `Law<kRes, T>` names it
 *
 * @see design::nmpc
 */
template<NMPCShape S, typename F, typename T = float, typename Store = detail::HeldNMPC<design::NMPCResult<F, S, T>>>
class NMPC : public detail::TickForms<NMPC<S, F, T, Store>, detail::NMPCTickShape<S, T>> {
    using Forms = detail::TickForms<NMPC, detail::NMPCTickShape<S, T>>; ///< The tick forms, shared with the LQ laws and MPC
    friend Forms;                                                       ///< tick_control, tick_step, and tick_track

    // the sizes
    static constexpr size_t NX = S.nx;
    static constexpr size_t NU = S.nu;
    static constexpr size_t NP = S.np;
    static constexpr size_t NXC = S.nxc;
    static constexpr size_t NV = S.variables();
    static constexpr size_t NR = S.rows() * NP; ///< Rows of the QP, those of one step after another: its inputs', their rates', and its states'

    static constexpr bool kLimited = NR > 0; ///< There is a QP

    static constexpr bool kCallable = Dynamics<F, NX, NU, T>;
    static_assert(
        kCallable,
        "The tick of a nonlinear MPC calls the model in its own scalar: write its call operator as a template, "
        "template<typename T> constexpr ColVec<NX, T> operator()(const ColVec<NX, T>& x, const ColVec<NU, T>& u) const, or give the model an as<U>()."
    );

    using Design = design::NMPCResult<F, S, T>;

public:
    using Command = Forms::Command; ///< The command: a number on a law with one input, else a ColVec
    using State = ColVec<NX, T>;    ///< A state
    using Input = ColVec<NU, T>;    ///< An input

    using StatePreview = damp::array<State, NP + 1>; ///< References of the state over the plan: now, and after each of its steps
    using InputPreview = damp::array<Input, NP>;     ///< References of the input over the plan, one for each step

    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and the tick returns 0, until a design is assigned or `set_gains` installs one. */
    constexpr NMPC() = default;

    /**
     * @brief Runs a design of `design::nmpc`.
     *
     * A failed design does not compile when it is constant-evaluated. At run time it leaves
     * `valid()` false. A `Law<kRes, T>` reads the design from its type instead.
     */
    constexpr NMPC(const Design& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if constexpr (!Store::constant) {
            if (result.success) {
                design_.set(result);
                valid_ = true;
            }
        }
    }

    /** @brief Returns whether it has a design it runs. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    // ---- the tick -----------------------------------------------------------------------
    // control(), control(x_ref, u_ref), step(x), step(x_ref, u_ref, x), and track(u, x) are the forms that every law on a state has (TickForms)

    using Forms::control;
    using Forms::step;

    /** @brief Returns the command that follows a planned trajectory from the state of the last update(), its references those now and at every step of the plan. */
    [[nodiscard]] constexpr Command control(const StatePreview& x_ref, const InputPreview& u_ref) {
        return command_of([&](size_t k) -> const State& { return x_ref[k]; }, [&](size_t k) -> const Input& { return u_ref[k]; });
    }

    /** @brief Runs one tick along a planned trajectory: predict(), update(@p x), then control(@p x_ref, @p u_ref). */
    [[nodiscard]] constexpr Command step(const StatePreview& x_ref, const InputPreview& u_ref, const State& x) {
        predict();
        update(x);
        return control(x_ref, u_ref);
    }

    /** @brief Takes the state @p x, measured or estimated. */
    constexpr void update(const State& x) { measured_ = x; }

    /**
     * @brief Moves the plan on by a period, and reads the model along it.
     *
     * Nothing before the first `control()`, which starts a plan.
     */
    constexpr void predict() {
        if (!started_ || !valid()) {
            return;
        }
        for (size_t k = 0; k < NP; ++k) {
            x_[k] = x_[k + 1];
            u_[k] = u_[(k + 1 < NP) ? k + 1 : k];
        }
        x_[NP] = arrival(x_[NP - 1], u_[NP - 1]);
        prepare();
    }

    /**
     * @brief Records the command that the plant received, where a stage after the law changed it.
     * @param u_sat The command applied
     * @param u_ff  What was added to the law's command on the way, which the model does not know: the law takes @p u_sat less this for its own
     */
    constexpr void back_calculate(const Input& u_sat, const Input& u_ff = {}) { command_ = u_sat - u_ff; }

    /** @brief Forgets the plan: the next tick starts one at its state. */
    constexpr void reset() {
        drop(design().operating_point.u);
        warm_ = {};
        status_ = QPStatus::Success;
    }

    // ---- what the last tick did ---------------------------------------------------------

    /** @brief Returns the last command, or the one that back_calculate() recorded in its place. */
    [[nodiscard]] constexpr decltype(auto) last_command() const { return detail::held_command(command_); }

    /** @brief Returns whether a limit holds the last command: one on it, or one on its rate. */
    [[nodiscard]] constexpr bool saturated() const { return saturated_; }

    /** @brief Returns the iterations that the last tick's QP took: 0 while no limit is active. */
    [[nodiscard]] constexpr size_t last_iterations() const { return last_iterations_; }

    /** @brief Returns how the last tick's QP ended. `NonFinite` says that no plan from the state is finite: the command is the last one, and the next tick starts a new plan. */
    constexpr QPStatus last_qp_status() const { return status_; }

    /** @brief Returns the states of the plan: the last tick's, and after each step from there. */
    [[nodiscard]] constexpr const StatePreview& planned_states() const { return x_; }

    /** @brief Returns the inputs of the plan, one for each step. */
    [[nodiscard]] constexpr const InputPreview& planned_inputs() const { return u_; }

    /** @brief Returns the sample time [s]. */
    [[nodiscard]] constexpr T sample_time() const { return design().Ts; }

    // ---- limits, the point, and the design ----------------------------------------------

    /** @brief Returns the limits on the command. */
    [[nodiscard]] constexpr design::ActuatorLimits<NU, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<NU, T>>(limits()); }

    /** @brief Returns the limits on the command's rate, per second. */
    [[nodiscard]] constexpr design::ActuatorRateLimits<NU, T> actuator_rate_limits() const
        requires(S.ndu > 0)
    {
        return detail::limit_option<design::ActuatorRateLimits<NU, T>>(limits());
    }

    /** @brief Returns the limits on the states, with the design's list and softness. */
    [[nodiscard]] constexpr design::StateLimits<NXC, T> state_limits() const
        requires(NXC > 0)
    {
        using Option = design::StateLimits<NXC, T>;
        return detail::listed_option<Option>(limits(), &Option::states, design().limited_states, design().softness);
    }

    /**
     * @brief Changes the limits given, each as the design's option, from the next tick on, and keeps the others.
     *
     * Refused (false, nothing changed) for a limit that is not a box, and for a `StateLimits` with other states or another softness than the
     * design's. A kind that the design has none of does not compile.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(!Store::constant && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::nmpc_limit_kinds>(*this, opts...);
    }

    /** @brief Returns the point that the law brings the plant to where a tick gives no reference. */
    [[nodiscard]] constexpr design::OperatingPoint<NX, NU, 0, T> operating_point() const { return design().operating_point; }

    /**
     * @brief Moves the operating point, and keeps the cost: false, nothing changed, for a point with an entry that is not finite.
     *
     * The plant has to rest there too. The cost of the plan's end stays the one of the design's point.
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(!Store::constant)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& point) {
        static_assert((GX == NX || GX == 0) && (GU == NU || GU == 0), "The point has the sizes of the model: .x with an entry per state, and .u with one per input.");
        design::OperatingPoint<NX, NU, 0, T> next{};
        if constexpr (GX == NX) {
            next.x = damp::as<T>(point.x);
        }
        if constexpr (GU == NU) {
            next.u = damp::as<T>(point.u);
        }
        return amend([&](Design& held) {
            held.operating_point = next;
            return detail::all_finite(next.x) && detail::all_finite(next.u);
        });
    }

    /**
     * @brief Changes the model, such as one whose mass or load was estimated anew, and keeps the cost, the limits, and the plan.
     *
     * Refused (false, nothing changed) for a model that gives no finite ẋ at the operating point.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_plant(const F& model)
        requires(!Store::constant)
    {
        return amend([&](Design& held) {
            held.model = model;
            return detail::all_finite(State{model(held.operating_point.x, held.operating_point.u)});
        });
    }

    /**
     * @brief Installs another design of the same sizes, and keeps the limits in force and the plan.
     *
     * Refused (false, nothing changed) for a failed design, one at another sample time, and one whose StateLimits lists other states. A
     * `Law<kRes, T>` has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const Design& result)
        requires(!Store::constant)
    {
        if (!valid()) { // the first design brings its limits
            if (result.success) {
                *this = NMPC{result};
            }
            return result.success;
        }
        return amend([&](Design& held) {
            const auto in_force = held.limits;
            const bool fits = result.success && result.Ts == held.Ts && same_rows(design::StateLimits<(NXC > 0 ? NXC : 1), T>{}, result);
            held = result;
            held.limits = in_force;
            return fits;
        });
    }

private:
    friend struct detail::Access; // limits(), take_limits(), holds_limit, same_rows()

    /** @brief A step of the plan: the model there, and the law about it. */
    struct Stage {
        DynamicsJacobian<NX, NU, T> model{}; ///< A = ∂x⁺/∂x and B = ∂x⁺/∂u
        Matrix<NU, NX, T>           K{};     ///< The gain on the state's distance from the plan
        Matrix<NU, NU, T>           Li{};    ///< L⁻¹, with L·Lᵀ = R + Bᵀ P⁺ B
    };

    [[nodiscard]] constexpr const Design& design() const { return design_.value(); }

    // ---- what TickForms calls -----------------------------------------------------------

    /** @brief The command for the operating point, or for the reference given. */
    template<detail::Trajectory Given, typename X, typename R, typename XRef, size_t NUR, typename D>
    constexpr Input tick_control(const R& /*y_ref*/, const XRef& x_ref, const ColVec<NUR, T>& u_ref, const D& /*d*/) {
        if constexpr (Given == detail::Trajectory::given) {
            const State to{x_ref};
            return control_impl([&](size_t /*k*/) -> const State& { return to; }, [&](size_t /*k*/) -> const Input& { return u_ref; });
        } else {
            const auto& point = design().operating_point;
            return control_impl([&](size_t /*k*/) -> const State& { return point.x; }, [&](size_t /*k*/) -> const Input& { return point.u; });
        }
    }

    /** @brief predict(), update(@p x), and the command. */
    template<detail::Trajectory Given, typename X, typename R, typename XRef, size_t NUR, typename D>
    constexpr Input tick_step(const R& y_ref, const XRef& x_ref, const ColVec<NUR, T>& u_ref, const D& d, const State& x) {
        predict();
        update(x);
        return tick_control<Given, X>(y_ref, x_ref, u_ref, d);
    }

    /** @brief The input @p u that another source applied at @p x: the next tick starts a plan at its own state, and a limit on the rate counts from @p u. */
    template<detail::Trajectory Given, typename X, typename R, typename XRef, size_t NUR, typename D>
    constexpr void tick_track(const Input& u, const R& /*y_ref*/, const XRef& /*x_ref*/, const ColVec<NUR, T>& /*u_ref*/, const D& /*d*/, const State& x) {
        update(x);
        drop(u);
    }

    /** @brief A command of any form, as the law returns it. */
    template<typename XRef, typename URef>
    constexpr Command command_of(const XRef& x_ref, const URef& u_ref) {
        if constexpr (NU == 1) {
            return control_impl(x_ref, u_ref)(0);
        } else {
            return control_impl(x_ref, u_ref);
        }
    }

    /** @brief Drops the plan, with @p u the input in force. */
    constexpr void drop(const Input& u) {
        command_ = u;
        started_ = false;
        saturated_ = false;
        last_iterations_ = 0;
    }

    /** @brief The state after a period from @p x under @p u, on the model. */
    [[nodiscard]] constexpr State arrival(const State& x, const Input& u) const { return detail::rk4_step<NX, NU, T>(design().model, x, u, design().Ts); }

    // ---- the plan -----------------------------------------------------------------------

    /** @brief Reads the model along the plan, and finds the law about it and the QP's rows: prepared_, whether that gave finite numbers. */
    constexpr void prepare() {
        const Design& d = design();
        for (size_t k = 0; k < NP; ++k) {
            stage_[k].model = detail::rk4_jacobian<NX, NU, T>(d.model, x_[k], u_[k], d.Ts);
        }

        // Back from the plan's end: the cost-to-go P, and the gain that it gives
        Matrix<NX, NX, T> P = d.terminal;
        prepared_ = false;
        for (size_t k = NP; k-- > 0;) {
            Stage& s = stage_[k];
            const auto& [A, B] = s.model;
            const Matrix<NU, NX, T> BtP = B.transpose() * P;
            const auto              L = mat::cholesky(Matrix<NU, NU, T>(d.cost.R + (BtP * B)));
            if (!L) {
                return;
            }
            s.Li = detail::lower_inverse(*L);
            s.K = s.Li.transpose() * (s.Li * ((BtP * A) + d.cost.N.transpose()));
            const Matrix<NX, NX, T> closed = A - (B * s.K);
            const Matrix<NX, NX, T> cross = d.cost.N * s.K;
            const Matrix<NX, NX, T> next = d.cost.Q + (closed.transpose() * (P * closed)) + (s.K.transpose() * (d.cost.R * s.K)) - cross - cross.transpose();
            P = (next + next.transpose()) * T{0.5};
        }
        prepared_ = true;
        if constexpr (kLimited) {
            write_rows();
        }
    }

    /** @brief The QP's rows: what a correction w of each step does, through the law about the plan, to the inputs, their rates, and the limited states of the steps from there on. */
    constexpr void write_rows() {
        const Design& d = design();
        rows_.A = {};
        for (size_t c = 0; c < NP * NU; ++c) { // a correction moves nothing before its own step: column by column, from there on
            const size_t first = c / NU;
            State        dx{};
            Input        before{};
            for (size_t k = first; k < NP; ++k) {
                const Stage& s = stage_[k];
                Input        du = -(s.K * dx);
                if (k == first) {
                    for (size_t j = 0; j <= c % NU; ++j) {
                        du(j) = s.Li(c % NU, j); // v = L⁻ᵀ w
                    }
                }
                dx = (s.model.A * dx) + (s.model.B * du);
                size_t row = k * S.rows();
                for (size_t i = 0; i < S.nuc; ++i, ++row) {
                    rows_.A(row, c) = du(i);
                }
                for (size_t i = 0; i < S.ndu; ++i, ++row) {
                    rows_.A(row, c) = du(i) - before(i);
                }
                for (size_t i = 0; i < NXC; ++i, ++row) {
                    rows_.A(row, c) = dx(d.limited_states[i]);
                }
                before = du;
            }
        }
        for (size_t k = 0; k < NP; ++k) { // the slack is the last variable
            for (size_t i = 0; i < NXC; ++i) {
                const size_t row = (k * S.rows()) + S.nuc + S.ndu + i;
                rows_.A(row, NV - 1) = -kPerSlack * d.softness.upper(i);
                rows_.lower_offset(row) = -kPerSlack * (d.softness.upper(i) + d.softness.lower(i));
            }
        }
        warm_.advance(S.rows());
    }

    /** @brief The command at the last update's state for the references `x_ref(k)` and `u_ref(k)`. */
    template<typename XRef, typename URef>
    constexpr Input control_impl(const XRef& x_ref, const URef& u_ref) {
        if (!valid()) {
            return Input{};
        }
        const Design& d = design();
        const State&  x = measured_;
        last_iterations_ = 0;
        status_ = QPStatus::Success;
        started_ = started_ || start(x, x_ref, u_ref);
        if (started_ && !prepared_) {
            prepare();
        }
        if (!started_ || !prepared_ || !correct(x, x_ref, u_ref)) { // no finite plan from there: hold the command, and start anew on the next tick
            if (!detail::all_finite(command_)) {
                command_ = d.operating_point.u;
            }
            started_ = false;
            prepared_ = false;
            status_ = QPStatus::NonFinite;
            return command_;
        }
        prepared_ = false; // the plan has moved: predict() reads the model along it anew, or the next control() does

        command_ = u_[0];
        saturated_ = false;
        if constexpr (S.nuc + S.ndu > 0) {
            saturated_ = warm_.active_row(0, S.nuc + S.ndu);
        }
        return command_;
    }

    /**
     * @brief A first plan from @p x: what the plant does under the LQR of the operating point, or with its input held, whichever costs less.
     *
     * Near the reference the first is the optimum already. Far from it the LQR may ask for more than the plant can take, above all without limits.
     */
    template<typename XRef, typename URef>
    [[nodiscard]] constexpr bool start(const State& x, const XRef& x_ref, const URef& u_ref) {
        prepared_ = false;
        T best = damp::numeric_limits<T>::max();
        for (const bool held : {false, true}) {
            StatePreview states{};
            InputPreview inputs{};
            states[0] = x;
            for (size_t k = 0; k < NP; ++k) {
                inputs[k] = limited(held ? command_ : Input(u_ref(k) - (design().K * (states[k] - x_ref(k)))), k > 0 ? inputs[k - 1] : command_);
                states[k + 1] = arrival(states[k], inputs[k]);
            }
            const T cost = cost_of(states, inputs, x_ref, u_ref);
            if (damp::isfinite(cost) && cost < best) {
                best = cost;
                x_ = states;
                u_ = inputs;
            }
        }
        return best < damp::numeric_limits<T>::max();
    }

    /** @brief What a plan costs: its steps, its end, and how far the worst of its limited states is past a limit. */
    template<typename XRef, typename URef>
    [[nodiscard]] constexpr T cost_of(const StatePreview& states, const InputPreview& inputs, const XRef& x_ref, const URef& u_ref) const {
        const Design& d = design();
        const State   end = detail::formed(State(states[NP] - x_ref(NP)));
        T             cost = end.dot(d.terminal * end);
        T             past{0};
        for (size_t k = 0; k < NP; ++k) {
            const State ex = detail::formed(State(states[k] - x_ref(k)));
            const Input eu = detail::formed(Input(inputs[k] - u_ref(k)));
            cost += ex.dot((d.cost.Q * ex) + ((d.cost.N * eu) * T{2})) + eu.dot(d.cost.R * eu);
            for (size_t i = 0; i < NXC; ++i) {
                const T there = states[k + 1](d.limited_states[i]);
                past = damp::max(past, damp::max(d.limits.state.lower(i) - there, there - d.limits.state.upper(i)));
            }
        }
        return cost + (static_cast<T>(2.0 * detail::kNMPCSlackWeight) * past * past);
    }

    /**
     * @brief The tick's correction of the plan: the one that the Riccati recursion gives, and the QP's, where a limit is active. False, with the plan as it was, where
     *        no plan from @p x is finite.
     *
     * The correction is a step on the model along the last plan, and holds near it. So the new plan is what the model itself does under the law about the last
     * one, with the whole step or with a part of it: the first that costs no more than going on with the last plan does.
     */
    template<typename XRef, typename URef>
    [[nodiscard]] constexpr bool correct(const State& x, const XRef& x_ref, const URef& u_ref) {
        const Design& d = design();

        // The cost's slope back along the plan, and the part of the law that does not depend on the state
        InputPreview push{};
        State        p = d.terminal * detail::formed(State(x_[NP] - x_ref(NP)));
        for (size_t k = NP; k-- > 0;) {
            const Stage& s = stage_[k];
            const State  ex = detail::formed(State(x_[k] - x_ref(k)));
            const Input  eu = detail::formed(Input(u_[k] - u_ref(k)));
            const Input  slope = (s.model.B.transpose() * p) + (d.cost.R * eu) + (d.cost.N.transpose() * ex);
            push[k] = -(s.Li.transpose() * (s.Li * slope));
            p = (d.cost.Q * ex) + (d.cost.N * eu) + (s.model.A.transpose() * p) - (s.K.transpose() * slope);
        }
        if constexpr (kLimited) {
            const auto result = solve(detail::formed(State(x - x_[0])), push);
            last_iterations_ = result.iterations;
            status_ = result.status;
            for (size_t k = 0; k < NP; ++k) {
                for (size_t i = 0; i < NU; ++i) {
                    for (size_t j = 0; j <= i; ++j) {
                        push[k](j) += stage_[k].Li(i, j) * result.x((k * NU) + i); // v = L⁻ᵀ w
                    }
                }
            }
        }

        StatePreview states{};
        InputPreview inputs{};
        const auto   follow = [&](T part) {
            states[0] = x;
            for (size_t k = 0; k < NP; ++k) {
                inputs[k] = limited(Input(u_[k] - (stage_[k].K * (states[k] - x_[k])) + (push[k] * part)), k > 0 ? inputs[k - 1] : command_);
                states[k + 1] = arrival(states[k], inputs[k]);
            }
            return cost_of(states, inputs, x_ref, u_ref);
        };
        const T going_on = follow(T{0});
        const T allowed = damp::isfinite(going_on) ? going_on * (T{1} + static_cast<T>(1e-5)) : damp::numeric_limits<T>::max();
        bool    found = false;
        for (T part{1}; !found && part > static_cast<T>(0.1); part = part / T{2}) { // the whole step, a half, a quarter, and an eighth
            const T cost = follow(part);
            found = damp::isfinite(cost) && cost <= allowed;
        }
        if (!found) {
            if (!damp::isfinite(follow(T{0}))) {
                return false;
            }
        }
        x_ = states;
        u_ = inputs;
        return true;
    }

    /** @brief The QP: the least w that keeps the limits, from the plan that the law about it gives alone. */
    [[nodiscard]] constexpr auto solve(const State& off, const InputPreview& push) {
        const Design& d = design();
        Bounds<NR, T> room{};
        State         dx = off;
        Input         before = command_;
        for (size_t k = 0; k < NP; ++k) {
            const Stage& s = stage_[k];
            const Input  du = push[k] - (s.K * dx);
            const Input  u = u_[k] + du;
            dx = (s.model.A * dx) + (s.model.B * du);
            size_t row = k * S.rows();
            for (size_t i = 0; i < S.nuc; ++i, ++row) {
                room.lower(row) = d.limits.actuator.lower(i) - u(i);
                room.upper(row) = d.limits.actuator.upper(i) - u(i);
            }
            for (size_t i = 0; i < S.ndu; ++i, ++row) {
                room.lower(row) = (d.limits.actuator_rate.lower(i) * d.Ts) - (u(i) - before(i));
                room.upper(row) = (d.limits.actuator_rate.upper(i) * d.Ts) - (u(i) - before(i));
            }
            for (size_t i = 0; i < NXC; ++i, ++row) {
                const size_t j = d.limited_states[i];
                const T      there = x_[k + 1](j) + dx(j);
                room.lower(row) = d.limits.state.lower(i) - there;
                room.upper(row) = d.limits.state.upper(i) - there;
            }
            before = u;
        }
        const auto sides = detail::two_sided(rows_, room);
        warm_.prepare(sides);
        return warm_.solve(detail::IdentityFactor<NV, T>{}, ColVec<NV, T>{}, sides, d.max_iterations);
    }

    /** @brief The command @p u inside its limits, a period after @p before. */
    [[nodiscard]] constexpr Input limited(Input u, const Input& before) const {
        const Design& d = design();
        if constexpr (S.ndu > 0) {
            for (size_t i = 0; i < NU; ++i) {
                u(i) = damp::clamp(u(i), before(i) + (d.limits.actuator_rate.lower(i) * d.Ts), before(i) + (d.limits.actuator_rate.upper(i) * d.Ts));
            }
        }
        return d.limits.actuator.saturate(u);
    }

    // ---- limits and designs, as set_limits and set_gains take them ----------------------

    template<typename Kind>
    static constexpr bool holds_limit = (damp::is_same_v<Kind, design::kind::ActuatorLimits> && S.nuc > 0)
                                     || (damp::is_same_v<Kind, design::kind::ActuatorRateLimits> && S.ndu > 0) || (damp::is_same_v<Kind, design::kind::StateLimits> && NXC > 0);

    /** @brief The limits in force. */
    [[nodiscard]] constexpr const detail::NMPCLimits<S, T>& limits() const { return design().limits; }

    /** @brief Puts @p lim in force: false, nothing changed, for one that is not a box. */
    [[nodiscard]] constexpr bool take_limits(const detail::NMPCLimits<S, T>& lim) {
        return amend([&](Design& held) {
            held.limits = lim;
            return lim.valid();
        });
    }

    /** @brief Whether the list and the softness of @p o are the design's, which the QP's rows were built for. */
    template<typename Option>
    [[nodiscard]] constexpr bool same_rows(const Option& o) const {
        if constexpr (damp::is_same_v<typename Option::option_kind, design::kind::StateLimits>) {
            detail::check_planned_states<Option>();
            return !detail::outer_given(o) && detail::same_listed(design().limited_states, design().softness, o.states, o.softness);
        } else {
            static_cast<void>(o);
            return true;
        }
    }

    /** @brief Whether @p next limits the states that the design in force does. */
    template<typename Option>
    [[nodiscard]] constexpr bool same_rows(const Option& /*o*/, const Design& next) const {
        bool same = true;
        for (size_t i = 0; i < NXC; ++i) {
            same = same && next.limited_states[i] == design().limited_states[i];
        }
        return same;
    }

    /** @brief Lets @p change a copy of the design, and puts it in force where that returns true. */
    template<typename Change>
    [[nodiscard]] constexpr bool amend(const Change& change) {
        Design next = design();
        if (!change(next)) {
            return false;
        }
        design_.set(next);
        prepared_ = false; // the next control() reads the plan anew
        return true;
    }

    /** @brief The slack per unit of its variable, whose square costs ½: 1/√(2ρ). */
    static constexpr T kPerSlack = T{1} / damp::sqrt(T{2} * static_cast<T>(detail::kNMPCSlackWeight));

    // the design
    [[no_unique_address]] Store::Slot design_{};

    [[no_unique_address]] detail::Validity<Store::constant ? detail::Checked::where_declared : detail::Checked::at_run_time> valid_{false}; ///< It has a design it runs

    // the plan
    StatePreview                 x_{};     ///< Its states
    InputPreview                 u_{};     ///< Its inputs
    damp::array<Stage, NP>       stage_{}; ///< The model along it, and the law about it
    TwoSidedRows<NV, NR, T>      rows_{};  ///< The QP's rows
    detail::WarmStart<NV, NR, T> warm_{};  ///< Its last active set

    // the last tick
    State    measured_{};                           ///< The last update's state
    Input    command_ = design().operating_point.u; ///< Its command, or the one recorded in its place
    size_t   last_iterations_{0};                   ///< Its QP's
    QPStatus status_{QPStatus::Success};            ///< How that ended
    bool     started_{false};                       ///< There is a plan
    bool     prepared_{false};                      ///< The model along it gave a law
    bool     saturated_{false};                     ///< A limit holds the command
};

/** @brief Deduce the law from its design, keeping the result's scalar: NMPC law{res.as<float>()}. */
template<typename F, NMPCShape S, typename T>
NMPC(const design::NMPCResult<F, S, T>&) -> NMPC<S, F, T>;

namespace detail {

/** @brief design::nmpc deploys as NMPC, with the design in the type, or as a member (::Tunable and ::Dense, which are one). */
template<typename F, NMPCShape S, typename U>
struct law_family<design::NMPCResult<F, S, U>> {
    template<typename T>
    using Model = decltype(member_as<U, T>(damp::declval<const F&>())); ///< The model in the runtime's scalar
    template<const auto& Res, typename T>
    using dense = NMPC<S, Model<T>, T>; ///< On a member
    template<const auto& Res, typename T>
    using tunable = dense<Res, T>; ///< The same: a model has no structure to keep
    template<const auto& Res, typename T>
    using constant = NMPC<S, Model<T>, T, ConstantNMPC<Res, T>>; ///< On a constant of the type
};

} // namespace detail

} // namespace damp
