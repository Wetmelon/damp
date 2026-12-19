// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file action_governor.hpp
 * @brief Projects a controller's command onto its limits, before the actuator.
 *
 * A safety filter goes between any controller and the actuator: given a desired command
 * @f$u_{\mathrm{des}}@f$, it returns the nearest @f$u@f$ that meets the limits. A command that already
 * meets them passes unchanged. These run on each tick, and are in `damp::` with the runtimes.
 *
 * - `project_box` clamps each input into its own interval of a `Bounds`, in closed form.
 * - `project_affine` projects onto linear inequalities @f$A u \le b@f$ that may couple the inputs: it
 *   solves @f$\min_u \tfrac12\|u - u_{\mathrm{des}}\|^2@f$ subject to them, by the active set of
 *   `design::solve_qp` (Goldfarb and Idnani), for a few inputs, 1 to 4. `ActionGovernor` runs it and
 *   holds the last safe command when it fails.
 * - `cbf_relative_degree_1` and `cbf_relative_degree_2` form the row of a control barrier function
 *   (CBF) on each tick, which keeps the state in a safe set @f$h(x) \ge 0@f$: of relative degree one
 *   when the command moves @f$\dot h@f$, and of relative degree two when it moves @f$\ddot h@f$, as on a
 *   position limit of a double integrator.
 *
 * @code
 * using namespace damp;
 *
 * // Box: clamp a 2-input command into [-1, 1] × [-2, 2]
 * constexpr Bounds<2, float> box{.lower = {-1.f, -2.f}, .upper = {1.f, 2.f}};
 * auto u = project_box(ColVec{1.5f, -3.f}, box); // → {1, -2}
 *
 * // Affine half-space: u₀ + u₁ ≤ 1
 * constexpr Matrix A{{1.0, 1.0}};
 * constexpr ColVec b{1.0};
 * constexpr auto res = project_affine(ColVec{2.0, 2.0}, A, b);
 * static_assert(res.success); // res.u ≈ {0.5, 0.5}
 * @endcode
 *
 * @see design::solve_qp
 * @see "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC,
 *      https://doi.org/10.23919/ECC.2019.8796030
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/design/qp_types.hpp" // IWYU pragma: export (CommandProjectionResult holds a QPStatus)
#include "damp/detail/convert.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

// =============================================================================
// Box projection (closed-form)
// =============================================================================

/**
 * @brief Clamps each channel of a command into its interval of a `Bounds` box.
 *
 * This is the nearest point of the box to @p u. A command inside the box is returned unchanged.
 *
 * @param u      Desired command (NU)
 * @param bounds Box [lower, upper] (NU)
 * @return The command inside the box
 */
template<size_t NU, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr ColVec<NU, T> project_box(const ColVec<NU, T>& u, const Bounds<NU, T>& bounds) {
    return bounds.saturate(u);
}

// =============================================================================
// Affine projection (QP)
// =============================================================================

/**
 * @brief Holds a projected command, whether it was changed, and how the projection ended.
 *
 * @tparam NU Number of inputs
 * @tparam T  Scalar type
 */
template<size_t NU, typename T = double>
struct [[nodiscard]] CommandProjectionResult {
    ColVec<NU, T> u{};                             ///< The projected command. On a failure, the desired command as it was (project_affine) or the last safe one (ActionGovernor::filter)
    bool          success{false};                  ///< True when status is Success: u meets every inequality
    bool          modified{false};                 ///< True when u differs from the desired command by more than roundoff, at any size of the command
    QPStatus      status{QPStatus::MaxIterations}; ///< How the projection's QP ended (QPStatus)

    /** @brief The same result in the scalar @p U. */
    template<typename U>
    constexpr CommandProjectionResult<NU, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Projects a command onto linear inequalities: finds the nearest command that meets them.
 *
 * Projects a desired command onto a set of linear inequalities: the projection is the command nearest
 * it that meets them all, for example limits that couple several actuators or the row of a control
 * barrier function. It is the safety filter of `ActionGovernor` as one call.
 *
 * It solves
 * @f[
 *   \min_u\; \tfrac12 \|u - u_{\mathrm{des}}\|^2
 *   \quad\text{s.t.}\quad A u \le b.
 * @f]
 * A command that already meets the inequalities is returned as it is. A row whose bound is at or above
 * `unbounded_bound()`/4 is skipped. It is meant for a few inputs, 1 to 4.
 *
 * When the projection fails, `success` is false and `u` is `u_des` as you gave it, which may violate
 * the inequalities. Do not send it to the actuator. `ActionGovernor` runs this projection on each tick
 * and returns the last safe command instead.
 *
 * @code
 * constexpr Matrix A{{1.0, 1.0}}; // u₀ + u₁ ≤ 1
 * constexpr ColVec b{1.0};
 * constexpr auto kSafe = project_affine(ColVec{2.0, 2.0}, A, b);
 * static_assert(kSafe.success && kSafe.modified); // kSafe.u = [0.5, 0.5]
 * @endcode
 *
 * @param u_des  Desired command (NU).
 * @param A      Constraint matrix (NI × NU), one constraint aᵢᵀu ≤ bᵢ per row.
 * @param b      Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one.
 * @param max_iterations  Largest number of changes to the active set (default 10·(NU + NI)).
 * @return Projection (@ref CommandProjectionResult) holding the command, whether it was changed, and
 *         the `QPStatus`.
 *
 * @par Errors
 * - `QPStatus::Infeasible`: no command meets every inequality.
 * - `QPStatus::MaxIterations`: the budget ran out.
 * - `QPStatus::Degenerate`: the active constraints are too close to dependent for the scalar type.
 * - `QPStatus::NonFinite`: an entry of `u_des`, `A`, or `b` is NaN or ±Inf.
 *
 * @par Algorithm
 * The active set of `design::solve_qp` with @f$ H = I @f$ and @f$ f = -u_{\mathrm{des}} @f$. The
 * factor of the identity is known, so a call has no factorization and no triangular solve.
 *
 * @see ActionGovernor, cbf_relative_degree_1(), cbf_relative_degree_2(), design::solve_qp()
 * @see "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC,
 *      https://doi.org/10.23919/ECC.2019.8796030
 */
template<size_t NU, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr CommandProjectionResult<NU, T> project_affine(
    const ColVec<NU, T>&     u_des,
    const Matrix<NI, NU, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations = 10 * (NU + NI)
) {
    CommandProjectionResult<NU, T> out{};
    out.u = u_des;

    // min ½‖u − u_des‖² = ½ uᵀu − u_desᵀu + const  →  H = I, f = −u_des
    ColVec<NU, T> f{};
    for (size_t i = 0; i < NU; ++i) {
        f(i) = -u_des(i);
    }

    using Sides = detail::QPSides<NU, NI, T, detail::Sided::one>;
    const Sides                                                     sides{.A = A, .upper = b};
    constexpr damp::array<typename Sides::Row, (NU < NI) ? NU : NI> no_hint{};
    const auto                                                      qp = detail::gi_active_set(detail::IdentityFactor<NU, T>{}, f, sides, detail::QPRows<NI, T>::of(sides), max_iterations, no_hint, 0); // A may change on every call: its rows read each time
    out.status = qp.status;
    out.success = qp.success;
    if (qp.success) {
        out.u = qp.x;
        for (size_t i = 0; i < NU; ++i) {
            const T size = damp::max(damp::abs(qp.x(i)), damp::abs(u_des(i)));
            if (damp::abs(qp.x(i) - u_des(i)) > T{8} * eps<T>() * size) {
                out.modified = true;
                break;
            }
        }
    }
    return out;
}

/**
 * @brief Holds one linear inequality A u ≤ b on the command, from a control barrier function.
 *
 * `cbf_relative_degree_1` and `cbf_relative_degree_2` form it on each tick. Give `A` and `b` to
 * `ActionGovernor::filter` or to `project_affine`.
 *
 * @tparam NU Number of inputs
 * @tparam T  Scalar type
 */
template<size_t NU, typename T = double>
struct CBFConstraint {
    Matrix<1, NU, T> A{}; ///< The row of the inequality (1 × NU): −L_g h at relative degree one, −L_g L_f h at two
    ColVec<1, T>     b{}; ///< Its bound: L_f h + α·h at relative degree one, L_f² h + (α₁ + α₂)·L_f h + α₁α₂·h at two
};

/**
 * @brief Builds the inequality on the command that keeps a system in its safe set.
 *
 * Builds the inequality on the command that keeps a system in its safe set, from a control barrier
 * function (CBF) of relative degree one and its two Lie derivatives. For the system
 * @f$ \dot x = f(x) + g(x) u @f$, the barrier @f$ h(x) @f$ is a function you choose that is positive
 * or zero exactly where the state is safe. Relative degree one means that the command moves
 * @f$ \dot h @f$ directly: @f$ L_g h @f$ is not zero.
 *
 * Evaluate h and its two Lie derivatives at the state on each tick, and give the row to an
 * `ActionGovernor` or to `project_affine`. Far inside the safe set the inequality leaves the
 * command free. Near its edge it limits how fast h may fall.
 *
 * @code
 * // ẋ = u, kept at x ≤ 1: h = 1 − x, so L_f h = 0 and L_g h = −1
 * ActionGovernor<1, 1, double> governor; // one input, one row: the barrier's, given on each call
 *
 * // each tick, x read and u_des the law's command:
 * const auto row = cbf_relative_degree_1(ColVec{-1.0}, 0.0, 1.0 - x, 2.0); // u ≤ 2·(1 − x)
 * const auto safe = governor.filter(ColVec{u_des}, row.A, row.b);                  // safe.u(0) to the actuator
 * @endcode
 *
 * @param Lg_h   Derivative of h along the input, L_g h (NU): entry i is the gradient of h times column i of g(x).
 * @param Lf_h   Derivative of h along the drift, L_f h: the gradient of h times f(x) [units of h per second].
 * @param h      Value of the barrier h(x), ≥ 0 where the state is safe.
 * @param alpha  Rate α at which h may fall towards 0, relative to h [1/s], > 0 (default 1). It is not checked: at 0, h may not fall at all.
 * @return The row (@ref CBFConstraint) as `A` (1 × NU) and `b`, the arguments of
 *         `project_affine`.
 *
 * @par Algorithm
 * The barrier condition
 * @f[
 *   \dot h(x,u) = L_f h(x) + L_g h(x)\, u \;\ge\; -\alpha\, h(x)
 * @f]
 * keeps h from crossing 0, and is linear in u:
 * @f[
 *   \bigl(-L_g h\bigr)\, u \;\le\; L_f h + \alpha\, h.
 * @f]
 *
 * @see ActionGovernor, project_affine(), cbf_relative_degree_2()
 * @see "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC,
 *      https://doi.org/10.23919/ECC.2019.8796030
 */
template<size_t NU, typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr CBFConstraint<NU, T> cbf_relative_degree_1(
    const ColVec<NU, T>& Lg_h,
    T                    Lf_h,
    T                    h,
    T                    alpha = T{1}
) {
    CBFConstraint<NU, T> row{};
    for (size_t i = 0; i < NU; ++i) {
        row.A(0, i) = -Lg_h(i);
    }
    row.b = Lf_h + (alpha * h);
    return row;
}

/**
 * @brief Builds the inequality on the command that keeps a system in its safe set, from a barrier
 *        the command moves through its second derivative.
 *
 * Builds the inequality on the command from an exponential control barrier function (ECBF) of
 * relative degree two, for a barrier whose first derivative the command does not move: @f$ L_g h = 0 @f$,
 * and @f$ L_g L_f h @f$ is not zero. The common case is a limit on a position when the command is a
 * force or an acceleration: on a double integrator @f$ \ddot x = u @f$, the barrier
 * @f$ h = x_{\max} - x @f$ has @f$ \dot h = -v @f$ and @f$ \ddot h = -u @f$. A row of relative degree
 * one cannot hold such a limit, since the command does not appear in @f$ \dot h @f$.
 *
 * Evaluate h, @f$ L_f h @f$ (which is @f$ \dot h @f$ here), and the derivatives of the second order at
 * the state on each tick, and give the row to an `ActionGovernor` or to `project_affine`. The two rates
 * place the poles of the approach to the edge at @f$ -\alpha_1 @f$ and @f$ -\alpha_2 @f$: far inside
 * the safe set the command is free, and near its edge the state brakes onto it with no overshoot.
 *
 * The state has to start with @f$ \dot h + \alpha_1 h \ge 0 @f$ as well as @f$ h \ge 0 @f$. At rest
 * inside the limit it does. Moving toward the edge at the rate @f$ |\dot h| @f$, it needs
 * @f$ \alpha_1 \ge |\dot h| / h @f$, or it may pass the edge before the row brakes it.
 *
 * @code
 * // ẍ = u, kept at x ≤ 1: h = 1 − x, so L_f h = −v, L_f² h = 0, and L_g L_f h = −1
 * ActionGovernor<1, 1> governor; // one input, one row: the barrier's, given on each call
 *
 * // each tick, x and v read and u_des the law's command:
 * const auto  row = cbf_relative_degree_2(ColVec{-1.0F}, 0.0F, -v, 1.0F - x, 5.0F, 5.0F); // u ≤ −10·v + 25·(1 − x)
 * const float u = governor.filter(ColVec{u_des}, row.A, row.b).u(0);                      // the last safe command if it fails
 * @endcode
 *
 * @param LgLf_h Derivative of L_f h along the input, L_g L_f h (NU): how each input moves the second derivative of h.
 * @param Lf2_h  Second derivative of h along the drift, L_f² h [units of h per second squared].
 * @param Lf_h   Derivative of h along the drift, L_f h, which is ḣ when L_g h = 0 [units of h per second].
 * @param h      Value of the barrier h(x), ≥ 0 where the state is safe.
 * @param alpha1 Rate α₁ of the first stage, ḣ ≥ −α₁·h [1/s], > 0. Not checked: a NaN reaches `b`, which `project_affine` refuses.
 * @param alpha2 Rate α₂ of the second stage, which brings ḣ + α₁·h back to it [1/s], > 0. Not checked either.
 * @return The row (@ref CBFConstraint) as `A` (1 × NU) and `b`, the arguments of `project_affine`.
 *
 * @par Algorithm
 * With @f$ \psi_1 = \dot h + \alpha_1 h @f$, the condition @f$ \dot\psi_1 + \alpha_2 \psi_1 \ge 0 @f$
 * keeps @f$ \psi_1 \ge 0 @f$, which in turn keeps @f$ h \ge 0 @f$. It is
 * @f[
 *   \ddot h + (\alpha_1 + \alpha_2)\, \dot h + \alpha_1 \alpha_2\, h \;\ge\; 0,
 *   \qquad \ddot h = L_f^2 h + L_g L_f h\, u ,
 * @f]
 * the exponential CBF condition with the gains @f$ K_\alpha = [\alpha_1 \alpha_2,\; \alpha_1 + \alpha_2] @f$,
 * whose poles are @f$ -\alpha_1 @f$ and @f$ -\alpha_2 @f$. It is linear in u:
 * @f[
 *   \bigl(-L_g L_f h\bigr)\, u \;\le\; L_f^2 h + (\alpha_1 + \alpha_2)\, L_f h + \alpha_1 \alpha_2\, h .
 * @f]
 * The set it keeps the state in is @f$ h \ge 0 @f$ and @f$ \psi_1 \ge 0 @f$. The condition is
 * of continuous time. With the command held over each tick of period @f$ T_s @f$, a double integrator
 * stays inside while both rates are below about @f$ 0.5/T_s @f$, and passes the edge a little nearer
 * @f$ 1/T_s @f$: keep @f$ \alpha_1 T_s @f$ and @f$ \alpha_2 T_s @f$ well below 1.
 *
 * @see ActionGovernor, project_affine(), cbf_relative_degree_1()
 * @see "Exponential Control Barrier Functions for Enforcing High Relative-Degree Safety-Critical
 *      Constraints" (Nguyen & Sreenath, 2016), ACC, https://doi.org/10.1109/ACC.2016.7524935
 */
template<size_t NU, typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr CBFConstraint<NU, T> cbf_relative_degree_2(
    const ColVec<NU, T>& LgLf_h,
    T                    Lf2_h,
    T                    Lf_h,
    T                    h,
    T                    alpha1,
    T                    alpha2
) {
    CBFConstraint<NU, T> row{};
    for (size_t i = 0; i < NU; ++i) {
        row.A(0, i) = -LgLf_h(i);
    }
    row.b = Lf2_h + ((alpha1 + alpha2) * Lf_h) + (alpha1 * alpha2 * h);
    return row;
}

/**
 * @brief Projects a controller's command onto linear limits, a safety filter before the actuator, and
 *        holds the last safe command when the projection fails.
 *
 * It goes between any controller and the actuator. Each tick, `governor(u_des)` returns the command
 * nearest `u_des` that meets every row of @f$ A u \le b @f$. A command that already meets them passes
 * unchanged. Use it for limits that couple several inputs, or for the row of a control barrier
 * function (`cbf_relative_degree_1`, `cbf_relative_degree_2`). For a separate interval per input, a
 * law's own `ActuatorLimits` are enough.
 *
 * @code
 * // u₀ + u₁ ≤ 1 around a law with two inputs
 * static constinit ActionGovernor governor{Matrix{{1.0F, 1.0F}}, ColVec{1.0F}};
 *
 * const auto u = governor(law.step(x)); // each tick
 * law.back_calculate(u);                // the law's memory follows the command sent
 * @endcode
 *
 * A control barrier function gives a row that moves with the state: form it on each tick with
 * `cbf_relative_degree_1`, or with `cbf_relative_degree_2` for a position limit when the command is a
 * force, and give it to that call of `filter`.
 *
 * @code
 * // ẋ = u kept at x ≤ 1: the barrier h = 1 − x gives the row u ≤ α·(1 − x)
 * static constinit ActionGovernor<1, 1> barrier; // one input, one row, given on each call
 *
 * // each tick, x read and u_des the law's command:
 * const auto  row = cbf_relative_degree_1(ColVec{-1.0F}, 0.0F, 1.0F - x, 2.0F);
 * const float u = barrier.filter(ColVec{u_des}, row.A, row.b).u(0); // the last safe command if it fails
 * @endcode
 *
 * When the projection fails, for example because no command meets the rows or a number is not finite,
 * the command is that of the last projection that succeeded, zero until the first. The desired command
 * is never passed on as it was. `governor(u_des)` returns the command alone. Call `filter` instead to
 * see whether the projection succeeded.
 *
 * The rows may change on every tick: move them with `set_limits`, or give them to one call of `filter`.
 *
 * @tparam NU Number of inputs, 1 to 4 for a fast tick
 * @tparam NI Number of rows
 * @tparam T  Scalar type (default `float`)
 *
 * @see project_affine(), cbf_relative_degree_1(), cbf_relative_degree_2(), project_box()
 * @see "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC,
 *      https://doi.org/10.23919/ECC.2019.8796030
 */
template<size_t NU, size_t NI, typename T = float>
    requires damp::is_floating_point_v<T>
class ActionGovernor {
public:
    /** @brief Holds the governor's limits, the rows of A u ≤ b. */
    struct Limits {
        Matrix<NI, NU, T> A{}; ///< Constraint matrix, one constraint aᵢᵀu ≤ bᵢ per row
        ColVec<NI, T>     b{}; ///< Bounds of the rows; a row at unbounded_bound() is skipped
    };

    constexpr ActionGovernor() = default;

    /**
     * @brief Projects onto the rows A u ≤ b.
     *
     * @param A Constraint matrix (NI × NU), one constraint aᵢᵀu ≤ bᵢ per row
     * @param b Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one
     */
    constexpr ActionGovernor(const Matrix<NI, NU, T>& A, const ColVec<NI, T>& b) : lim_{A, b} {}

    /** @brief Returns the rows A u ≤ b in force. */
    [[nodiscard]] constexpr const Limits& limits() const { return lim_; }

    /**
     * @brief Replaces the rows, A and b both.
     *
     * @param lim The new rows
     * @return False, with nothing changed, when an entry of A or b is not finite. A row without a
     *         bound takes `unbounded_bound()`, not +Inf.
     */
    [[nodiscard]] constexpr bool set_limits(const Limits& lim) {
        if (!finite(lim.A) || !finite(lim.b)) {
            return false;
        }
        lim_ = lim;
        return true;
    }

    /**
     * @brief Replaces the bounds b and keeps A, for limits that move with the state.
     *
     * @param b The new bounds
     * @return False, with nothing changed, when an entry is not finite.
     */
    [[nodiscard]] constexpr bool set_limits(const ColVec<NI, T>& b) {
        if (!finite(b)) {
            return false;
        }
        lim_.b = b;
        return true;
    }

    /**
     * @brief Projects a command onto the rows in force, and returns it with how the projection ended.
     *
     * A projection that succeeds becomes the new `last_safe()`.
     *
     * @param u_des The controller's command
     * @return The @ref CommandProjectionResult. On a failure `success` is false and `u` is
     *         `last_safe()`, never @p u_des.
     */
    constexpr CommandProjectionResult<NU, T> filter(const ColVec<NU, T>& u_des) {
        return hold(project_affine(u_des, lim_.A, lim_.b));
    }

    /**
     * @brief Projects a command onto the rows in force with the bounds @p b in place of theirs, for
     *        this call alone.
     *
     * The stored bounds do not change. Otherwise as `filter(u_des)`, the last safe command on a failure
     * included.
     *
     * @param u_des The controller's command
     * @param b     The bounds of this call
     * @return The @ref CommandProjectionResult, as for `filter(u_des)`.
     */
    constexpr CommandProjectionResult<NU, T> filter(
        const ColVec<NU, T>& u_des,
        const ColVec<NI, T>& b
    ) {
        return hold(project_affine(u_des, lim_.A, b));
    }

    /**
     * @brief Projects a command onto the rows @p A u ≤ @p b given here, for this call alone.
     *
     * The stored rows do not change. Otherwise as `filter(u_des)`, the last safe command on a failure
     * included.
     *
     * @param u_des The controller's command
     * @param A     The constraint matrix of this call
     * @param b     The bounds of this call
     * @return The @ref CommandProjectionResult, as for `filter(u_des)`.
     */
    constexpr CommandProjectionResult<NU, T> filter(
        const ColVec<NU, T>&     u_des,
        const Matrix<NI, NU, T>& A,
        const ColVec<NI, T>&     b
    ) {
        return hold(project_affine(u_des, A, b));
    }

    /**
     * @brief Projects a command onto the rows in force, and returns the command to send.
     *
     * On a failure it is the last safe command. Use `filter` to see whether the projection succeeded.
     *
     * @param u_des The controller's command
     * @return The command to send: a number with one input, as a law's is, else a `ColVec<NU, T>`
     */
    [[nodiscard]] constexpr damp::conditional_t<NU == 1, T, ColVec<NU, T>> operator()(const ColVec<NU, T>& u_des) {
        if constexpr (NU == 1) {
            return filter(u_des).u(0);
        } else {
            return filter(u_des).u;
        }
    }

    /** @brief Projects the command of a one-input law, given as a number. */
    [[nodiscard]] constexpr T operator()(T u_des)
        requires(NU == 1)
    {
        return (*this)(ColVec{u_des});
    }

    /** @brief Returns the command of the last projection that succeeded, zero until the first. */
    [[nodiscard]] constexpr const ColVec<NU, T>& last_safe() const { return last_safe_; }

    /**
     * @brief Returns a governor with the same rows in the scalar @p U, and no last safe command yet.
     *
     * A row without a bound keeps none, and a finite bound past the range of a narrower @p U loses its
     * own. A NaN or ±Inf bound stays one, so the projection refuses it.
     */
    template<typename U>
    [[nodiscard]] constexpr ActionGovernor<NU, NI, U> as() const {
        return ActionGovernor<NU, NI, U>{lim_.A.template as<U>(), detail::convert_bounds<U>(lim_.b)};
    }

private:
    /** @brief Fail closed: record a successful projection, or replace a failed one's command with the hold. */
    constexpr CommandProjectionResult<NU, T> hold(CommandProjectionResult<NU, T> res) {
        if (res.success) {
            last_safe_ = res.u;
        } else {
            res.u = last_safe_;
            res.modified = true;
        }
        return res;
    }

    /** @brief Whether every entry of @p m is finite. */
    template<size_t R, size_t C>
    [[nodiscard]] static constexpr bool finite(const Matrix<R, C, T>& m) {
        return mat::all_of(m, [](T v) { return damp::isfinite(v); });
    }

    Limits        lim_{};       ///< The polyhedron A u ≤ b
    ColVec<NU, T> last_safe_{}; ///< fail-closed hold
};

} // namespace damp
