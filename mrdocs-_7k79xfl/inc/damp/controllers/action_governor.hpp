// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file action_governor.hpp
 * @brief Command projection and action governors
 *
 * A minimally-invasive layer between any controller and the actuator: given a
 * desired command @f$u_{\mathrm{des}}@f$, return the nearest admissible
 * @f$u@f$ that satisfies the stated constraints. The filter is the identity
 * when @f$u_{\mathrm{des}}@f$ already satisfies the constraints.
 *
 * Two projection modes:
 * - Box @f$\text{lower} \le u \le \text{upper}@f$ (a Bounds) — closed-form per-channel clamp
 *   (no solver; bounded per-tick cost).
 * - Affine @f$A u \le b@f$ — Euclidean projection
 *   @f$\min_u \tfrac12\|u - u_{\mathrm{des}}\|^2@f$ subject to the inequalities,
 *   solved by design::solve_qp (Goldfarb–Idnani). Intended for small
 *   @f$N_U@f$ (1–4) on-target.
 *
 * A relative-degree-1 control barrier function (CBF) condition
 * @f$\dot h \ge -\alpha h@f$ is encoded as one affine row via
 * design::cbf_relative_degree_1.
 *
 * @code
 * using namespace damp;
 *
 * // Box: clamp a 2-input command into [-1, 1]× [-2, 2]
 * constexpr Bounds<2, float> box{.lower = {-1.f, -2.f}, .upper = {1.f, 2.f},};
 * auto u = project_box(ColVec{1.5f, -3.f}, box); // → {1, -2}
 *
 * // Affine half-space: u₀ + u₁ ≤ 1
 * constexpr Matrix A{{1.0, 1.0}};
 * constexpr ColVec b{1.0};
 * constexpr auto res = design::project_affine(ColVec{2.0, 2.0}, A, b);
 * static_assert(res.success);
 * // res.u ≈ {0.5, 0.5}
 * @endcode
 *
 * @see design::solve_qp
 * @see Ames et al., "Control Barrier Functions: Theory and Applications,"
 *      ECC 2019, https://doi.org/10.23919/ECC.2019.8796030
 * @see Gurriet et al., realizable command filters / action governors
 */


#include "damp/backend.hpp"
#include "damp/design/qp.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

// =============================================================================
// Box projection (closed-form)
// =============================================================================

/**
 * @brief Euclidean projection of @p u onto a Bounds box
 *
 * Per-channel clamp: @f$u_i \leftarrow \mathrm{clamp}(u_i, \text{lower}_i, \text{upper}_i)@f$.
 * Identity when @p u already lies in the box.
 *
 * @param u      Desired command (NU)
 * @param bounds Box [lower, upper](NU)
 * @return Projected command
 */
template<size_t NU, typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr ColVec<NU, T> project_box(const ColVec<NU, T>& u, const Bounds<NU, T>& bounds) {
    return bounds.saturate(u);
}

// =============================================================================
// Affine projection (QP)
// =============================================================================

/**
 * @brief Result of an affine command projection
 *
 * @tparam NU Number of inputs
 * @tparam T  Scalar type
 */
template<size_t NU, typename T = double>
struct [[nodiscard]] CommandProjectionResult {
    ColVec<NU, T>    u{};                                     ///< Projected command; on failure, @c u_des from project_affine and the last safe command from ActionGovernor::filter
    bool             success{false};                          ///< true if the QP found a feasible minimizer
    bool             modified{false};                         ///< true if @c u differs from the desired command
    design::QPStatus status{design::QPStatus::MaxIterations}; ///< Underlying QP status

    template<typename U>
    [[nodiscard]] constexpr CommandProjectionResult<NU, U> as() const {
        return CommandProjectionResult<NU, U>{
            u.template as<U>(),
            success,
            modified,
            status,
        };
    }
};

namespace design {

/**
 * @brief Project @p u_des onto the polyhedron A u ≤ b (Euclidean)
 *
 * Solves
 * @f[
 *   \min_u \tfrac12 \|u - u_{\mathrm{des}}\|^2
 *   \quad\text{s.t.}\quad A u \le b
 * @f]
 * by the active set of @ref solve_qp with @f$H = I@f$, @f$f = -u_{\mathrm{des}}@f$, on the
 * known factor of I (detail::IdentityFactor): no factorization and no triangular solve per
 * call, and no multiplier per row formed. Identity when @p u_des already satisfies the
 * inequalities. Rows of @p b at the unbounded sentinel are ignored (see unbounded_bound).
 *
 * On failure (infeasible / non-convergence), @c u is left as @p u_des and
 * @c success is false. ActionGovernor's filter() and operator() are fail-closed:
 * they return the last successful projection (zero until the first success).
 *
 * @note Compare with a one-step action governor / command filter.
 * @see solve_qp, Ames et al. (ECC 2019), Gurriet et al.
 *
 * @param u_des  Desired command (NU)
 * @param A      Inequality matrix (NI × NU), rows aᵢᵀ u ≤ bᵢ
 * @param b      Inequality bounds (NI)
 * @param max_iterations  Active-set budget (default 10·(NU+NI))
 * @return CommandProjectionResult with projected @c u and status
 */
template<size_t NU, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr CommandProjectionResult<NU, T> project_affine(
    const ColVec<NU, T>&     u_des,
    const Matrix<NI, NU, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations = 10 * (NU + NI)
) {
    CommandProjectionResult<NU, T> out{};
    out.u = u_des;

    // min ½‖u − u_des‖² = ½ uᵀu − u_desᵀu + const  →  H = I, f = −u_des
    constexpr Matrix<NU, NU, T> H = Matrix<NU, NU, T>::identity();
    ColVec<NU, T>               f{};
    for (size_t i = 0; i < NU; ++i) {
        f(i) = -u_des(i);
    }

    constexpr damp::array<detail::qp_row_t<NI>, (NU < NI) ? NU : NI> no_hint{};
    const auto                                                       rows = detail::QPRows<NU, NI, T>::template of<false>(A); // A may change on every call: each row alone
    const auto                                                       qp = detail::gi_active_set<false>(H, detail::IdentityFactor<NU, T>{}, f, A, b, rows, max_iterations, no_hint, 0);
    out.status = qp.status;
    out.success = qp.success;
    if (qp.success) {
        out.u = qp.x;
        constexpr T tol = damp::default_tol<T>();
        for (size_t i = 0; i < NU; ++i) {
            if (damp::abs(qp.x(i) - u_des(i)) > tol) {
                out.modified = true;
                break;
            }
        }
    }
    return out;
}

/**
 * @brief One affine row from a relative-degree-1 CBF condition
 *
 * For @f$\dot x = f(x) + g(x) u@f$ and barrier @f$h(x)@f$ (safe set
 * @f$\{h \ge 0\}@f$) of relative degree one, the CBF inequality
 * @f[
 *   \dot h(x,u) = L_f h(x) + L_g h(x)\, u \;\ge\; -\alpha\, h(x)
 * @f]
 * rearranges to the affine constraint
 * @f[
 *   \bigl(-L_g h\bigr)\, u \;\le\; L_f h + \alpha\, h.
 * @f]
 *
 * @see Ames et al., "Control Barrier Functions: Theory and Applications,"
 *      ECC 2019, https://doi.org/10.23919/ECC.2019.8796030
 *
 * @tparam NU Number of inputs
 * @tparam T  Scalar type
 */
template<size_t NU, typename T = double>
struct CBFConstraint {
    Matrix<1, NU, T> A{}; ///< Single row: (−L_g h) u ≤ b
    ColVec<1, T>     b{}; ///< L_f h + α h
};

/**
 * @brief Build a relative-degree-1 CBF inequality row
 *
 * @param Lg_h   Control Lie derivative L_g h (NU); (L_g h)ᵢ = ∇hᵀ g_·i
 * @param Lf_h   Drift Lie derivative L_f h = ∇hᵀ f
 * @param h      Barrier value h(x) (safe when ≥ 0)
 * @param alpha  Class-𝒦 gain α > 0 (default 1)
 * @return CBFConstraint with @c A and @c b ready for @ref project_affine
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

} // namespace design

/**
 * @brief Runtime action governor — QP projection of u_des onto A u ≤ b
 *
 * Stores a fixed (or tick-updated) inequality set, its limits(), and projects each call via
 * @ref design::project_affine. limits() and set_limits(lim) read and move the polyhedron, as every
 * runtime's limits are read and moved; set_limits(b) moves only b (a state-dependent b(x), fixed
 * normals). Default scalar type is @c float for embedded deployment; for design-time checks
 * prefer @c double via @ref design::project_affine.
 *
 * @tparam NU Number of inputs (keep small: 1–4)
 * @tparam NI Number of inequality rows
 * @tparam T  Scalar type (default float)
 *
 * @see design::project_affine, design::cbf_relative_degree_1
 * @see Ames et al., ECC 2019; Gurriet et al., action governors
 */
template<size_t NU, size_t NI, typename T = float>
    requires damp::is_floating_point_v<T>
class ActionGovernor {
public:
    /** @brief The polyhedron A u ≤ b the governor projects onto: its limits. */
    struct Limits {
        Matrix<NI, NU, T> A{}; ///< The rows' normals, aᵢᵀ u ≤ bᵢ
        ColVec<NI, T>     b{}; ///< The rows' bounds; a row at design::unbounded_bound() is skipped
    };

    constexpr ActionGovernor() = default;

    /** @brief Onto the polyhedron @p A u ≤ @p b. */
    constexpr ActionGovernor(const Matrix<NI, NU, T>& A, const ColVec<NI, T>& b) : lim_{A, b} {}

    /** @brief The polyhedron A u ≤ b in force. */
    [[nodiscard]] constexpr const Limits& limits() const { return lim_; }

    /**
     * @brief Move the polyhedron: A and b both
     * @return false, nothing changed, for an entry of A or b that is not finite (a row is
     *         unbounded at design::unbounded_bound(), never at +Inf)
     */
    [[nodiscard]] constexpr bool set_limits(const Limits& lim) {
        if (!finite(lim.A) || !finite(lim.b)) {
            return false;
        }
        lim_ = lim;
        return true;
    }

    /**
     * @brief Move only the bounds b, the normals A kept (a state-dependent b(x))
     * @return false, nothing changed, for an entry that is not finite
     */
    [[nodiscard]] constexpr bool set_limits(const ColVec<NI, T>& b) {
        if (!finite(b)) {
            return false;
        }
        lim_.b = b;
        return true;
    }

    /**
     * @brief Project @p u_des onto the stored polyhedron
     * @return CommandProjectionResult; on failure @c success is false and @c u is the last safe
     *         command (@ref last_safe, zero until the first success), never the unprojected @p u_des
     *
     * Updates the fail-closed hold (@ref last_safe) when @c success is true.
     */
    [[nodiscard]] constexpr CommandProjectionResult<NU, T> filter(const ColVec<NU, T>& u_des) {
        return hold(design::project_affine(u_des, lim_.A, lim_.b));
    }

    /**
     * @brief Project @p u_des with a one-shot bound vector @p b
     *
     * Does not overwrite the stored b. Useful when @f$b = b(x)@f$ changes
     * every tick (e.g. CBF) while @f$A@f$ is fixed or also moved by
     * @ref set_limits. Fail-closed like filter(u_des).
     */
    [[nodiscard]] constexpr CommandProjectionResult<NU, T> filter(
        const ColVec<NU, T>& u_des,
        const ColVec<NI, T>& b
    ) {
        return hold(design::project_affine(u_des, lim_.A, b));
    }

    /**
     * @brief Project with full (A,b) for this tick only; fail-closed like filter(u_des)
     */
    [[nodiscard]] constexpr CommandProjectionResult<NU, T> filter(
        const ColVec<NU, T>&     u_des,
        const Matrix<NI, NU, T>& A,
        const ColVec<NI, T>&     b
    ) {
        return hold(design::project_affine(u_des, A, b));
    }

    /**
     * @brief Fail-closed projection: the command of @ref filter (last successful @c u, else zero if none yet)
     *
     * Prefer @ref filter when the caller must observe QP failure. With one input the command is a
     * number, as a law's is.
     */
    [[nodiscard]] constexpr damp::conditional_t<NU == 1, T, ColVec<NU, T>> operator()(const ColVec<NU, T>& u_des) {
        if constexpr (NU == 1) {
            return filter(u_des).u(0);
        } else {
            return filter(u_des).u;
        }
    }

    /** @brief The projection of a one-input law's command, a number: operator() of it. */
    [[nodiscard]] constexpr T operator()(T u_des)
        requires(NU == 1)
    {
        return (*this)(ColVec{u_des});
    }

    /** @brief Last successful projection (zero until the first success). */
    [[nodiscard]] constexpr const ColVec<NU, T>& last_safe() const { return last_safe_; }

    /**
     * @brief Convert constraint storage; fail-closed hold restarts empty (design-time convert)
     *
     * The bounds convert as Bounds::as converts an end (detail::bound_as): a disabled row (b at or
     * past the unbounded sentinel), and a finite b past a narrower U's range, map to U's sentinel
     * rather than overflowing it, and a NaN or ±Inf b stays one, for the solve to refuse.
     */
    template<typename U>
    [[nodiscard]] constexpr ActionGovernor<NU, NI, U> as() const {
        return ActionGovernor<NU, NI, U>{lim_.A.template as<U>(), detail::convert_bounds<U>(lim_.b)};
    }

private:
    /** @brief Fail closed: record a successful projection, or replace a failed one's command with the hold. */
    [[nodiscard]] constexpr CommandProjectionResult<NU, T> hold(CommandProjectionResult<NU, T> res) {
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
