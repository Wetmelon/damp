// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file integrator.hpp
 * @brief Integrates an ODE with a fixed step: Euler, BDF2, TR-BDF2, trapezoidal, Runge–Kutta, and Dormand–Prince. */

#include "damp/backend.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"

namespace damp::sim {

namespace detail {

/**
 * @brief Fixed-point iteration y ← g(y) for the implicit nonlinear steps
 *
 * Stops when the update falls below NX·64·eps·‖y‖ — relative, so the result
 * does not depend on the units of the state. Converges only while the step is
 * contractive (h·Lipschitz(f) times the method's implicit weight < 1); it is not
 * a stiff (Newton) solver.
 *
 * @return The converged iterate, or nullopt after @p max_iter sweeps without
 *         convergence or on a non-finite iterate
 */
template<size_t NX, typename T, typename G>
[[nodiscard]] constexpr damp::optional<ColVec<NX, T>> fixed_point(const G& g, ColVec<NX, T> y, size_t max_iter = 50) {
    const T rel_tol = static_cast<T>(NX) * T{64} * eps<T>();
    for (size_t i = 0; i < max_iter; ++i) {
        const ColVec<NX, T> y_next = g(y);
        const T             step = (y_next - y).norm();
        const T             size = y_next.norm();
        if (!damp::isfinite(step) || !damp::isfinite(size)) {
            return damp::nullopt;
        }
        y = y_next;
        if (step <= rel_tol * size) {
            return y;
        }
    }
    return damp::nullopt;
}

} // namespace detail

/**
 * @struct IntegrationResult
 * @brief Result of an integration step
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct [[nodiscard]] IntegrationResult {
    ColVec<NX, T> x{};           ///< State at the end of the step (the start state when !success)
    ColVec<NX, T> error{};       ///< Unscaled embedded local-error vector (zeros for fixed-step methods)
    bool          success{true}; ///< false when an implicit stage did not converge, I − αhA is singular, or the exponential failed
};

/**
 * @brief Keeps a step of a first-same-as-last pair with its stages, for the next step and the dense output
 *
 * The last stage is f at the step's end, the first stage of the next step while f and the state
 * are unchanged. The stages also give the pair's dense output over the step, at no evaluation of f.
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 * @tparam NS Number of stages
 */
template<size_t NX, typename T, size_t NS>
struct [[nodiscard]] FsalStep {
    IntegrationResult<NX, T>       result{}; ///< The step: the state at its end and the embedded error
    damp::array<ColVec<NX, T>, NS> k{};      ///< The stages, k[0] = f(t, x) and k[NS − 1] = f(t + h, x⁺)

    /** @brief Returns f at the step's end, the first stage of the next step. */
    [[nodiscard]] constexpr const ColVec<NX, T>& last_stage() const { return k[NS - 1]; }
};

namespace detail {

/** @brief The step that failed: the start state, success false. */
template<size_t NX, typename T>
constexpr IntegrationResult<NX, T> failed_step(const ColVec<NX, T>& x) {
    return IntegrationResult<NX, T>{x, {}, false};
}

/**
 * @brief I − s·A for an implicit step, a diagonal entry that is the roundoff of its two terms stored as 0
 *
 * 1 − s·aᵢᵢ within 16·eps·(1 + |s·aᵢᵢ|) of zero (the floor lu_decomposition() uses for one term)
 * cannot be told from 0: 1 − 0.1·10 is 0, or −5.6e-17 when the multiply and subtract are fused.
 * Stored as 0, an I − s·A singular to working precision is refused by the solve on every target,
 * which measures cancellation against the entries it is given, not the terms that formed them.
 */
template<size_t NX, typename T>
constexpr Matrix<NX, NX, T> identity_minus(T s, const Matrix<NX, NX, T>& A) {
    Matrix<NX, NX, T> M = -(s * A);
    for (size_t i = 0; i < NX; ++i) {
        const T sa = s * A(i, i);
        M(i, i) = T{1} - sa;
        if (!(damp::abs(M(i, i)) > T{16} * eps<T>() * (T{1} + damp::abs(sa)))) {
            M(i, i) = T{0};
        }
    }
    return M;
}

/** @brief The implicit step from a fixed-point solve, or a failed step when it does not converge. */
template<size_t NX, typename T>
constexpr IntegrationResult<NX, T> implicit_step(const damp::optional<ColVec<NX, T>>& y, const ColVec<NX, T>& x) {
    return y ? IntegrationResult<NX, T>{*y, {}} : failed_step(x);
}

} // namespace detail

/**
 * @brief Integrator that reports a genuine embedded local-error estimate
 *
 * Every integrator's `evolve` returns IntegrationResult with an `error`
 * vector; fixed-step methods leave that vector zero. Wrapping those in
 * AdaptiveStepSolver would silently freeze the step size at the initial
 * guess (scale stays 1 forever). Opt-in traits pin the real pairs:
 *
 * - `provides_embedded_error = true`
 * - `error_order` — local error scales as O(h^{error_order}); the adaptive
 *   controller uses exponent `1/error_order`
 *
 * The error vector is the unscaled embedded difference (e.g. x5 − x̂4 for
 * DP45). AdaptiveStepSolver applies SciPy-style atol/rtol weighting.
 *
 * | Method   | Role                         | MATLAB® |
 * |----------|------------------------------|--------|
 * | DP45     | Non-stiff default (order 5)  | ode45  |
 * | RK23     | Cheap non-stiff (order 3)    | ode23  |
 * | TRBDF2   | L-stable in the LTI overload (order 2); fixed-point stages under the solvers | ode23tb|
 *
 * Prefer adaptive_solve for one-liners; AdaptiveStepSolver when you
 * need events, zero-crossings, or callbacks.
 *
 * @tparam I  Integrator type
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<typename I, size_t NX, typename T>
concept AdaptiveStepIntegrator = requires {
    requires I::provides_embedded_error;
    { I::error_order } -> damp::convertible_to<int>;
    requires I::error_order > 0;
} && requires(const I& i, ColVec<NX, T> (*f)(T, const ColVec<NX, T>&), const ColVec<NX, T>& x, T t, T h) {
    { i.evolve(f, x, t, h) } -> damp::convertible_to<IntegrationResult<NX, T>>;
};

namespace detail {

/**
 * @brief An explicit pair whose last stage is the next step's first (FSAL), with a dense output
 *
 * `evolve(f, x, t, h, k1)` takes f(t, x) and returns an FsalStep, and `dense_output(x, h, step, θ)`
 * gives the state at t + θh from that step's stages. The solvers reuse the stage and locate events
 * on the dense output.
 */
template<typename I, size_t NX, typename T>
concept FsalPair = requires(const I& i, ColVec<NX, T> (*f)(T, const ColVec<NX, T>&), const ColVec<NX, T>& x, T t, T h) {
    { I::dense_output(x, h, i.evolve(f, x, t, h, x), t) } -> damp::convertible_to<ColVec<NX, T>>;
    { i.evolve(f, x, t, h, x).last_stage() } -> damp::convertible_to<ColVec<NX, T>>;
};

} // namespace detail

/**
 * @brief Discrete-time integrator (no integration, just one step)
 *
 * Applies an already-discretized state-space update directly; use this when
 * A and B are discrete-time matrices rather than a continuous plant.
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct Discrete {
    /**
     * @brief Advances an already-discrete system one step: x_{n+1} = A x_n + B u_n.
     *
     * No integration is performed; A and B are treated as discrete-time
     * matrices (e.g. already produced by @ref damp::discretize).
     *
     * @param A     Discrete system matrix
     * @param B     Discrete input matrix
     * @param x     Current state
     * @param u     Current input
     *
     * @return      Next state and error estimate (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u) const {
        return {A * x + B * u, {}};
    }
};

/**
 * @brief Exact integrator for LTI systems
 *
 * Uses the matrix exponential of the augmented [A B; 0 0] matrix to advance
 * the state with zero truncation error, assuming u is held constant over h
 * (zero-order hold). Exact but more expensive per step than the explicit
 * methods below.
 *
 * @note Compare with MATLAB®'s expm() applied to the augmented matrix, or c2d(sys, h, 'zoh') followed by one discrete step.
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct Exact {

    /**
     * @brief Evolves an LTI system's state exactly over step h
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Input (held constant over the duration of the step)
     * @param h     [s] Step size
     *
     * @return      Next state and error estimate (always 0); success false, with the start
     *              state, if the exponential fails (a non-finite entry)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        // Augmented matrix
        Matrix<NX + NU, NX + NU, T> M = Matrix<NX + NU, NX + NU, T>::zeros();

        mat::block<NX, NX>(M, 0, 0) = A;
        mat::block<NX, NU>(M, 0, NX) = B;

        // Matrix exponential
        const auto expM = mat::expm(Matrix<NX + NU, NX + NU, T>(M * h));
        if (!expM) {
            return detail::failed_step(x);
        }

        // Extract blocks
        auto expAh = mat::block<NX, NX>(*expM, 0, 0);
        auto Gamma = mat::block<NX, NU>(*expM, 0, NX);

        // Exact update
        ColVec<NX, T> x_next = expAh * x + Gamma * u;

        return {x_next, {}};
    }
};

/**
 * @brief Forward Euler integrator
 *
 * Fixed-step, explicit, 1st-order accurate:
 *
 *     x_{n+1} = x_n + h f(t_n, x_n)
 *
 * Cheapest method available (one function evaluation per step) but least
 * accurate and only conditionally stable; use small step sizes, especially
 * for stiff systems.
 *
 * @note Compare with MATLAB®/Simulink®'s ode1() fixed-step (explicit Euler) solver.
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct ForwardEuler {

    /**
     * @brief Evolves a nonlinear system's state by Forward Euler
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    constexpr IntegrationResult<NX, T> evolve(const auto& f, const ColVec<NX, T>& x, T t, T h) const {
        return {x + h * f(t, x), {}};
    }

    /**
     * @brief Evolves an LTI system's state by Forward Euler: x_{n+1} = x_n + h(A x_n + B u_n)
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Current input
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        return {x + h * (A * x + B * u), {}};
    }
};

/**
 * @brief Semi-implicit (symplectic) Euler for mechanical systems
 *
 * Fixed-step, explicit, 1st-order accurate. State is stacked as
 * `x = [q; v]` with `NQ = NX/2` configuration coordinates and `NQ` velocities.
 * One step is
 *
 *     v_{n+1} = v_n + h a(t_n, q_n, v_n)
 *     q_{n+1} = q_n + h v_{n+1}
 *
 * where `a` is the lower half of `f(t, x)`. Position is advanced with the
 * *updated* velocity, so the method is symplectic on separable Hamiltonians
 * and keeps energy error bounded over long horizons (unlike Forward Euler,
 * which drifts monotonically). Requires even `NX` and the mechanical
 * partitioning above — not a general ODE solver.
 *
 * @see "Geometric Numerical Integration" (Hairer, Lubich & Wanner, 2006), §1.1
 *
 * @tparam NX Number of states (must be even: NQ + NQ)
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct SymplecticEuler {
    static_assert(NX % 2 == 0, "SymplecticEuler requires even NX (state = [q; v])");
    static constexpr size_t NQ = NX / 2;

    /**
     * @brief Evolves an LTI mechanical system one symplectic-Euler step
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state [q; v]
     * @param u     Input (held constant over the step)
     * @param h     [s] Step size
     *
     * @return      Next state and error estimate (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        auto f = [&](T, const ColVec<NX, T>& xx) { return A * xx + B * u; };
        return evolve(f, x, T{0}, h);
    }

    /**
     * @brief Evolves a nonlinear mechanical system one symplectic-Euler step
     *
     * @param f     Right-hand side: dx/dt = f(t, x) = [v_expected; a]; only `a` is used
     * @param x     Current state [q; v]
     * @param t     [s] Current time
     * @param h     [s] Step size
     *
     * @return      Next state and error estimate (always 0)
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        const ColVec<NX, T> fx = f(t, x);
        ColVec<NX, T>       x_next = x;
        for (size_t i = 0; i < NQ; ++i) {
            x_next[NQ + i] = x[NQ + i] + h * fx[NQ + i]; // v ← v + h a
        }
        for (size_t i = 0; i < NQ; ++i) {
            x_next[i] = x[i] + h * x_next[NQ + i]; // q ← q + h v_new
        }
        return {x_next, {}};
    }
};

/**
 * @brief Backward Euler integrator
 *
 * Implicit, 1st-order accurate:
 *
 *     x_{n+1} = x_n + h f(t_{n+1}, x_{n+1})
 *
 * A-stable, so the LTI overload remains stable at large step sizes for stiff
 * systems where Forward Euler would diverge, at the cost of a linear solve per
 * step. The nonlinear overload solves the implicit equation by fixed-point
 * iteration, which converges only while h·Lipschitz(f) < 1 — it does not
 * inherit A-stability on stiff problems (use the LTI overload there).
 *
 * @note Compare with MATLAB®/Simulink®'s ode1be() / implicit Euler fixed-step solver.
 * @see "Solving Ordinary Differential Equations II: Stiff and Differential-Algebraic Problems" (Hairer & Wanner, 1996)
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct BackwardEuler {

    /**
     * @brief Evolves an LTI system's state by Backward Euler: (I − hA)x_{n+1} = x_n + hBu_n
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Current input
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        // (I − hA)·x_next = x + hBu  (Backward Euler implicit step).
        const auto x_next = mat::solve(detail::identity_minus(h, A), x + h * B * u);
        return x_next ? IntegrationResult<NX, T>{*x_next, {}} : detail::failed_step(x);
    }

    /**
     * @brief Evolves a nonlinear system's state by Backward Euler, solved by
     *        fixed-point iteration on y_{n+1} = x_n + h f(t_{n+1}, y_{n+1})
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    constexpr IntegrationResult<NX, T> evolve(const auto& f, const ColVec<NX, T>& x, T t, T h) const {
        // Explicit-Euler predictor, then iterate y = x + h f(t+h, y).
        const auto g = [&](const ColVec<NX, T>& y) { return ColVec<NX, T>(x + h * f(t + h, y)); };
        return detail::implicit_step(detail::fixed_point<NX, T>(g, x + h * f(t, x)), x);
    }
};

/**
 * @brief Backward Differentiation Formula 2 (BDF2) integrator
 *
 * Implicit, 2-step, 2nd-order accurate:
 *
 *     x_{n+1} = (4/3)x_n − (1/3)x_{n-1} + (2/3)h f(t_{n+1}, x_{n+1})
 *
 * A-stable multistep method; more accurate than Backward Euler for the same
 * step size on stiff problems, at the cost of keeping one step of history.
 * The first step has no x_{n-1} yet and falls back to Backward Euler. The
 * coefficients assume a constant step h — call reset() after changing h or
 * after a discontinuity in x. The nonlinear overload uses fixed-point
 * iteration (contractive only while (2/3)h·Lipschitz(f) < 1).
 *
 * @note Compare with MATLAB®'s ode15s() in fixed-order-2, fixed-step mode.
 * @see "Solving Ordinary Differential Equations II: Stiff and Differential-Algebraic Problems" (Hairer & Wanner, 1996)
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct BDF2 {
    constexpr BDF2() = default;

    // BDF2 coefficients: x_{n+1} = (4/3)*x_n - (1/3)*x_{n-1} + (2/3)*h*f(t_{n+1}, x_{n+1})
    static constexpr T c0 = T{4} / T{3};  ///< Coefficient for x_n
    static constexpr T c1 = T{-1} / T{3}; ///< Coefficient for x_{n-1}
    static constexpr T c2 = T{2} / T{3};  ///< Coefficient for h·f

    /**
     * @brief Evolves an LTI system's state by BDF2
     *
     * First step falls back to Backward Euler (no x_{n-1} history yet);
     * subsequent steps use the BDF2 formula above, solved implicitly since
     * x_{n+1} appears on both sides.
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Current input
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        if (first_step) {
            // Use Backward Euler for first step
            const auto x_next = mat::solve(detail::identity_minus(h, A), x + h * B * u);
            if (!x_next) {
                return detail::failed_step(x);
            }
            x_prev = x;
            first_step = false;
            return {*x_next, {}};
        }

        // BDF2: (I - (2/3)*h*A)*x_{n+1} = (4/3)*x_n - (1/3)*x_{n-1} + (2/3)*h*B*u
        Matrix     lhs = detail::identity_minus(c2 * h, A);
        ColVec     rhs = c0 * x + c1 * x_prev + c2 * h * B * u;
        const auto x_next = mat::solve(lhs, rhs);
        if (!x_next) {
            return detail::failed_step(x);
        }
        x_prev = x;
        return {*x_next, {}};
    }

    /**
     * @brief Evolves a nonlinear system's state by BDF2, solved by fixed-point
     *        iteration on y_{n+1} = (4/3)x_n − (1/3)x_{n-1} + (2/3)h f(t_{n+1}, y_{n+1})
     *
     * First step falls back to Backward Euler (no x_{n-1} history yet).
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        if (first_step) {
            // Backward Euler for the first step (no x_{n-1} yet).
            const auto step = BackwardEuler<NX, T>{}.evolve(f, x, t, h);
            if (step.success) {
                x_prev = x;
                first_step = false;
            }
            return step;
        }

        // BDF2: y = (4/3)x_n − (1/3)x_{n−1} + (2/3)h f(t_{n+1}, y), by fixed-point iteration.
        const ColVec<NX, T> base = c0 * x + c1 * x_prev;
        const auto          g = [&](const ColVec<NX, T>& y) { return ColVec<NX, T>(base + c2 * h * f(t + h, y)); };
        const auto          step = detail::implicit_step(detail::fixed_point<NX, T>(g, base), x);
        if (step.success) {
            x_prev = x;
        }
        return step;
    }

    /**
     * @brief Discard multistep history and restart from Backward Euler on
     *        the next call to evolve() (e.g. after a discontinuity in x)
     */
    void reset() const {
        first_step = true;
    }

private:
    mutable ColVec<NX, T> x_prev{};         ///< The state a step before, x_{n−1}
    mutable bool          first_step{true}; ///< No x_{n−1} yet: the next step is Backward Euler's
};

/**
 * @brief TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme)
 *
 * One-step, 2nd-order, L-stable (γ = 2 − √2) in the LTI overload; the nonlinear
 * overload solves each stage by fixed-point iteration, which converges only while
 * (γh/2)·Lipschitz(f) < 1. Stage 1 advances to t_n + γh by
 * the trapezoidal rule; stage 2 finishes with BDF2 on {x_n, x_γ, x_{n+1}}.
 * Both stages share the iteration matrix I − (γh/2)A (two LTI solves, same
 * LHS). No multistep history — no `reset()` after discontinuities (unlike
 * BDF2). In the LTI overload, prefer this over Trapezoidal on very stiff modes
 * (Trapezoidal only A-stable and can ring) and over BDF2 when the plant switches.
 *
 * Embedded 3rd-order companion (Hosea–Shampine): reuses f at {t_n, t_γ, t_{n+1}}
 * so the error estimate is free of extra stages; local error ~ O(h³). Usable
 * fixed-step by ignoring `error`, or under AdaptiveStepSolver / adaptive_solve.
 * The solvers call the nonlinear overload, whose fixed-point stages bound the step
 * by the stiffness as an explicit method's stability does: on a stiff problem it
 * takes more steps than DP45, and the L-stability holds for the LTI overload only.
 *
 * @note Compare with MATLAB®'s ode23tb().
 * @see "Analysis and implementation of TR-BDF2" (Hosea & Shampine, 1996)
 * @see Bank et al., "Transient simulation of silicon devices and circuits" (1985)
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct TRBDF2 {
    /** @brief Opt-in for @ref AdaptiveStepIntegrator */
    static constexpr bool provides_embedded_error = true;
    /** @brief Local error scales as O(h³) (embedded 2/3 pair) */
    static constexpr int error_order = 3;

    /**
     * @brief Evolves an LTI system's state by TR-BDF2
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Input (held constant over the step)
     * @param h     [s] Step size
     *
     * @return      2nd-order next state and embedded 3rd-order error estimate
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        // γ = 2 − √2 ⇒ L-stable; both stages share M = I − (γh/2) A.
        const T g = T{2} - damp::sqrt(T{2});
        const T gh2 = g * h * static_cast<T>(0.5);
        const T c_g = T{1} / (g * (T{2} - g));
        const T c_n = -((T{1} - g) * (T{1} - g)) / (g * (T{2} - g));

        const Matrix I = Matrix<NX, NX, T>::identity();
        const Matrix M = detail::identity_minus(gh2, A);

        // Stage 1 — trapezoidal over [t, t+γh]
        const auto x_gamma_opt = mat::solve(M, (I + gh2 * A) * x + (g * h) * (B * u));
        if (!x_gamma_opt) {
            return detail::failed_step(x);
        }
        const ColVec<NX, T> x_gamma = *x_gamma_opt;

        // Stage 2 — BDF2 to t+h
        const auto x_next_opt = mat::solve(M, c_g * x_gamma + c_n * x + gh2 * (B * u));
        if (!x_next_opt) {
            return detail::failed_step(x);
        }
        const ColVec<NX, T> x_next = *x_next_opt;

        const ColVec<NX, T> f0 = A * x + B * u;
        const ColVec<NX, T> fg = A * x_gamma + B * u;
        const ColVec<NX, T> f1 = A * x_next + B * u;
        return IntegrationResult<NX, T>{x_next, embedded_error(h, g, c_g, f0, fg, f1)};
    }

    /**
     * @brief Evolves a nonlinear system's state by TR-BDF2 with embedded error
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time
     * @param h     [s] Step size
     *
     * @return      2nd-order next state and unscaled embedded error x₂ − x̂₃
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        const T g = T{2} - damp::sqrt(T{2});
        const T gh2 = g * h * static_cast<T>(0.5);
        const T c_g = T{1} / (g * (T{2} - g));
        const T c_n = -((T{1} - g) * (T{1} - g)) / (g * (T{2} - g));
        const T t_g = t + g * h;

        // Working vectors are locals (see DP45) so evolve() stays re-entrant.
        const ColVec<NX, T> f0 = f(t, x);
        // Stage 1 — trapezoidal fixed-point: y = x + (γh/2)(f(t,x) + f(t_γ,y)),
        // explicit-Euler predictor over γh.
        const auto g1 = [&](const ColVec<NX, T>& y) { return ColVec<NX, T>(x + gh2 * (f0 + f(t_g, y))); };
        const auto x_gamma_opt = detail::fixed_point<NX, T>(g1, x + (g * h) * f0);
        if (!x_gamma_opt) {
            return detail::failed_step(x);
        }
        const ColVec<NX, T> x_gamma = *x_gamma_opt;

        // Stage 2 — BDF2 fixed-point: y = c_g x_γ + c_n x + (γh/2) f(t+h, y)
        const ColVec<NX, T> base = c_g * x_gamma + c_n * x;
        const auto          g2 = [&](const ColVec<NX, T>& y) { return ColVec<NX, T>(base + gh2 * f(t + h, y)); };
        const auto          x_next_opt = detail::fixed_point<NX, T>(g2, base);
        if (!x_next_opt) {
            return detail::failed_step(x);
        }
        const ColVec<NX, T> x_next = *x_next_opt;

        const ColVec<NX, T> fg = f(t_g, x_gamma);
        const ColVec<NX, T> f1 = f(t + h, x_next);
        return IntegrationResult<NX, T>{x_next, embedded_error(h, g, c_g, f0, fg, f1)};
    }

private:
    /** @brief Hosea–Shampine embedded 3rd-order companion: e = β − b on stages {0, γ, 1}. */
    static constexpr ColVec<NX, T> embedded_error(T h, T g, T c_g, const ColVec<NX, T>& f0, const ColVec<NX, T>& fg, const ColVec<NX, T>& f1) {
        // Order conditions Σb=1, Σb c=1/2, Σb c²=1/3 at c ∈ {0, γ, 1}.
        const T b2 = (T{-1} / T{6}) / (g * (g - T{1}));
        const T b3 = static_cast<T>(0.5) - b2 * g;
        const T b1 = T{1} - b2 - b3;

        // TR-BDF2 weights: x₂ = x + h Σ βᵢ fᵢ with β₁ = β₂ = c_g·γ/2, β₃ = γ/2.
        const T beta1 = c_g * (g * static_cast<T>(0.5));
        const T beta2 = beta1;
        const T beta3 = g * static_cast<T>(0.5);
        return h * ((beta1 - b1) * f0 + (beta2 - b2) * fg + (beta3 - b3) * f1);
    }
};

/**
 * @brief Trapezoidal (Tustin) integrator
 *
 * Implicit, 2nd-order accurate, A-stable:
 *
 *     x_{n+1} = x_n + (h/2)(f(t_n, x_n) + f(t_{n+1}, x_{n+1}))
 *
 * Averages the slope at the start and end of the step; good accuracy and
 * (in the LTI overload) stability across a wide range of problems, including
 * stiff ones, without the numerical damping Backward Euler introduces.
 *
 * @note Compare with MATLAB®'s c2d(sys, h, 'tustin') applied per step.
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), §8.3
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct Trapezoidal {
    /**
     * @brief Evolves an LTI system's state by the trapezoidal rule:
     *        (I − ½hA)x_{n+1} = (I + ½hA)x_n + hBu_n
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Current input
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        const Matrix I = Matrix<NX, NX, T>::identity();
        const T      h2 = h / T{2};
        // (I − ½hA)·x_next = (I + ½hA)·x + hBu  (trapezoidal / Tustin implicit step).
        const auto x_next = mat::solve(detail::identity_minus(h2, A), (I + h2 * A) * x + h * B * u);
        return x_next ? IntegrationResult<NX, T>{*x_next, {}} : detail::failed_step(x);
    }

    /**
     * @brief Evolves a nonlinear system's state by the (implicit) trapezoidal rule
     *
     * Solves x_{n+1} = x_n + (h/2)(f(t_n, x_n) + f(t_n+h, x_{n+1})) by
     * fixed-point iteration from an explicit-Euler predictor, so it agrees with
     * the LTI overload. Contractive only while (h/2)·Lipschitz(f) < 1 (use
     * Heun for the explicit predictor-corrector variant).
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        const T             h2 = h / T{2};
        const ColVec<NX, T> f0 = f(t, x);
        const auto          g = [&](const ColVec<NX, T>& y) { return ColVec<NX, T>(x + h2 * (f0 + f(t + h, y))); };
        return detail::implicit_step(detail::fixed_point<NX, T>(g, x + h * f0), x);
    }
};

/**
 * @brief Classical 4th-order Runge-Kutta (RK4) integrator
 *
 * Fixed-step, explicit, 4th-order accurate. The standard general-purpose
 * choice when no error estimate is needed.
 *
 * @note Compare with MATLAB®/Simulink®'s ode4() fixed-step solver, not the adaptive ode45.
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct RK4 {
    /**
     * @brief Evolves an LTI system's state by RK4 (wraps the ODE form below)
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Input (held constant over the duration of the step)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        // RK4 for LTI system
        auto f = [&](T, const ColVec<NX, T>& xk) { return A * xk + B * u; };
        return evolve(f, x, T{0}, h);
    }

    /**
     * @brief Evolves a nonlinear system's state by RK4
     *
     *     k1 = f(t, x)
     *     k2 = f(t+h/2, x+h/2 k1)
     *     k3 = f(t+h/2, x+h/2 k2)
     *     k4 = f(t+h, x+h k3)
     *     x_{n+1} = x + (h/6)(k1 + 2k2 + 2k3 + k4)
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        const T             h2 = h / T{2};
        const ColVec<NX, T> k1 = f(t, x);
        const ColVec<NX, T> k2 = f(t + h2, x + h2 * k1);
        const ColVec<NX, T> k3 = f(t + h2, x + h2 * k2);
        const ColVec<NX, T> k4 = f(t + h, x + h * k3);
        return {x + (h / T{6}) * (k1 + T{2} * k2 + T{2} * k3 + k4), {}};
    }
};

/**
 * @brief Dormand-Prince 5(4) adaptive integrator — the ode45 pair
 *
 * Embedded 5th/4th-order explicit pair. Advances with the 5th-order solution
 * (local extrapolation) and returns the unscaled embedded difference
 *
 *     err = x5 − x̂4 = h Σᵢ (bᵢ − b̂ᵢ) kᵢ
 *
 * for step-size control (weighted by atol/rtol in AdaptiveStepSolver).
 * Seven stages; the pair is FSAL (the 7th stage equals the next step's first
 * stage). `evolve(f, x, t, h)` is stateless and costs seven evaluations of f;
 * `evolve(f, x, t, h, k1)` takes the first stage and returns every stage, so a
 * solver that carries the last one to the next step pays six, and
 * `dense_output` gives the state anywhere in the step from them. Also usable at
 * a fixed step (the error output is simply ignored), where it is 5th-order accurate.
 *
 * @note Compare with MATLAB®'s ode45(), which uses this exact pair.
 * @see "A family of embedded Runge-Kutta formulae" (Dormand & Prince, 1980),
 *      https://doi.org/10.1016/0771-050X(80)90013-3
 * @see "The MATLAB® ODE Suite" (Shampine & Reichelt, 1997), §2
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct DP45 {
    /** @brief Opt-in for @ref AdaptiveStepIntegrator */
    static constexpr bool provides_embedded_error = true;
    /** @brief Local error scales as O(h⁵) (embedded 5(4) pair) */
    static constexpr int error_order = 5;

    /**
     * @brief Evolves an LTI system's state by DP45 (wraps the ODE form below)
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Input (held constant over the duration of the step)
     * @param h     [s] Step size
     *
     * @return      5th-order next state and embedded error estimate
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        // Evolution of LTI system is a special case of generic ODE solver
        auto f = [&](T, const ColVec<NX, T>& xk) { return A * xk + B * u; };
        return evolve(f, x, T{0}, h);
    }

    /**
     * @brief Evolves a nonlinear system's state by the Dormand-Prince 5(4) pair,
     *        returning the 5th-order solution and the embedded error estimate
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      5th-order next state and unscaled embedded error x5 − x̂4
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        return evolve(f, x, t, h, f(t, x)).result;
    }

    /**
     * @brief Takes a step from its first stage and returns every stage, the last one f at the step's end.
     *
     * Six evaluations of f. The last stage is the next step's first while f and the state are
     * unchanged, and the stages give `dense_output` over the step.
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     * @param k1    f(t, x)
     *
     * @return      The step (5th-order next state and x5 − x̂4) and its seven stages
     */
    template<typename F>
    constexpr FsalStep<NX, T, 7> evolve(const F& f, const ColVec<NX, T>& x, T t, T h, const ColVec<NX, T>& k1) const {
        // Dormand-Prince 5(4) tableau (precomputed to avoid divisions in hot loop)
        constexpr T c2 = static_cast<T>(1.0 / 5.0), c3 = static_cast<T>(3.0 / 10.0), c4 = static_cast<T>(4.0 / 5.0),
                    c5 = static_cast<T>(8.0 / 9.0);
        constexpr T a21 = static_cast<T>(1.0 / 5.0);
        constexpr T a31 = static_cast<T>(3.0 / 40.0), a32 = static_cast<T>(9.0 / 40.0);
        constexpr T a41 = static_cast<T>(44.0 / 45.0), a42 = static_cast<T>(-56.0 / 15.0), a43 = static_cast<T>(32.0 / 9.0);
        constexpr T a51 = static_cast<T>(19372.0 / 6561.0), a52 = static_cast<T>(-25360.0 / 2187.0), a53 = static_cast<T>(64448.0 / 6561.0),
                    a54 = static_cast<T>(-212.0 / 729.0);
        constexpr T a61 = static_cast<T>(9017.0 / 3168.0), a62 = static_cast<T>(-355.0 / 33.0), a63 = static_cast<T>(46732.0 / 5247.0),
                    a64 = static_cast<T>(49.0 / 176.0), a65 = static_cast<T>(-5103.0 / 18656.0);

        // 5th-order weights (b2 = b7 = 0); the 7th stage sits at the solution (FSAL).
        constexpr T b1 = static_cast<T>(35.0 / 384.0), b3 = static_cast<T>(500.0 / 1113.0), b4 = static_cast<T>(125.0 / 192.0),
                    b5 = static_cast<T>(-2187.0 / 6784.0), b6 = static_cast<T>(11.0 / 84.0);

        // Error weights e = b − b̂ against the embedded 4th-order solution (e2 = 0).
        constexpr T e1 = static_cast<T>(71.0 / 57600.0), e3 = static_cast<T>(-71.0 / 16695.0), e4 = static_cast<T>(71.0 / 1920.0),
                    e5 = static_cast<T>(-17253.0 / 339200.0), e6 = static_cast<T>(22.0 / 525.0), e7 = static_cast<T>(-1.0 / 40.0);

        // Stages are locals. Returning views of member
        // stages was implicated in intermittent AVs under g++ 14 MinGW -O3 when
        // multiple adaptive_solve instantiations shared a TU; locals keep each
        // evolve() fully re-entrant and copy-clean.
        const ColVec<NX, T> k2 = f(t + c2 * h, x + h * a21 * k1);
        const ColVec<NX, T> k3 = f(t + c3 * h, x + h * (a31 * k1 + a32 * k2));
        const ColVec<NX, T> k4 = f(t + c4 * h, x + h * (a41 * k1 + a42 * k2 + a43 * k3));
        const ColVec<NX, T> k5 = f(t + c5 * h, x + h * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4));
        const ColVec<NX, T> k6 = f(t + h, x + h * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5));

        const ColVec<NX, T> x5 = x + h * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6);
        const ColVec<NX, T> k7 = f(t + h, x5); // FSAL stage — completes the embedded 4th-order comparison

        const ColVec<NX, T> err = h * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * k7);
        return FsalStep<NX, T, 7>{IntegrationResult<NX, T>{x5, err}, {k1, k2, k3, k4, k5, k6, k7}};
    }

    /**
     * @brief Returns the state at t + θh from a step's stages, the pair's continuous extension of order 4.
     *
     * The state is @f$x + h \sum_i b_i(\theta) k_i@f$ with quartic weights @f$b_i(\theta)@f$ that
     * reach the 5th-order weights at θ = 1. No evaluation of f; the solvers locate events on it.
     *
     * @param x     State at the step's start
     * @param h     [s] Step size the step took
     * @param step  The step, from evolve(f, x, t, h, k1)
     * @param theta Fraction of the step, in [0, 1]
     *
     * @return      The state at t + θh
     *
     * @note Compare with MATLAB®'s ntrp45() and SciPy's RK45 dense output, which use the same extension.
     * @see "Some practical Runge-Kutta formulas" (Shampine, 1986), Math. Comp. 46(173), §5
     */
    static constexpr ColVec<NX, T> dense_output(const ColVec<NX, T>& x, T h, const FsalStep<NX, T, 7>& step, T theta) {
        // b_i(θ) = θ (p1 + θ (p2 + θ (p3 + θ p4))); b_2 = 0 for every θ.
        const auto weight = [theta](double p1, double p2, double p3, double p4) {
            return theta * (static_cast<T>(p1) + theta * (static_cast<T>(p2) + theta * (static_cast<T>(p3) + theta * static_cast<T>(p4))));
        };
        const T     w1 = weight(1.0, -8048581381.0 / 2820520608.0, 8663915743.0 / 2820520608.0, -12715105075.0 / 11282082432.0);
        const T     w3 = weight(0.0, 131558114200.0 / 32700410799.0, -68118460800.0 / 10900136933.0, 87487479700.0 / 32700410799.0);
        const T     w4 = weight(0.0, -1754552775.0 / 470086768.0, 14199869525.0 / 1410260304.0, -10690763975.0 / 1880347072.0);
        const T     w5 = weight(0.0, 127303824393.0 / 49829197408.0, -318862633887.0 / 49829197408.0, 701980252875.0 / 199316789632.0);
        const T     w6 = weight(0.0, -282668133.0 / 205662961.0, 2019193451.0 / 616988883.0, -1453857185.0 / 822651844.0);
        const T     w7 = weight(0.0, 40617522.0 / 29380423.0, -110615467.0 / 29380423.0, 69997945.0 / 29380423.0);
        const auto& k = step.k;
        return x + h * (w1 * k[0] + w3 * k[2] + w4 * k[3] + w5 * k[4] + w6 * k[5] + w7 * k[6]);
    }
};

/**
 * @brief Heun's method (Improved Euler, RK2) integrator
 *
 * Fixed-step, explicit, 2nd-order accurate predictor-corrector: one Euler
 * predictor step followed by averaging its slope with the corrector slope.
 *
 * @note Compare with MATLAB®'s ode2() fixed-step solver.
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct Heun {
    /**
     * @brief Evolves an LTI system's state by Heun's method (wraps the ODE form below)
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Input (held constant over the duration of the step)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        auto f = [&](T, const ColVec<NX, T>& xk) { return A * xk + B * u; };
        return evolve(f, x, T{0}, h);
    }

    /**
     * @brief Evolves a nonlinear system's state by Heun's method
     *
     *     k1 = f(t, x)
     *     k2 = f(t+h, x+h k1)
     *     x_{n+1} = x + (h/2)(k1 + k2)
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        // Euler predictor, then average the start and predicted end slopes.
        const ColVec<NX, T> k1 = f(t, x);
        const ColVec<NX, T> k2 = f(t + h, x + h * k1);
        return {x + (h / T{2}) * (k1 + k2), {}};
    }
};

/**
 * @brief Bogacki-Shampine 2(3) adaptive integrator
 *
 * Embedded 2nd/3rd-order pair; returns the 3rd-order solution with the
 * difference against the 2nd-order solution as an error estimate. Cheaper
 * per step than DP45. The pair is FSAL: `evolve(f, x, t, h)` costs four
 * evaluations of f, and `evolve(f, x, t, h, k1)`, which takes the first stage
 * and returns the last, three; `dense_output` is the cubic Hermite interpolant
 * on the step's end values and slopes.
 *
 * @note Compare with MATLAB®'s ode23().
 * @see "A 3(2) pair of Runge-Kutta formulas" (Bogacki & Shampine, 1989)
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct RK23 {
    /** @brief Opt-in for @ref AdaptiveStepIntegrator */
    static constexpr bool provides_embedded_error = true;
    /** @brief Local error scales as O(h³) (embedded 2(3) pair) */
    static constexpr int error_order = 3;

    /**
     * @brief Evolves an LTI system's state by RK23 (wraps the ODE form below)
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Input (held constant over the duration of the step)
     * @param h     [s] Step size
     *
     * @return      Next state and unscaled embedded error x3 − x2
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        auto f = [&](T, const ColVec<NX, T>& xk) { return A * xk + B * u; };
        return evolve(f, x, T{0}, h);
    }

    /**
     * @brief Evolves a nonlinear system's state by RK23, returning both the
     *        3rd-order solution and a 2nd/3rd-order error estimate
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      3rd-order next state and unscaled embedded error x3 − x2
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        return evolve(f, x, t, h, f(t, x)).result;
    }

    /**
     * @brief Takes a step from its first stage and returns every stage, the last one f at the step's end.
     *
     * Three evaluations of f. The last stage is the next step's first while f and the state are
     * unchanged, and the stages give `dense_output` over the step.
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     * @param k1    f(t, x)
     *
     * @return      The step (3rd-order next state and x3 − x2) and its four stages
     */
    template<typename F>
    constexpr FsalStep<NX, T, 4> evolve(const F& f, const ColVec<NX, T>& x, T t, T h, const ColVec<NX, T>& k1) const {
        // Bogacki-Shampine (2,3) pair — stage vectors are locals (see DP45).
        constexpr T c2 = static_cast<T>(0.5), c3 = static_cast<T>(0.75);
        constexpr T a21 = static_cast<T>(0.5);
        constexpr T a32 = static_cast<T>(0.75);
        constexpr T b1 = T{2} / T{9}, b2 = T{1} / T{3}, b3 = T{4} / T{9};
        constexpr T e1 = T{7} / T{24}, e2 = static_cast<T>(0.25), e3 = T{1} / T{3}, e4 = static_cast<T>(0.125);

        const ColVec<NX, T> k2 = f(t + c2 * h, x + h * a21 * k1);
        const ColVec<NX, T> k3 = f(t + c3 * h, x + h * a32 * k2);

        const ColVec<NX, T> x3 = x + h * (b1 * k1 + b2 * k2 + b3 * k3);
        const ColVec<NX, T> k4 = f(t + h, x3);

        // 2nd order solution (for error estimate)
        const ColVec<NX, T> x2 = x + h * (e1 * k1 + e2 * k2 + e3 * k3 + e4 * k4);

        return FsalStep<NX, T, 4>{IntegrationResult<NX, T>{x3, x3 - x2}, {k1, k2, k3, k4}};
    }

    /**
     * @brief Returns the state at t + θh from a step's end values and slopes, by cubic Hermite interpolation.
     *
     * With Δ = x⁺ − x, the state is
     * @f[x + \theta\Delta + \theta(\theta - 1)\left[(1 - 2\theta)\Delta + (\theta - 1) h k_1 + \theta h k_4\right],@f]
     * third order like the pair, and C¹ across steps.
     * No evaluation of f; the solvers locate events on it.
     *
     * @param x     State at the step's start
     * @param h     [s] Step size the step took
     * @param step  The step, from evolve(f, x, t, h, k1)
     * @param theta Fraction of the step, in [0, 1]
     *
     * @return      The state at t + θh
     *
     * @note Compare with MATLAB®'s ntrp23() and SciPy's RK23 dense output.
     * @see "Solving Ordinary Differential Equations I" (Hairer, Nørsett & Wanner), §II.6
     * @see "A 3(2) pair of Runge-Kutta formulas" (Bogacki & Shampine, 1989)
     */
    static constexpr ColVec<NX, T> dense_output(const ColVec<NX, T>& x, T h, const FsalStep<NX, T, 4>& step, T theta) {
        const ColVec<NX, T> delta = step.result.x - x;
        const T             s1 = theta - T{1};
        return x + theta * delta + (theta * s1) * ((T{1} - T{2} * theta) * delta + (s1 * h) * step.k[0] + (theta * h) * step.k[3]);
    }
};

/**
 * @brief Classical 3rd-order Runge-Kutta (RK3) integrator
 *
 * Fixed-step, explicit, 3rd-order accurate. Cheaper than RK4 (3 stages vs
 * 4) when 3rd-order accuracy is sufficient.
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct RK3 {
    /**
     * @brief Evolves an LTI system's state by RK3 (wraps the ODE form below)
     *
     * @param A     System matrix
     * @param B     Input matrix
     * @param x     Current state
     * @param u     Input (held constant over the duration of the step)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<size_t NU>
    constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T h) const {
        auto f = [&](T, const ColVec<NX, T>& xk) { return A * xk + B * u; };
        return evolve(f, x, T{0}, h);
    }

    /**
     * @brief Evolves a nonlinear system's state by classical RK3
     *
     *     k1 = f(t, x)
     *     k2 = f(t+h/2, x+h/2 k1)
     *     k3 = f(t+h, x−h k1+2h k2)
     *     x_{n+1} = x + (h/6)(k1 + 4k2 + k3)
     *
     * @param f     Right-hand side function: dx/dt = f(t, x)
     * @param x     Current state
     * @param t     [s] Current time (for passing to f)
     * @param h     [s] Step size
     *
     * @return      Next state and estimated error (always 0)
     */
    template<typename F>
    constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const {
        // Kutta's classical 3rd-order tableau.
        const T             h2 = h / T{2};
        const ColVec<NX, T> k1 = f(t, x);
        const ColVec<NX, T> k2 = f(t + h2, x + h2 * k1);
        const ColVec<NX, T> k3 = f(t + h, x + h * (T{2} * k2 - k1));
        return {x + (h / T{6}) * (k1 + T{4} * k2 + k3), {}};
    }
};

} // namespace damp::sim
