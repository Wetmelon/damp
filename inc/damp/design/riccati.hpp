// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file riccati.hpp
 * @brief Solves the discrete and continuous algebraic Riccati equations, `damp::dare` and `damp::care`, for their stabilizing solutions.
 *
 * The algebraic Riccati equations are the steady state of an LQ regulator and of a Kalman filter:
 * their stabilizing solution X is the cost-to-go matrix of the one and the error covariance of the
 * other. `dare` and `care` are math tools: they return X, certified, and no gain. To design an LQ
 * law on a plant, call `design::state_feedback`, which solves through them and returns the gain
 * and the runtime; for a filter, `design::kalman`. MATLAB®'s bare gains [K, S, e] are
 * `matlab::lqr`, `matlab::dlqr`, and `matlab::lqry`.
 *
 * The solvers are `damp::dare` and `damp::care`, in namespace damp, not `design::`, although the
 * header is in design/.
 *
 * @par Example
 * @code
 * constexpr double kTs = 0.01;
 * constexpr Matrix A{{1.0, kTs}, {0.0, 1.0}}; // a double integrator, sampled at kTs
 * constexpr Matrix B{{kTs * kTs / 2.0}, {kTs}};
 * constexpr Matrix Q{{1.0, 0.0}, {0.0, 1.0}};
 * constexpr Matrix R{{1.0}};
 * constexpr auto   X = dare(A, B, Q, R); // optional: the stabilizing solution
 * static_assert(X.has_value());
 *
 * constexpr Matrix Ac{{0.0, 1.0}, {0.0, 0.0}}; // the same plant, continuous
 * constexpr Matrix Bc{{0.0}, {1.0}};
 * constexpr auto   Xc = care(Ac, Bc, Q, R);
 * @endcode
 *
 * Each returns an empty optional when the weights are not valid, the plant is not stabilizable,
 * or no solution passes the certificate: a matrix that does not solve the equation is never
 * returned. The solvers iterate, a number of steps that depends on the data, under fixed caps:
 * call them in a design, not on a tick. They work in float and in double.
 */

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/riccati_design.hpp"
#include "damp/design/lqr_cost.hpp"      // IWYU pragma: export
#include "damp/design/riccati_types.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

/**
 * @brief Solves the discrete algebraic Riccati equation (DARE) for its stabilizing solution X, without a gain.
 *
 * Finds the unique stabilizing solution X of the control-form equation
 * @f[
 *   A^\top X A - X - (A^\top X B + N)(R + B^\top X B)^{-1}(B^\top X A + N^\top) + Q = 0,
 * @f]
 * the cost-to-go matrix of the LQ regulator with weights Q, R, and N. The LQ law around it, its
 * gain and its runtime, is `design::state_feedback`'s; this is the equation alone.
 *
 * The steady-state Kalman filter solves the same equation on the dual plant. For
 * @f$ x_{k+1} = A x_k + G w_k @f$ and @f$ y_k = C x_k + v_k @f$, with w of covariance W and v of
 * covariance V, `dare(A.transpose(), C.transpose(), G * W * G.transpose(), V)` returns P, the
 * steady-state covariance of the predicted estimate. `design::kalman` returns P with the filter's
 * gain; call the dual form only when P itself is the goal.
 *
 * Returns damp::nullopt, never an X that does not solve the equation, when:
 * - Q is not symmetric positive semidefinite (Q − N R⁻¹ Nᵀ when R > 0);
 * - R is not symmetric positive semidefinite (positive definite for SDA), or the joint weight [[Q, N], [Nᵀ, R]] is not positive semidefinite;
 * - (A, B) is not stabilizable, or a mode on the unit circle is unseen by Q;
 * - no answer passes the certificate: a small residual and a Schur-stable closed loop A − BK.
 *
 * @note Compare with MATLAB®'s idare(A, B, Q, R, N).
 * @warning Iterative (data-dependent step count): design time, not a tick.
 *
 * @see design::kalman — the filter's DARE and its steady-state gain (this dual)
 * @see design::state_feedback — the LQ law: the control DARE, its gain K, and the runtime
 * @see "Optimal Control" (Anderson & Moore, 1990), Chapter 4
 * @see "Structure-Preserving Algorithms for Periodic Discrete-Time Algebraic Riccati Equations" (Chu et al., 2004)
 * @see "A Generalized Eigenvalue Approach for Solving Riccati Equations" (Van Dooren, 1981), SIAM J. Sci. Stat. Comput. 2(2)
 * @see "An iterative technique for the computation of the steady state gains for the discrete optimal regulator" (Hewer, 1971)
 *
 * @param A       State transition matrix (NX × NX)
 * @param B       Input matrix (NX × NU); for the filter dual, pass Cᵀ
 * @param Q       State cost / process weight (NX × NX, positive semidefinite)
 * @param R       Input cost / measurement weight (NU × NU; for dual, NY × NY)
 * @param N       Cross-term matrix (NX × NU, default: zero)
 * @param method  DareMethod::Auto (default) selects SDA when R > 0, QZ when R is singular.
 *                DareMethod::SDA forces SDA (requires R positive definite).
 *                DareMethod::QZ forces QZ (handles R positive semidefinite).
 * @return Solution matrix X (NX × NX, positive semidefinite) or damp::nullopt on failure
 *
 * @par Algorithm
 * Two solvers, each doing what the other does not. SDA, the structure-preserving doubling
 * algorithm, converges quadratically and needs R > 0. QZ finds the stable deflating subspace of
 * the extended symplectic pencil by its ordered generalized Schur form; it inverts neither R nor
 * A, so it takes a singular or tiny R and a singular A. Either answer is polished by Newton steps
 * (Hewer's iteration) to the n·ε rounding floor of the residual. With `DareMethod::Auto`, an SDA
 * answer that does not certify on a stabilizable pair (a tiny R, or Q = 0 with an unstable A) is
 * retried with QZ, and where QZ's does not either (in float, a large R on an unstable plant), with
 * Hewer's iteration from the solution for Q = 0.
 *
 * The result is certified: its relative residual must be at most 32·n·ε times its rounding floor,
 * and A − BK must be Schur stable with no pole on the unit circle to within roundoff, so a
 * non-stabilizing fixed point (SDA's X = 0 for Q = 0 with an unstable A, or the maximal solution
 * when Q does not see a marginal mode) is refused. A Schur-stable A − BK is itself the proof that
 * (A, B) is stabilizable; only a closed-loop pole within √ε of the unit circle gets the PBH rank
 * tests, on (A, B) and on the cost's dual, so an uncontrollable marginal mode, or one Q does not
 * see, is refused wherever roundoff puts its pole in that band, without a rank test per open-loop
 * pole.
 */
template<size_t NX, size_t NU, typename T = double>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> dare(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{},
    DareMethod               method = DareMethod::Auto
) {
    const auto sol = detail::solve_dare(A, B, Q, R, N, method);
    if (sol.status != design::DesignStatus::ok) {
        return damp::nullopt;
    }
    return sol.X;
}

/**
 * @brief Solves the continuous algebraic Riccati equation (CARE) for its stabilizing solution X, without a gain.
 *
 * Finds the unique stabilizing solution X of
 * @f[
 *   A^\top X + X A - (X B + N) R^{-1} (B^\top X + N^\top) + Q = 0,
 * @f]
 * the continuous-time counterpart of `dare()`. It gives the continuous gain of
 * `design::state_feedback` on a continuous plant with no Ts (and `matlab::lqr`); the sampled LQ
 * designs (LQR, LQI, LQG, and LQGI) discretize the plant and solve `dare()` instead.
 *
 * Returns damp::nullopt, never an X that does not solve the equation, when:
 * - Q is not symmetric positive semidefinite, or Q − N R⁻¹ Nᵀ is not;
 * - R is not symmetric positive definite;
 * - no stabilizing solution exists ((A, B) not stabilizable, or a mode on the imaginary axis unseen by Q), or none passes the certificate: a small residual and a Hurwitz closed loop A − BK.
 *
 * @note Compare with MATLAB®'s icare(A, B, Q, R) and care(A, B, Q, R).
 * @warning Iterative (data-dependent iteration count): design time, not a tick.
 *
 * @see dare() — the discrete-time counterpart
 * @see "Optimal Control" (Anderson & Moore, 1990), §3.3
 * @see "A Schur method for solving algebraic Riccati equations" (Laub, 1979), IEEE TAC, https://doi.org/10.1109/TAC.1979.1102178
 * @see "Symplectic Balancing of Hamiltonian Matrices" (Benner, 2001), SIAM J. Sci. Comput. 22(5), https://doi.org/10.1137/S1064827500367993
 * @see "On an iterative technique for Riccati equation computations" (Kleinman, 1968)
 *
 * @param A  State matrix (NX × NX)
 * @param B  Input matrix (NX × NU)
 * @param Q  State cost matrix (NX × NX, positive semidefinite)
 * @param R  Input cost matrix (NU × NU, positive definite)
 * @param N  Cross-term matrix (NX × NU, default: zero)
 * @return Stabilizing solution X (NX × NX, symmetric positive semidefinite) or
 *         damp::nullopt on failure
 *
 * @par Algorithm
 * Laub's Schur method: the Hamiltonian
 * @f$ H = \begin{bmatrix} A & -G \\ -Q & -A^\top \end{bmatrix} @f$, @f$ G = B R^{-1} B^\top @f$
 * (the cross term N folded into A and Q first), is balanced by Benner's symplectic scaling,
 * reduced to real Schur form, and reordered so its NX stable eigenvalues lead. The leading Schur
 * vectors @f$ [U_{11}; U_{21}] @f$ span the stabilizing subspace, and
 * @f$ X = U_{21} U_{11}^{-1} @f$, mapped back from the balanced scaling. X is then polished by
 * Newton steps (Kleinman's iteration) to the n·ε rounding floor of its residual, and certified as
 * `dare()`'s is: a relative residual at most 32·n·ε times its rounding floor, and a Hurwitz
 * A − BK with no pole on the imaginary axis to within roundoff.
 */
template<size_t NX, size_t NU, typename T = double>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> care(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{}
) {
    const auto sol = detail::solve_care(A, B, Q, R, N);
    if (sol.status != design::DesignStatus::ok) {
        return damp::nullopt;
    }
    return sol.X;
}

namespace design {

/**
 * @struct LQRResult
 * @brief Holds the bare LQR gain [K, S, e]: what matlab::lqr, dlqr, and lqry return.
 *
 * Contains the optimal gain K, Riccati solution S, and closed-loop poles: the bare gain
 * (MATLAB®'s lqr and dlqr). The law of the same weights, which a runtime runs, is
 * design::state_feedback(sys, [Ts,] LQRCost{.Q, .R, .N}, opts…); no runtime takes an LQRResult.
 *
 * @note Compare with MATLAB®'s [K,S,P] = dlqr(...) output structure.
 * @see "Optimal Control" (Anderson & Moore, 1990), §4.3
 */
template<size_t NX, size_t NU, typename T = double>
struct [[nodiscard]] LQRResult {
    Matrix<NU, NX, T>                 K{};                                 ///< Optimal gain: u = −Kx
    Matrix<NX, NX, T>                 S{};                                 ///< Riccati solution (positive semidefinite)
    damp::array<damp::complex<T>, NX> e{};                                 ///< Closed-loop poles (eigenvalues of A − BK)
    bool                              success{false};                      ///< status == DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< ok, or why the design failed
    bool                              discrete{false};                     ///< A discrete gain (e in the z-plane): discrete_lqr's and matlab::dlqr's

    /** @brief The limits of the design it came from, which matlab::lqgreg gives its law (default unbounded, the demand limit off). */
    detail::StateFeedbackLimits<LqShape{.nx = NX, .nu = NU}, T> limits{};

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns K's columns on the plant's states: all of K, as on a StateFeedbackResult without delay states or integrators. */
    [[nodiscard]] constexpr const Matrix<NU, NX, T>& state_gain() const { return K; }

    /** @brief The result in scalar U. */
    template<typename U>
    constexpr LQRResult<NX, NU, U> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief Converts the LQR law to a static state-space block: no states, input x, output u =
     *        −Kx.
     *
     * @return StateSpace with 0 states, NX inputs (x), NU outputs (u)
     */
    [[nodiscard]] constexpr StateSpace<0, NX, NU, T> to_state_space() const {
        return StateSpace{
            .A = Matrix<0, 0, T>{},
            .B = Matrix<0, NX, T>{},
            .C = Matrix<NU, 0, T>{},
            .D = -K,
        };
    }

    /**
     * @brief Check if the closed-loop system is stable
     *
     * Discrete: every pole strictly inside the unit circle. Continuous: every pole strictly in the
     * left half plane. False for a failed design.
     */
    [[nodiscard]] constexpr bool is_stable() const {
        if (!success) {
            return false; // a failed design has no closed loop (e is zero)
        }
        for (size_t i = 0; i < NX; ++i) {
            if (discrete ? (e[i].abs() >= T{1}) : (e[i].real() >= T{0})) {
                return false;
            }
        }
        return true;
    }
};

} // namespace design

} // namespace damp
