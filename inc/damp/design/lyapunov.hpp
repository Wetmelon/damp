// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lyapunov.hpp
 * @brief Solves the continuous and discrete Lyapunov equations, `damp::lyap` and `damp::dlyap`, for X or for its Cholesky factor.
 *
 * A Lyapunov equation is linear in X, and its solution measures a stable system: the
 * controllability and observability Gramians, the steady-state covariance of a state driven by
 * white noise, and the matrix P of a quadratic Lyapunov function V(x) = xᵀ P x, whose existence
 * proves A stable. `stability::controllability_gramian` and `stability::observability_gramian`
 * solve these for a model's Gramians.
 *
 * @par Example
 * @code
 * constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}}; // Hurwitz: poles −1 and −2
 * constexpr Matrix B{{0.0}, {1.0}};
 * constexpr Matrix BBt = B * B.transpose();
 * constexpr auto   Wc = lyap(A, BBt);              // A Wc + Wc Aᵀ + B Bᵀ = 0: the controllability Gramian
 * constexpr auto   R = lyapunov_cholesky(A, B);    // Wc = Rᵀ R, without forming Wc
 * constexpr auto   P = lyap(A.transpose(), Matrix{{1.0, 0.0}, {0.0, 1.0}}); // V(x) = xᵀ P x, V̇ = −xᵀ x
 * @endcode
 *
 * As the Riccati solvers are, `damp::lyap` and `damp::dlyap` are in namespace damp, not
 * `design::`, although the header is in design/. Each returns an empty optional when the equation
 * has no unique solution or the Schur reduction does not converge. The Schur reduction iterates, a
 * number of steps that depends on the data: call these in a design or an analysis, not on a tick.
 * Where X is ill-conditioned, as the Gramian of a nearly uncontrollable system is in float, solve
 * for its Cholesky factor with `lyapunov_cholesky`, which keeps the small eigenvalues that X loses.
 *
 * @par Algorithm
 * Each solver balances A and reduces it once to the complex Schur form A = D·U·S·Uᴴ·D⁻¹ (D the balancing diagonal,
 * U unitary, S upper triangular) and then solves column by column on S, so every pivot is a
 * scalar: Bartels and Stewart's method for X, Hammarling's for its Cholesky factor. The cost is
 * O(NX³) time and O(NX²) storage.
 *
 * @see "Solution of the Matrix Equation AX + XB = C" (Bartels & Stewart, 1972), Comm. ACM 15(9)
 * @see "Numerical Solution of the Stable, Non-negative Definite Lyapunov Equation" (Hammarling, 1982), IMA J. Numer. Anal. 2(3)
 */


#include "damp/backend.hpp"
#include "damp/design/detail/lyapunov_design.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

/**
 * @brief Solves the continuous Lyapunov equation A X + X Aᵀ + Q = 0.
 *
 * The unique solution exists iff @f$ A @f$ and @f$ -A @f$ share no eigenvalue
 * (@f$ \lambda_i + \lambda_j \neq 0 @f$ for all @f$ i, j @f$). For a Hurwitz
 * @f$ A @f$ and symmetric positive-semidefinite @f$ Q @f$, @f$ X @f$ is symmetric
 * positive semidefinite and equals @f$ \int_0^\infty e^{At} Q\, e^{A^\top t}\,dt @f$:
 * the continuous controllability Gramian when @f$ Q = BB^\top @f$, and the observability Gramian
 * of `lyap(A.transpose(), C.transpose() * C)` (`stability::controllability_gramian` and
 * `stability::observability_gramian` call it so). Q need not be symmetric.
 *
 * @note Compare with MATLAB®'s lyap(A, Q), which solves the same equation.
 * @warning Runs a Schur form (data-dependent iteration count): design time, not a tick.
 *
 * @see dlyap() — the discrete-time counterpart; lyapunov_cholesky() for the factor of X.
 * @see "Solution of the Matrix Equation AX + XB = C" (Bartels & Stewart, 1972), Comm. ACM 15(9)
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.6.3.
 *
 * @param A State matrix (NX × NX).
 * @param Q Right-hand side (NX × NX).
 * @return Solution X (NX × NX), exactly symmetric when Q is, or damp::nullopt if A and −A share an eigenvalue (to
 *         64·NX·ε of the Schur form's largest entry), the Schur reduction fails, an entry of X overflows, or the residual stays large.
 *
 * @par Algorithm
 * Bartels–Stewart: A is balanced and reduced to complex Schur form, the equation is solved column
 * by column on the triangular factor, and X is mapped back. O(NX³). The residual is then checked entry by
 * entry in balanced units, and where it is not small, up to three more solves on the same Schur form refine X. So a
 * companion matrix keeps its digits however slow or fast its poles are.
 */
template<size_t NX, typename T = double>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>>
lyap(const Matrix<NX, NX, T>& A, const Matrix<NX, NX, T>& Q) {
    return detail::bartels_stewart(A, Q, detail::TimeDomain::continuous);
}

/**
 * @brief Solves the discrete Lyapunov (Stein) equation A X Aᵀ − X + Q = 0.
 *
 * The unique solution exists iff no product of eigenvalues satisfies
 * @f$ \lambda_i \lambda_j = 1 @f$. For a Schur-stable @f$ A @f$ (all
 * @f$ |\lambda| < 1 @f$) and symmetric positive-semidefinite @f$ Q @f$,
 * @f$ X = \sum_{k=0}^{\infty} A^k Q (A^\top)^k @f$: the discrete controllability Gramian when
 * @f$ Q = BB^\top @f$, and the steady-state covariance of @f$ x_{k+1} = A x_k + w_k @f$ when Q is
 * the covariance of the white noise w.
 *
 * @note Compare with MATLAB®'s dlyap(A, Q), which solves the same equation.
 * @warning Runs a Schur form (data-dependent iteration count): design time, not a tick.
 *
 * @see lyap() — the continuous-time counterpart; discrete_lyapunov_cholesky() for the factor of X.
 * @see "Solution of the Matrix Equation AX + XB = C" (Bartels & Stewart, 1972), Comm. ACM 15(9)
 *
 * @param A State transition matrix (NX × NX).
 * @param Q Right-hand side (NX × NX).
 * @return Solution X (NX × NX), exactly symmetric when Q is, or damp::nullopt if some λᵢλⱼ = 1, the Schur reduction fails, an entry of X overflows, or the residual stays large.
 *
 * @par Algorithm
 * Bartels–Stewart on the complex Schur form, as `lyap()`. O(NX³).
 */
template<size_t NX, typename T = double>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>>
dlyap(const Matrix<NX, NX, T>& A, const Matrix<NX, NX, T>& Q) {
    return detail::bartels_stewart(A, Q, detail::TimeDomain::discrete);
}

/**
 * @brief Computes the Cholesky factor R of the continuous Lyapunov solution, A X + X Aᵀ + B Bᵀ = 0 with X = RᵀR.
 *
 * Hammarling's method computes R directly, never forming X, for a Hurwitz A. X is a
 * Gramian when B is the input matrix (or Cᵀ with Aᵀ for the observability Gramian), and a
 * Gramian of a nearly uncontrollable system is too ill-conditioned for `cholesky(lyap(…))`
 * in floating point: its small eigenvalues are lost in X, while R carries them. R is upper
 * triangular with a nonnegative diagonal; B may have any number of columns.
 *
 * @note Compare with MATLAB®'s lyapchol(A, B), which returns the same R.
 * @warning Runs a Schur form (data-dependent iteration count): design time, not a tick.
 * @see "Numerical Solution of the Stable, Non-negative Definite Lyapunov Equation" (Hammarling, 1982), IMA J. Numer. Anal. 2(3)
 *
 * @param A State matrix (NX × NX), Hurwitz.
 * @param B Input matrix (NX × NU).
 * @return R (NX × NX), or damp::nullopt if A is not Hurwitz, the Schur reduction fails, an entry of R overflows, or an
 *         entry of RᵀR is off by more than √ε where A and B do not account for it.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>>
lyapunov_cholesky(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B) {
    return detail::lyapunov_cholesky_impl(A, B, detail::TimeDomain::continuous);
}

/**
 * @brief Computes the Cholesky factor R of the discrete Lyapunov solution, A X Aᵀ − X + B Bᵀ = 0 with X = RᵀR.
 *
 * Hammarling's method for a Schur-stable A (all |λ| < 1), as `lyapunov_cholesky()`.
 *
 * @note Compare with MATLAB®'s dlyapchol(A, B), which returns the same R.
 * @warning Runs a Schur form (data-dependent iteration count): design time, not a tick.
 * @see "Numerical Solution of the Stable, Non-negative Definite Lyapunov Equation" (Hammarling, 1982), IMA J. Numer. Anal. 2(3), §6
 *
 * @param A State transition matrix (NX × NX), Schur stable.
 * @param B Input matrix (NX × NU).
 * @return R (NX × NX), or damp::nullopt as `lyapunov_cholesky()`, A not Schur stable in place of not Hurwitz.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>>
discrete_lyapunov_cholesky(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B) {
    return detail::lyapunov_cholesky_impl(A, B, detail::TimeDomain::discrete);
}

} // namespace damp
