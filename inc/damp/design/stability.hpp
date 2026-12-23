// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file stability.hpp
 * @brief Tests a linear model's stability, controllability, and observability, and computes its Gramians.
 *
 * @defgroup stability_analysis Stability Analysis
 * @brief Controllability, observability, and related structural stability checks
 *
 * Check a plant before you design on it. Each test takes a `StateSpace` and reads its time domain
 * from `.Ts`: a continuous model is stable when every eigenvalue of A has Re λ < 0, a discrete one
 * when every eigenvalue has |λ| < 1.
 *
 * @par Example
 * @code
 * // An inverted pendulum's upright, θ from vertical: unstable, and the torque reaches both states
 * constexpr StateSpace upright{.A = {{0.0, 1.0}, {9.81, -0.2}}, .B = {{0.0}, {2.0}}, .C = {{1.0, 0.0}}};
 * static_assert(!stability::is_stable(upright));
 * static_assert(stability::is_controllable(upright) && stability::is_observable(upright));
 * constexpr double margin = stability::stability_margin(upright); // about −3.0: a pole 3 rad/s into the right half plane
 * @endcode
 *
 * Which test for which question:
 * - `is_stable` and `stability_margin`: does the model decay, and by how much?
 * - `is_controllable` and `is_stabilizable`: can a state feedback place every pole, or at least
 *   move every unstable one? A design refuses a plant that is not stabilizable.
 * - `is_observable`: can a filter estimate every state from the readings?
 * - `controllability_gramian` and `observability_gramian`: how strongly, for a stable model; the
 *   balanced reduction of `design::balanced_reduction` starts from them.
 * - `controllability_matrix` and `observability_matrix`: the Kalman matrices, for teaching and
 *   for small models. The tests above decide the rank without forming them.
 *
 * The eigenvalues come from `mat::compute_eigenvalues`: closed form to N = 2, Francis QR above.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/lyapunov_design.hpp"
#include "damp/design/lyapunov.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::detail {

/** @brief ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states'. */
template<size_t NX, typename T>
[[nodiscard]] constexpr T balanced_norm(const Matrix<NX, NX, T>& Acl) {
    return mat::detail::balanced(Acl, mat::detail::balance_exponents(Acl, mat::detail::BalanceFor::balanced_units)).norm();
}

/**
 * @brief The distance inside the stability boundary (1 − |λ|, or −Re λ) within which a pole of a
 *        loop of @p NX states whose balanced norm is @p bal_norm is on the boundary to within the
 *        roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous.
 */
template<TimeDomain D, size_t NX, typename T>
[[nodiscard]] constexpr T on_boundary_band(T bal_norm) {
    return static_cast<T>(NX) * eps<T>() * ((D == TimeDomain::discrete) ? damp::max(T{1}, bal_norm) : bal_norm);
}

} // namespace damp::detail

/** @brief The designs certify a loop's poles against the boundary band as the Riccati solvers do. */
namespace damp::design::detail {

using ::damp::detail::balanced_norm;
using ::damp::detail::domain_of;
using ::damp::detail::on_boundary_band;
using ::damp::detail::TimeDomain;

} // namespace damp::design::detail

namespace damp {
namespace stability {

// ============================================================================
// Structural Analysis (Controllability / Observability)
// ============================================================================

/**
 * @brief Forms the controllability matrix [B, AB, A²B, …, Aⁿ⁻¹B].
 *
 * The pair (A, B) is controllable if and only if it has full row rank. Its columns line up with the
 * dominant mode as n grows, so `is_controllable` decides the rank another way.
 *
 * @tparam NX Number of states
 * @tparam NU Number of inputs
 * @tparam T  Scalar type
 * @param A   State matrix
 * @param B   Input matrix
 * @return The NX × NX·NU controllability matrix
 * @note Compare with MATLAB®'s ctrb.
 */
template<size_t NX, size_t NU, typename T = double>
constexpr Matrix<NX, NX * NU, T>
controllability_matrix(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B) noexcept {
    Matrix<NX, NX * NU, T> Co{};
    Matrix<NX, NU, T>      AB = B;
    for (size_t k = 0; k < NX; ++k) {
        for (size_t r = 0; r < NX; ++r) {
            for (size_t c = 0; c < NU; ++c) {
                Co(r, (k * NU) + c) = AB(r, c);
            }
        }
        if (k + 1 < NX) {
            AB = A * AB;
        }
    }
    return Co;
}

/**
 * @brief Forms the observability matrix [C; CA; CA²; …; CAⁿ⁻¹].
 *
 * The pair (A, C) is observable if and only if it has full column rank; `is_observable` decides
 * the rank another way.
 *
 * @tparam NX Number of states
 * @tparam NY Number of outputs
 * @tparam T  Scalar type
 * @param A   State matrix
 * @param C   Output matrix
 * @return The NX·NY × NX observability matrix
 * @note Compare with MATLAB®'s obsv.
 */
template<size_t NX, size_t NY, typename T = double>
constexpr Matrix<NX * NY, NX, T>
observability_matrix(const Matrix<NX, NX, T>& A, const Matrix<NY, NX, T>& C) noexcept {
    Matrix<NX * NY, NX, T> Ob{};
    Matrix<NY, NX, T>      CA = C;
    for (size_t k = 0; k < NX; ++k) {
        for (size_t r = 0; r < NY; ++r) {
            for (size_t c = 0; c < NX; ++c) {
                Ob((k * NY) + r, c) = CA(r, c);
            }
        }
        if (k + 1 < NX) {
            CA = CA * A;
        }
    }
    return Ob;
}

namespace detail {

using ::damp::detail::domain_of;
using ::damp::detail::TimeDomain; // the stability tests take the time domain the designs do

/**
 * @brief Gramian Lyapunov solve, refused unless A is Hurwitz (continuous) / Schur (discrete).
 * For an unstable A the Lyapunov equation can still have a unique solution, but it
 * is not the (divergent) Gramian integral/sum.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>>
gramian_lyapunov(const Matrix<NX, NX, T>& A, const Matrix<NX, NX, T>& Q, TimeDomain domain) {
    const bool discrete = domain == TimeDomain::discrete;
    const auto eig = mat::compute_eigenvalues(A);
    if (!eig.success) {
        return damp::nullopt;
    }
    for (size_t i = 0; i < NX; ++i) {
        const bool stable = discrete ? (damp::abs(eig.values[i]) < T{1}) : (eig.values[i].real() < T{0});
        if (!stable) {
            return damp::nullopt;
        }
    }
    return discrete ? dlyap(A, Q) : lyap(A, Q);
}

/**
 * @brief Whether the powers of @p M, squared in place, fall to 0: every eigenvalue of @p M lies inside
 *        the unit circle
 *
 * By squaring: @f$ M_k = M^{2^k} @f$ falls to 0 where every eigenvalue is inside, so
 * @f$ \|M_k\|_\infty < 1 @f$ proves it, and grows where one is outside, so
 * @f$ |\operatorname{tr} M_k| > N @f$ disproves it. Each is tested a factor of 2 past any rounding,
 * at 1/2 and at 2N: the powers of a turn on the circle, a pole at j, come back to I, whose norm
 * rounds to either side of 1. A step k doubles the distance to the circle, so about log₂(1/δ) of
 * them decide a pole δ from it, and one still undecided after 43, where a double's own rounding
 * decides, is on the circle: false. The products lose κ²·10⁻¹⁶, κ the conditioning of M's
 * eigenvectors, where an eigenvalue computed in float is off by κ·10⁻⁷: closer to a float matrix's
 * own for any κ under 10⁸, past which its eigenvalues hold no digit. A diagonal scaling of the states
 * scales every term of a product alike, so a matrix out of balance costs a few steps and no accuracy.
 *
 * It is a few hundred bytes where the eigenvalue solver is several kilobytes per size, which is
 * what a design made on a device links.
 *
 * @see "Normierte Ringe" (Gelfand, 1941): the spectral radius as @f$ \lim \|A^k\|^{1/k} @f$
 */
template<size_t N>
[[nodiscard]] constexpr bool powers_vanish(Matrix<N, N, double>& M) {
    constexpr int kSquarings = damp::numeric_limits<double>::digits - 10;
    for (int k = 0; k <= kSquarings; ++k) {
        const double norm = mat::infinity_norm(M);
        if (!damp::isfinite(norm)) {
            return false; // an entry that is not finite, or powers that overflowed
        }
        if (norm < 0.5) {
            return true;
        }
        if (damp::abs(M.trace()) > 2.0 * static_cast<double>(N)) {
            return false;
        }
        M = Matrix<N, N, double>(M * M);
    }
    return false;
}

/**
 * @brief Whether every eigenvalue of @p A lies strictly inside the circle of radius @p radius about 0
 *
 * Up to two states, by the signs of the characteristic polynomial at r and at −r and the size of the
 * determinant (Jury's test). Past two, in float, by squaring A/r in double (powers_vanish), and in
 * double by the eigenvalues; a computation that does not converge is a false. A double has no wider
 * scalar to square in, and with poles clustered in companion form κ² costs it more than its
 * eigenvalues do, so it keeps them.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool poles_within(const Matrix<N, N, T>& A, T radius) {
    if constexpr (N == 2) {
        const auto   S = damp::as<double>(A);
        const double r = static_cast<double>(radius);
        const double bc = S(0, 1) * S(1, 0);
        const double below = ((r - S(0, 0)) * (r - S(1, 1))) - bc; // (r − λ₁)(r − λ₂)
        const double above = ((r + S(0, 0)) * (r + S(1, 1))) - bc; // (r + λ₁)(r + λ₂)
        const double det = (S(0, 0) * S(1, 1)) - bc;
        return damp::isfinite(below + above) && below > 0.0 && above > 0.0 && det < r * r;
    } else if constexpr (N < 2) {
        return mat::all_of(A, [radius](T a) { return damp::isfinite(a) && damp::abs(a) < radius; });
    } else if constexpr (damp::is_same_v<T, float>) {
        Matrix<N, N, double> M = damp::as<double>(A) * (1.0 / static_cast<double>(radius));
        return powers_vanish(M);
    } else {
        const auto eigen = mat::compute_eigenvalues(A);
        if (!eigen.success) {
            return false;
        }
        for (const auto& v : eigen.values) {
            if (!(damp::abs(v) < radius)) {
                return false;
            }
        }
        return true;
    }
}

/**
 * @brief Whether every eigenvalue of @p A has a real part strictly below @p bound
 *
 * Up to two states, by the signs of the trace and the determinant. Past two, in double, by the
 * eigenvalues, as poles_within, and in float by the bilinear map in double, which takes the left
 * half-plane onto the unit disk for any h > 0, so that one LU solve leaves the rest to powers_vanish:
 * @f[
 *   M = (I - hS)^{-1}(I + hS),\qquad S = A - \text{bound}\cdot I,\qquad \mu = \frac{1 + h\lambda}{1 - h\lambda}.
 * @f]
 * h is @f$ \|S^{16}\|_\infty^{-1/16} @f$ down to a power of two, at most 1/|λ| of the fastest pole and
 * near it whatever the units of the states. The norm of S itself is that of a companion form's
 * largest coefficient, the cutoff to the power N, which would put each μ of a fast filter on the
 * circle. A pole λ is then about 2h·|Re λ| from the circle, and one nearer the axis than about 10⁻¹²
 * of the fastest is on it: false.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §9.3: the Cayley transform
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool poles_left_of(const Matrix<N, N, T>& A, T bound) {
    if constexpr (N == 2) {
        const auto   S = damp::as<double>(A);
        const double a = S(0, 0) - static_cast<double>(bound);
        const double d = S(1, 1) - static_cast<double>(bound);
        const double det = (a * d) - (S(0, 1) * S(1, 0));
        return damp::isfinite(det) && damp::isfinite(a + d) && a + d < 0.0 && det > 0.0;
    } else if constexpr (N < 2) {
        return mat::all_of(A, [bound](T a) { return damp::isfinite(a) && a < bound; });
    } else if constexpr (damp::is_same_v<T, float>) {
        const auto                 I = Matrix<N, N, double>::identity();
        const Matrix<N, N, double> S = damp::as<double>(A) - (static_cast<double>(bound) * I);
        Matrix<N, N, double>       power = S;
        for (int k = 0; k < 4; ++k) {
            power = Matrix<N, N, double>(power * power);
        }
        const double norm = mat::infinity_norm(power);
        if (!damp::finite_positive(norm)) {
            return false; // an entry of A that is not finite, or every pole at the bound
        }
        const Matrix<N, N, double> hS = S * mat::detail::scale_by_pow2(1.0, -(mat::detail::binary_exponent(norm) >> 4) - 1);
        auto                       M = mat::lu_solve(Matrix<N, N, double>(I - hS), Matrix<N, N, double>(I + hS));
        return M && powers_vanish(*M); // no M: a pole at 1/h
    } else {
        const auto eigen = mat::compute_eigenvalues(A);
        if (!eigen.success) {
            return false;
        }
        for (const auto& v : eigen.values) {
            if (!(v.real() < bound)) {
                return false;
            }
        }
        return true;
    }
}

/** @brief Orthonormal basis of the controllable subspace of (A, B) and its dimension. */
template<size_t NX, typename T>
struct ControllableSubspace {
    Matrix<NX, NX, T>       basis{};         ///< leading `dim` columns: an orthonormal basis of the subspace
    size_t                  dim{0};          ///< its dimension (NX when (A, B) is controllable)
    damp::array<size_t, NX> stairs{};        ///< the directions each stair adds, 0 past the last: the conjugate partition of the controllability indices
    bool                    converged{true}; ///< every SVD converged
};

/** @brief The SVD of @p W as the staircase reads it: of one column, its norm and its direction, which need no solver. */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr auto left_singular(const Matrix<NX, NU, T>& W) {
    if constexpr (NU == 1) {
        struct Column {
            Matrix<NX, 1, T>  singular_U{};      ///< The unit column, 0 where W is
            damp::array<T, 1> singular_values{}; ///< Its norm
            bool              success{false};    ///< The norm is finite
        } out;
        const T norm = mat::detail::scaled_norm2<T>(NX, [&](size_t i) { return damp::abs(W(i, 0)); });
        out.success = damp::isfinite(norm);
        if (out.success && norm > T{0}) {
            out.singular_values[0] = norm;
            for (size_t i = 0; i < NX; ++i) {
                out.singular_U(i, 0) = W(i, 0) / norm;
            }
        }
        return out;
    } else {
        return mat::svd(W);
    }
}

/**
 * @brief Controllable subspace by the block-Arnoldi staircase (the ctrbf construction).
 *
 * Stair 0 is range(B). Stair k adds the directions of A·(stair k−1) that are new: the
 * block is projected against the basis found so far (twice, so it is orthogonal to working
 * precision) and its left singular vectors above the tolerance are appended. A is scaled by
 * 1/‖A‖∞ and the basis columns have unit norm, so the test σ > @p tol is unit-free: a
 * direction counts when it is reached with a coupling of at least @p tol relative to the
 * plant's fastest rate; stair 0 is tested against tol·σₘₐₓ(B).
 *
 * The rank of the Krylov matrix [B, AB, …, Aⁿ⁻¹B] answers the same question in exact
 * arithmetic, but its columns align with the dominant mode and the matrix loses rank
 * numerically from n ≈ 10, or sooner when the modes spread over decades. Each stair here is
 * tested on its own, so the verdict does not degrade with n.
 *
 * @see Van Dooren, "The generalized eigenstructure problem in linear system theory,"
 *      IEEE TAC 26(1), 1981
 * @note Compare with MATLAB®'s ctrbf.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr ControllableSubspace<NX, T>
controllable_subspace(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, T tol) {
    constexpr size_t            K = (NX < NU) ? NX : NU;
    ControllableSubspace<NX, T> out{};
    const T                     a_norm = mat::infinity_norm(A);
    const Matrix<NX, NX, T>     As = (a_norm > T{0}) ? Matrix<NX, NX, T>(A * (T{1} / a_norm)) : A;
    Matrix<NX, NU, T>           W = B;
    for (size_t stair = 0; stair < NX && out.dim < NX; ++stair) {
        for (int pass = 0; pass < 2; ++pass) { // classical Gram–Schmidt, twice
            for (size_t j = 0; j < out.dim; ++j) {
                for (size_t c = 0; c < NU; ++c) {
                    T dot{0};
                    for (size_t i = 0; i < NX; ++i) {
                        dot += out.basis(i, j) * W(i, c);
                    }
                    for (size_t i = 0; i < NX; ++i) {
                        W(i, c) -= dot * out.basis(i, j);
                    }
                }
            }
        }
        const auto s = left_singular(W);
        if (!s.success) {
            out.converged = false;
            return out;
        }
        const T floor = tol * ((stair == 0) ? s.singular_values[0] : T{1});
        size_t  r = 0;
        for (size_t k = 0; k < K; ++k) {
            if (s.singular_values[k] > floor) {
                ++r;
            }
        }
        if (r == 0) {
            break;
        }
        r = damp::min(r, NX - out.dim);
        for (size_t k = 0; k < r; ++k) {
            for (size_t i = 0; i < NX; ++i) {
                out.basis(i, out.dim + k) = s.singular_U(i, k);
            }
        }
        Matrix<NX, NU, T> next{};
        for (size_t k = 0; k < r; ++k) {
            for (size_t i = 0; i < NX; ++i) {
                T acc{0};
                for (size_t m = 0; m < NX; ++m) {
                    acc += As(i, m) * out.basis(m, out.dim + k);
                }
                next(i, k) = acc;
            }
        }
        W = next;
        out.dim += r;
        out.stairs[stair] = r;
    }
    return out;
}

/** @brief (A, B) in balanced coordinates: (D⁻¹ A D, D⁻¹ B), D = diag(2^e) from mat::detail::balance_exponents(A). */
template<size_t NX, size_t NU, typename T>
struct BalancedPair {
    damp::array<int, NX> e{}; ///< the scaling exponents
    Matrix<NX, NX, T>    A{}; ///< D⁻¹ A D
    Matrix<NX, NU, T>    B{}; ///< D⁻¹ B
};

/** @copybrief BalancedPair */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr BalancedPair<NX, NU, T> balanced_pair(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B) {
    BalancedPair<NX, NU, T> out{.e = mat::detail::balance_exponents(A)};
    out.A = mat::detail::balanced(A, out.e);
    for (size_t r = 0; r < NX; ++r) {
        for (size_t c = 0; c < NU; ++c) {
            out.B(r, c) = mat::detail::scale_by_pow2(B(r, c), -out.e[r]);
        }
    }
    return out;
}

/**
 * @brief PBH test at one eigenvalue of a balanced pair: true when rank([λI − A, B]) < n
 *        (λ is uncontrollable).
 *
 * @p lambda must come from mat::compute_eigenvalues, which balances A too: a diagonal similarity
 * does not move an eigenvalue, but it does rescale the roundoff in a computed one, and that roundoff
 * is what the rank tolerance has to absorb. It balances for the eigenvalues
 * (mat::detail::BalanceFor). The pair keeps a scaling only where it pays, so that an entry of A that
 * is only roundoff is not scaled up into a coupling, and a mode called controllable for it.
 *
 * The rank tolerance is relative to the largest singular value, so the test matrix is
 * conditioned first, by operations that do not change its rank. Balancing (a delay state
 * that copies a 10⁵-gain accelerometer row into A otherwise puts that row next
 * to rows of 10⁻³, and the tolerance reads the small ones as zero). Then every B column is
 * brought to A's scale: a large-magnitude input (or, for the dual, a large-gain sensor row)
 * cannot hide the others. Then every row is brought to unit size, so a decoupled state's
 * input gain counts whatever the state's unit. The exception is a row whose off-diagonal and
 * input entries are all exactly zero (a mode with no input and no coupling): there λ − a_rr
 * cancels to λ's roundoff, and dividing by that would make it a unit entry and call the mode
 * controllable, so that row is divided by max(‖A‖_max, |λ|, 1) instead. Row scaling alone, on
 * an unbalanced pair, amplifies the eigenvalue's roundoff on the small rows by the scale
 * spread and calls an uncontrollable mode controllable. The tolerance is a relative √eps:
 * an uncontrollable eigenvalue is only known to O(√eps) when defective, so a tighter
 * tolerance would call it controllable.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool uncontrollable_at(const BalancedPair<NX, NU, T>& pair, damp::complex<T> lambda) {
    using Cplx = damp::complex<T>;
    const auto& A = pair.A;
    const auto& B = pair.B;
    T           a_scale{0};
    for (size_t r = 0; r < NX; ++r) {
        for (size_t c = 0; c < NX; ++c) {
            a_scale = damp::max(a_scale, damp::abs(A(r, c)));
        }
    }
    a_scale = damp::max(a_scale, T{1});

    Matrix<NX, NX + NU, Cplx> test_mat{};
    for (size_t r = 0; r < NX; ++r) {
        for (size_t c = 0; c < NX; ++c) {
            test_mat(r, c) = Cplx(-A(r, c), T{0});
        }
        test_mat(r, r) = test_mat(r, r) + lambda;
    }
    for (size_t c = 0; c < NU; ++c) {
        T col{0};
        for (size_t r = 0; r < NX; ++r) {
            col = damp::max(col, damp::abs(B(r, c)));
        }
        const T gain = (col > T{0}) ? (a_scale / col) : T{1};
        for (size_t r = 0; r < NX; ++r) {
            test_mat(r, NX + c) = Cplx(B(r, c) * gain, T{0});
        }
    }
    //! Each row to unit size. A row whose only entry is λ − a_rr (no coupling, no input) holds
    //! λ's roundoff (~ε) there, which must not become a unit entry: it is divided by the
    //! data's scale instead. a_scale ≥ 1, so no row is divided by 0.
    for (size_t r = 0; r < NX; ++r) {
        T data{0};
        for (size_t c = 0; c < NX + NU; ++c) {
            if (c != r) {
                data = damp::max(data, test_mat(r, c).abs());
            }
        }
        const T row = (data > T{0}) ? damp::max(data, test_mat(r, r).abs()) : damp::max(a_scale, lambda.abs());
        for (size_t c = 0; c < NX + NU; ++c) {
            test_mat(r, c) = test_mat(r, c) / Cplx(row, T{0});
        }
    }
    return mat::rank(test_mat, damp::sqrt(eps<T>())) < NX;
}

/** @brief The modes uncontrollable_mode looks for, by where they are from the stability boundary. */
enum class Modes : uint8_t {
    unstable,    ///< On it or past it, which a stabilizable pair has none of
    on_boundary, ///< On it
};

/**
 * @brief True when (A, B) has an uncontrollable eigenvalue at or beyond the stability boundary,
 *        or, with Modes::on_boundary, one on the boundary.
 *
 * The boundary bands are relative, so the verdict does not depend on the states' units or the
 * time unit: |λ| ≥ 1 − √ε (@p D discrete), Re λ ≥ −√ε·‖A‖ (continuous, A balanced); with
 * Modes::on_boundary also |λ| ≤ 1 + √ε, or Re λ ≤ √ε·‖A‖. An eigenvalue on the boundary (an
 * integrator, a random-walk disturbance) is computed only to roundoff on either side, and a
 * defective one to O(√ε) (a 2×2 Jordan block), so it is tested whichever side it lands on. A
 * row with no coupling and no input, eᵣᵀA = aᵣᵣ·eᵣᵀ and eᵣᵀB = 0, makes aᵣᵣ an uncontrollable
 * eigenvalue exactly; it is tested at aᵣᵣ, so a larger Jordan block, computed only to
 * O(ε^{1/k}), is still found there (a triple integrator whose Q does not see position). The
 * dual, (Aᵀ, Q), asks whether Q sees each such mode. An eigenvalue computation that does not
 * converge counts as such a mode.
 *
 * @see "Controllability and observability conditions of linear autonomous systems" (Hautus, 1969)
 */
template<TimeDomain D, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool uncontrollable_mode(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, Modes modes) {
    constexpr bool kDiscrete = D == TimeDomain::discrete;
    const auto     eigen = mat::compute_eigenvalues(A); // balanced internally
    if (!eigen.success) {
        return true;
    }
    const auto bal = balanced_pair(A, B);
    const T    slack = damp::sqrt(eps<T>());
    const T    band = kDiscrete ? slack : slack * bal.A.norm();
    //! The band is closed: a continuous A = 0 has band = 0 and its eigenvalue exactly on the axis.
    const auto skipped = [band, modes](const damp::complex<T>& lambda) {
        const T dist = kDiscrete ? (lambda.abs() - T{1}) : lambda.real(); // signed distance past the boundary
        return dist < -band || (modes == Modes::on_boundary && dist > band);
    };
    for (size_t r = 0; r < NX; ++r) {
        bool isolated = true;
        for (size_t c = 0; c < NX; ++c) {
            isolated = isolated && (c == r || A(r, c) == T{0});
        }
        for (size_t c = 0; c < NU; ++c) {
            isolated = isolated && (B(r, c) == T{0});
        }
        if (isolated && !skipped(damp::complex<T>(A(r, r), T{0}))) {
            return true; // aᵣᵣ is an uncontrollable eigenvalue exactly
        }
    }
    for (size_t i = 0; i < NX; ++i) {
        // The conjugate of a complex eigenvalue gives the same rank, so test one of each pair.
        const auto lambda = eigen.values[i];
        if (skipped(lambda) || lambda.imag() < T{0}) {
            continue;
        }
        if (uncontrollable_at(bal, lambda)) {
            return true;
        }
    }
    return false;
}

} // namespace detail

/**
 * @brief Computes the controllability Gramian W_c of a model, in its time domain.
 *
 * Solves the Lyapunov equation that measures how strongly each state direction is excited by the
 * input, continuous or discrete as `sys.Ts` says:
 * - continuous (Ts = 0): @f$ A W_c + W_c A^\top + B B^\top = 0 @f$
 * - discrete (Ts > 0):   @f$ A W_c A^\top - W_c + B B^\top = 0 @f$
 *
 * @f$ W_c @f$ is positive definite if and only if @f$ (A,B) @f$ is controllable. The Gramian is finite only for a stable
 * @f$ A @f$ (Hurwitz / Schur); an unstable @f$ A @f$ returns damp::nullopt even when the Lyapunov
 * equation itself is solvable. Only A, B, and Ts are read.
 *
 * @code
 * constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 0.0}}};
 * constexpr auto       Wc = stability::controllability_gramian(sys); // continuous: Ts = 0
 * @endcode
 *
 * @note Compare with MATLAB®'s `gram(sys, 'c')`.
 * @see `observability_gramian`, `lyap`, and `dlyap`.
 *
 * @param sys Model, continuous or discrete.
 * @return W_c (NX × NX), or damp::nullopt if A is not stable, the solve is singular, or Ts gives no
 *         time domain (negative or not finite).
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> controllability_gramian(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return damp::nullopt; // no time domain
    }
    return detail::gramian_lyapunov(sys.A, Matrix<NX, NX, T>{sys.B * sys.B.transpose()}, detail::domain_of(sys.Ts));
}

/**
 * @brief Computes the observability Gramian W_o of a model, in its time domain.
 *
 * Solves the dual Lyapunov equation that measures how strongly each state direction shows up in the
 * output, continuous or discrete as `sys.Ts` says:
 * - continuous (Ts = 0): @f$ A^\top W_o + W_o A + C^\top C = 0 @f$
 * - discrete (Ts > 0):   @f$ A^\top W_o A - W_o + C^\top C = 0 @f$
 *
 * @f$ W_o @f$ is positive definite if and only if @f$ (A,C) @f$ is observable. The Gramian is finite only for a stable
 * @f$ A @f$; an unstable @f$ A @f$ returns damp::nullopt. Only A, C, and Ts are read.
 *
 * @note Compare with MATLAB®'s `gram(sys, 'o')`.
 * @see `controllability_gramian`, `lyap`, and `dlyap`.
 *
 * @param sys Model, continuous or discrete.
 * @return W_o (NX × NX), or damp::nullopt if A is not stable, the solve is singular, or Ts gives no
 *         time domain (negative or not finite).
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> observability_gramian(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return damp::nullopt; // no time domain
    }
    return detail::gramian_lyapunov(Matrix<NX, NX, T>(sys.A.transpose()), Matrix<NX, NX, T>{sys.C.transpose() * sys.C}, detail::domain_of(sys.Ts));
}

/**
 * @brief Returns the numerical rank of a matrix, as `mat::rank` does.
 *
 * @param M   Input matrix
 * @return The number of singular values above the default tolerance
 */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr size_t rank(const Matrix<R, C, T>& M) {
    return mat::rank(M);
}

/** @brief Returns the numerical rank of a matrix to a relative tolerance: singular values ≤ tol·σ_max count as zero. */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr size_t rank(const Matrix<R, C, T>& M, T tol) {
    return mat::rank(M, tol);
}

/**
 * @brief Returns whether the pair (A, B) is controllable.
 *
 * The controllable subspace, built by the staircase construction, has dimension NX. The tolerance NX·64·eps is relative to the plant's fastest rate and
 * to B, so the answer is invariant to the signal and time units.
 *
 * @param A State matrix
 * @param B Input matrix
 * @return true if (A, B) is controllable
 */
template<size_t NX, size_t NU, typename T = double>
[[nodiscard]] constexpr bool is_controllable(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B) {
    return detail::controllable_subspace(A, B, static_cast<T>(NX) * T{64} * eps<T>()).dim == NX;
}

/**
 * @brief Returns whether the pair (A, C) is observable.
 *
 * Dual of is_controllable(): the controllable subspace of (Aᵀ, Cᵀ) has dimension NX.
 *
 * @param A State matrix
 * @param C Output matrix
 * @return true if (A, C) is observable
 */
template<size_t NX, size_t NY, typename T = double>
[[nodiscard]] constexpr bool is_observable(const Matrix<NX, NX, T>& A, const Matrix<NY, NX, T>& C) {
    return detail::controllable_subspace(Matrix<NX, NX, T>(A.transpose()), Matrix<NX, NY, T>(C.transpose()), static_cast<T>(NX) * T{64} * eps<T>()).dim == NX;
}

/**
 * @brief Returns whether a model's pair (A, B) is controllable: its input reaches every state.
 *
 * As is_controllable(A, B): controllability does not depend on the time domain, so Ts is not read.
 *
 * @param sys State-space model; only A and B are used
 * @return true if (A, B) is controllable
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool is_controllable(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    return is_controllable(sys.A, sys.B);
}

/**
 * @brief Returns whether a model's pair (A, C) is observable: its readings show every state.
 *
 * As is_observable(A, C): observability does not depend on the time domain, so Ts is not read.
 *
 * @param sys State-space model; only A and C are used
 * @return true if (A, C) is observable
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool is_observable(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    return is_observable(sys.A, sys.C);
}

/**
 * @brief Returns whether a model's pair (A, B) is stabilizable: every mode its input cannot reach is stable.
 *
 * (A, B) is stabilizable iff every uncontrollable eigenvalue of A is stable: |λ| < 1
 * (discrete, sys.Ts > 0) or Re λ < 0 (continuous, sys.Ts = 0). An eigenvalue λ is
 * uncontrollable when rank([λI − A, B]) < n (the PBH test).
 *
 * The pair is balanced first, by a diagonal scaling, so the verdict does not
 * depend on the units of the states. An eigenvalue within √ε of the boundary (relative to
 * ‖A‖ when continuous) counts as unstable: one on it (an integrator, a random-walk
 * disturbance) is computed to roundoff on either side, and the Riccati certificates use the
 * same band.
 *
 * @see "Optimal Control" (Anderson & Moore, 1990), §2.4
 *
 * @param sys State-space model; only A, B and Ts are used
 * @return true if (A, B) is stabilizable
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool is_stabilizable(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return false; // no time domain: no stability region
    }
    return sys.is_discrete() ? !detail::uncontrollable_mode<detail::TimeDomain::discrete>(sys.A, sys.B, detail::Modes::unstable)
                             : !detail::uncontrollable_mode<detail::TimeDomain::continuous>(sys.A, sys.B, detail::Modes::unstable);
}

/**
 * @brief Returns whether a model is stable, in the time domain its Ts gives.
 *
 * Continuous (sys.Ts = 0): every eigenvalue of A has Re(λ) < 0. Discrete (sys.Ts > 0):
 * every eigenvalue has |λ| < 1. An eigenvalue computation that does not converge
 * reports unstable. A model in float is judged in double, by squaring A, or its bilinear map where it
 * is continuous, which is closer to A's own poles than eigenvalues computed in float.
 *
 * @param sys State-space model; only A and Ts are used
 * @return true if every pole is inside the domain's stability region
 *
 * @note Compare with MATLAB®'s isstable(sys).
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool is_stable(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return false; // no time domain: no stability region
    }
    return sys.is_discrete() ? detail::poles_within(sys.A, T{1}) : detail::poles_left_of(sys.A, T{0});
}

/**
 * @brief Returns the distance from a model's poles to its stability boundary, positive inside.
 *
 * Continuous (sys.Ts = 0): −max Re(λ), the distance to the imaginary axis. Discrete
 * (sys.Ts > 0): 1 − max |λ|, the distance to the unit circle. Positive is stable; a
 * non-converged eigenvalue computation returns −1. A system with no states (a static gain)
 * returns 1 when discrete and the largest finite T when continuous.
 *
 * @param sys State-space model; only A and Ts are used
 * @return Stability margin (positive = stable, negative = unstable)
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr T stability_margin(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    const auto eigen = mat::compute_eigenvalues(sys.A);
    if (!eigen.success || (!sys.is_discrete() && !sys.is_continuous())) {
        return T{-1}; // negative margin signals "not provably stable"; also no time domain
    }
    const bool discrete = sys.is_discrete();
    T          worst = discrete ? T{0} : -damp::numeric_limits<T>::max(); // finite sentinel: NX = 0 has no eigenvalue to start from
    for (size_t i = 0; i < NX; ++i) {
        const T v = discrete ? eigen.values[i].abs() : eigen.values[i].real();
        if (v > worst) {
            worst = v;
        }
    }
    return discrete ? (T{1} - worst) : -worst;
}

/**
 * @brief Computes the poles of a plant under state feedback u = −K·x, the eigenvalues of A − B·K.
 *
 * @tparam NX  Number of states
 * @tparam NU  Number of inputs
 * @tparam T   Numeric type (default: double)
 * @param A    State matrix
 * @param B    Control input matrix
 * @param K    State feedback gain matrix (u = -K*x)
 *
 * @return The closed-loop pole locations (eigenvalues as complex numbers), or damp::nullopt when the
 *         eigenvalue computation does not converge
 */
template<size_t NX, size_t NU, typename T = double>
[[nodiscard]] constexpr damp::optional<damp::array<damp::complex<T>, NX>> closed_loop_poles(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NU, NX, T>& K
) {
    const auto eigen = mat::compute_eigenvalues(Matrix<NX, NX, T>(A - (B * K)));
    if (!eigen.success) {
        return damp::nullopt;
    }
    return eigen.values;
}

} // namespace stability
} // namespace damp
