// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/riccati.hpp"

/**
 * @file riccati_design.hpp
 * @brief The solvers behind dare() and care(), and what the LQ, Kalman, and MPC designs run on: SDA, QZ,
 *        and the Hamiltonian's Schur form, Newton steps and the certificates, why a solve failed, the
 *        Van Loan integral and the cost per step it gives, and the bare LQ gains
 */

#include "damp/backend.hpp"
#include "damp/design/lqr_cost.hpp"
#include "damp/design/lyapunov.hpp"
#include "damp/design/riccati_types.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp" // the factors of factored_sum
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/concat.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/generalized_eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/detail/held_motion.hpp" // exp_series

namespace damp {

namespace detail {

using mat::detail::gebal_log2_scale;
using mat::detail::reorder_schur;
using mat::detail::scale_by_pow2;
using mat::detail::schur_subdiagonal;

/** @brief A Riccati solution and why it failed: X is meaningful only when status is ok. */
template<size_t NX, typename T>
struct [[nodiscard]] RiccatiSolution {
    Matrix<NX, NX, T>                 X{}; ///< Stabilizing solution (status ok)
    damp::array<damp::complex<T>, NX> e{}; ///< Closed-loop poles eig(A − BK) the certificate read (status ok)

    /** @brief ok, or the cause class of the failure. */
    design::DesignStatus status{design::DesignStatus::not_converged};
};

/** @brief The residual of a Riccati equation at X, the gain, and closed loop it implies, and its relative size. */
template<size_t NX, size_t NU, typename T>
struct RiccatiResidual {
    Matrix<NX, NX, T> res{};        ///< R(X), symmetrized
    Matrix<NU, NX, T> K{};          ///< the gain at X: R⁻¹(BᵀX + Nᵀ) or (R + BᵀXB)⁻¹(BᵀXA + Nᵀ)
    Matrix<NX, NX, T> Acl{};        ///< A − BK
    T                 rel{T{1}};    ///< ‖R(X)‖_F / Σ ‖term‖_F
    T                 floor{T{1}};  ///< max(1, ρ): how far rounding X alone can lift rel above n·ε
    bool              valid{false}; ///< the gain solve succeeded and rel is finite
};

/**
 * @brief Riccati residual in the factored form, from the original data.
 *
 * CARE: R(X) = AᵀX + XA − (XB + N) K + Q,         K = R⁻¹(BᵀX + Nᵀ).
 * DARE: R(X) = AᵀXA − X − (AᵀXB + N) K + Q,      K = (R + BᵀXB)⁻¹(BᵀXA + Nᵀ).
 *
 * The quadratic term is formed through the gain, never as X·(B R⁻¹ Bᵀ)·X: with a small R
 * (cheap control) G = B R⁻¹ Bᵀ is huge while XB is tiny, and X G X then cancels to an
 * O(1) result from O(‖X‖²‖G‖) terms, losing every digit the residual is meant to measure.
 * rel is the residual over the sum of the terms' norms, so it is unit-free.
 *
 * floor is the reach of rounding: perturbing X by ε|X| moves R(X) by the closed-loop
 * Lyapunov (Stein) operator, at most ε·‖|A_cl|ᵀ|X| + |X||A_cl|‖ (‖|A_cl|ᵀ|X||A_cl| + |X|‖),
 * so ρ, that over Σ‖terms‖, is how many n·ε of residual even the correctly rounded solution
 * may carry. It is about 1 unless ‖A_cl‖ dwarfs the terms, as with cheap control, whose fast
 * closed-loop poles sit near −1/√R. The gain solve's own rounding, ε|S| on S = R (+ BᵀXB), moves
 * the quadratic term by up to ε‖|K|ᵀ|S||K|‖, which counts where K's entries cancel in BK: inputs
 * that push nearly the same way, with nothing in R to share them.
 */
template<TimeDomain D, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr RiccatiResidual<NX, NU, T> riccati_residual(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N,
    const Matrix<NX, NX, T>& X
) {
    RiccatiResidual<NX, NU, T>        out{};
    damp::array<Matrix<NX, NX, T>, 4> terms{};
    Matrix<NU, NU, T>                 S = R; // what the gain divides by
    if constexpr (D == TimeDomain::discrete) {
        const Matrix<NX, NX, T> XA = X * A;
        const Matrix<NX, NU, T> XB = X * B;
        S = Matrix<NU, NU, T>(R + (B.t() * XB));
        const auto K = mat::solve(S, Matrix<NU, NX, T>((B.t() * XA) + N.t()));
        if (!K) {
            return out;
        }
        out.K = K.value();
        terms = {Matrix<NX, NX, T>(A.t() * XA), X * T{-1}, Matrix<NX, NX, T>(((A.t() * XB) + N) * out.K) * T{-1}, Q};
    } else {
        const Matrix<NX, NU, T> L = (X * B) + N;
        const auto              K = mat::solve(S, Matrix<NU, NX, T>(L.t()));
        if (!K) {
            return out;
        }
        out.K = K.value();
        terms = {Matrix<NX, NX, T>(A.t() * X), Matrix<NX, NX, T>(X * A), Matrix<NX, NX, T>(L * out.K) * T{-1}, Q};
    }
    out.Acl = A - (B * out.K);
    Matrix<NX, NX, T> res = Matrix<NX, NX, T>::zeros();
    T                 den{0};
    for (const auto& t : terms) {
        res = res + t;
        den += t.norm();
    }
    const Matrix<NX, NX, T> absX = mat::transform(X, [](T v) { return damp::abs(v); });
    const Matrix<NX, NX, T> absAcl = mat::transform(out.Acl, [](T v) { return damp::abs(v); });
    const Matrix<NX, NX, T> reach = (D == TimeDomain::discrete) ? Matrix<NX, NX, T>((absAcl.t() * absX * absAcl) + absX)
                                                                : Matrix<NX, NX, T>((absAcl.t() * absX) + (absX * absAcl));
    out.res = (res + res.t()) * static_cast<T>(0.5);
    out.rel = (den > T{0}) ? (res.norm() / den) : res.norm();
    const Matrix<NU, NX, T> absK = mat::transform(out.K, [](T v) { return damp::abs(v); });
    const Matrix<NU, NU, T> absS = mat::transform(S, [](T v) { return damp::abs(v); });
    const T                 gain_reach = Matrix<NX, NX, T>(absK.t() * absS * absK).norm();
    out.floor = (den > T{0}) ? damp::max(T{1}, damp::max(reach.norm(), gain_reach) / den) : T{1};
    out.valid = damp::isfinite(out.rel) && damp::isfinite(out.floor);
    return out;
}

/**
 * @brief Relative residual a Riccati solution is polished to: 4·n·ε.
 *
 * Forming each term of the residual is a length-n inner product, so the computed relative
 * residual of the exact solution is itself of order n·ε; below that a Newton step cannot be
 * confirmed to help. 4·n·ε stops on the step that reaches the rounding floor, 8× inside the
 * 32·n·ε the oracle suite (tests/test_oracle_*.cpp) holds the designs to.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr T riccati_polish_tol() {
    return T{4} * static_cast<T>(NX) * eps<T>();
}

/**
 * @brief The residual certificate: a relative residual above 32·n·ε·floor is a failed solve.
 *
 * After the Newton polish the residual of a solvable problem sits at its rounding floor
 * (RiccatiResidual::floor n·ε) whatever the conditioning of X: the residual is a backward
 * error. One that stays 8× above the polish target, at that floor, did not converge.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool riccati_residual_certified(const RiccatiResidual<NX, NU, T>& r) {
    return r.valid && r.rel <= T{8} * riccati_polish_tol<NX, T>() * r.floor;
}

/** @brief A polished Riccati solution and its residual. */
template<size_t NX, size_t NU, typename T>
struct PolishedRiccati {
    Matrix<NX, NX, T>          X{}; ///< the solution after the polish
    RiccatiResidual<NX, NU, T> r{}; ///< its residual, gain, and closed loop
};

/**
 * @brief Newton (Kleinman / Hewer) steps on a Riccati solution while its residual is above n·ε.
 *
 * One step linearizes the equation at X about the closed loop A_cl = A − BK(X) and solves
 * for the correction, A_clᵀ dX + dX A_cl = −R(X) (lyap) or A_clᵀ dX A_cl − dX = −R(X)
 * (dlyap), so the residual of X + dX is quadratic in dX. From a Schur, QZ, or SDA answer, which
 * already lies in the region where Newton converges quadratically, it reaches
 * riccati_polish_tol() in one or two steps; there (residual below 10⁻²) a step that does not
 * decrease the residual is discarded and ends the polish.
 *
 * From a start further out whose gain is stabilizing (digits lost to a tiny R), the
 * steps are Hewer's (Kleinman's) iteration: every iterate stays stabilizing and X decreases
 * monotonically to the stabilizing solution, while the residual need not, so those steps are
 * taken whatever the residual does. Any other start (residual above 10⁻², gain not
 * stabilizing) is returned as is. At most 30 steps are taken.
 *
 * @see "On an iterative technique for Riccati equation computations" (Kleinman, 1968)
 * @see "An iterative technique for the computation of the steady state gains for the discrete
 *      optimal regulator" (Hewer, 1971)
 */
template<TimeDomain D, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr PolishedRiccati<NX, NU, T> riccati_newton_polish(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N,
    const Matrix<NX, NX, T>& X0
) {
    constexpr bool             kDiscrete = D == TimeDomain::discrete;
    PolishedRiccati<NX, NU, T> out{.X = X0, .r = riccati_residual<D>(A, B, Q, R, N, X0)};
    const T                    target = riccati_polish_tol<NX, T>();
    const T                    polish_below = static_cast<T>(1e-2);
    constexpr int              kMaxSteps = 30;
    const auto                 stabilizing = [](const Matrix<NX, NX, T>& Acl) {
        const auto ev = mat::eigenvalues(Acl);
        for (size_t i = 0; i < NX && ev.success; ++i) {
            if (kDiscrete ? !(ev.values[i].abs() < T{1}) : !(ev.values[i].real() < T{0})) {
                return false;
            }
        }
        return ev.success;
    };
    const bool hewer = out.r.valid && !(out.r.rel < polish_below) && stabilizing(out.r.Acl);
    for (int step = 0; step < kMaxSteps; ++step) {
        const bool far = !(out.r.rel < polish_below);
        if (!out.r.valid || !(out.r.rel > target) || (far && !hewer)) {
            break;
        }
        const Matrix<NX, NX, T>           Acl_t = out.r.Acl.t();
        damp::optional<Matrix<NX, NX, T>> dX{};
        if constexpr (kDiscrete) {
            dX = dlyap(Acl_t, out.r.res);
        } else {
            dX = lyap(Acl_t, out.r.res);
        }
        if (!dX) {
            break;
        }
        const Matrix<NX, NX, T> stepped = out.X + dX.value();
        const Matrix<NX, NX, T> trial = (stepped + stepped.t()) * static_cast<T>(0.5);
        const auto              next = riccati_residual<D>(A, B, Q, R, N, trial);
        if (!next.valid || (!far && !(next.rel < out.r.rel))) {
            break;
        }
        out.X = trial;
        out.r = next;
    }
    return out;
}

/**
 * @brief Solve DARE via Structure-Preserving Doubling Algorithm (SDA)
 *
 * Solves AᵀXA − X − (AᵀXB + N)(R + BᵀXB)⁻¹(BᵀXA + Nᵀ) + Q = 0
 *
 * Quadratic convergence (doubles correct digits each iteration).
 * Requires R positive definite (needs R⁻¹ for cross-term reduction).
 * No precondition checks — use dare() for validated entry point.
 *
 * @see "Structure-preserving algorithms for periodic discrete-time algebraic Riccati equations" (Chu et al., 2004)
 * @see "Optimal Control" (Anderson & Moore, 1990), §4.3
 */
template<size_t NX, size_t NU, typename T = double>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> dare_sda(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{}
) {
    //! Handle cross-term N by reducing to standard form:
    //!   A_bar = A − B R⁻¹ Nᵀ,  Q_bar = Q − N R⁻¹ Nᵀ
    //! Solve via R * X = Nᵀ  and  R * X = Bᵀ  to avoid explicit R⁻¹, R factored once
    const auto R_lu = mat::lu(R);
    if (!R_lu) {
        return damp::nullopt;
    }
    const auto R_inv_Nt_opt = mat::detail::lu_solved(*R_lu, N.transpose());
    if (!R_inv_Nt_opt) {
        return damp::nullopt;
    }
    const Matrix R_inv_Nt = R_inv_Nt_opt.value();

    const Matrix            A_eff = A - B * R_inv_Nt;
    const Matrix<NX, NX, T> Q_fold = Q - N * R_inv_Nt;
    const Matrix<NX, NX, T> Q_eff = (Q_fold + Q_fold.t()) * T{0.5}; // the product is symmetric only to roundoff

    //! Compute Gk = B R⁻¹ Bᵀ via solve: R * X = Bᵀ → X = R⁻¹Bᵀ → Gk = B * X
    const auto R_inv_Bt_opt = mat::detail::lu_solved(*R_lu, B.transpose());
    if (!R_inv_Bt_opt) {
        return damp::nullopt;
    }

    //! Structure-preserving Doubling Algorithm (SDA) for DARE:
    //!   Initialize:  Ak = A,  Gk = B R⁻¹ Bᵀ,  Hk = Q
    //!   Iterate:
    //!     Vk = (I + Gk Hk)⁻¹  (solved via LU)
    //!     Ak₊₁ = Ak Vk Ak
    //!     Gk₊₁ = Gk + Ak Vk Gk Akᵀ
    //!     Hk₊₁ = Hk + Akᵀ Hk Vk Ak
    //!   Converges quadratically: Hk → X for any stabilizable/detectable pair.

    Matrix<NX, NX, T> Ak = A_eff;
    Matrix<NX, NX, T> Gk = mat::detail::symmetric_product(B, R_inv_Bt_opt.value());
    Matrix<NX, NX, T> Hk = Q_eff;

    const T   tol = default_tol<T>(); // relative: 1e-6f / 1e-12 of ‖X‖, so a covariance in m² converges like one in counts²
    const int max_iter = 100;         //! Quadratic convergence needs far fewer iterations
    bool      converged = false;

    for (int iter = 0; iter < max_iter; ++iter) {
        //! Wk = I + Gk Hk, factored once and solved for Wk⁻¹Ak and Wk⁻¹Gk — never Wk⁻¹ itself
        //! (six products per step, not ten).
        const Matrix<NX, NX, T> Wk = Matrix<NX, NX, T>::identity() + (Gk * Hk);
        const auto              Wk_lu = mat::lu(Wk);
        if (!Wk_lu) {
            return damp::nullopt;
        }
        const auto WinvA_opt = mat::detail::lu_solved(*Wk_lu, Ak);
        const auto WinvG_opt = mat::detail::lu_solved(*Wk_lu, Gk);
        if (!WinvA_opt || !WinvG_opt) {
            return damp::nullopt;
        }
        const Matrix<NX, NX, T>& WinvA = WinvA_opt.value();
        const Matrix<NX, NX, T>& WinvG = WinvG_opt.value();
        const Matrix<NX, NX, T>  AkT = Ak.t();

        const Matrix Ak_next = Ak * WinvA;
        //! Wk⁻¹Gk and Hk Wk⁻¹ are symmetric, so both updates are: half of each last product.
        const Matrix Gk_next = Gk + mat::detail::symmetric_product(Matrix<NX, NX, T>(Ak * WinvG), AkT);
        const Matrix Hk_next = Hk + mat::detail::symmetric_product(AkT, Matrix<NX, NX, T>(Hk * WinvA));

        const T diff = (Hk_next - Hk).norm();
        Ak = Ak_next;
        Gk = Gk_next;
        Hk = Hk_next;

        if (diff <= tol * Hk.norm()) {
            converged = true;
            break;
        }
    }

    if (!converged) {
        return damp::nullopt;
    }

    //! Symmetrize for numerical cleanup
    return (Hk + Hk.t()) * static_cast<T>(0.5);
}

/**
 * @brief The state exponents sᵢ of a symplectic balance D = diag(2^s, 2^−s) from the magnitudes @p mag
 *
 * Scale-only xGEBAL on @p mag (zero diagonal, overwritten), then the Benner projection
 * sᵢ = round((e_{n+i} − eᵢ)/2) of the states' and costates' exponents. @p e receives xGEBAL's own,
 * which a Riccati pencil's inputs, past the first 2n, are scaled by. All zero for a non-finite
 * entry.
 *
 * @return false when every sᵢ is zero
 * @see "Symplectic Balancing of Hamiltonian Matrices" (Benner, 2001), SIAM J. Sci. Comput. 22(5),
 *      https://doi.org/10.1137/S1064827500367993
 */
template<size_t NX, size_t M, typename T>
constexpr bool symplectic_exponents(Matrix<M, M, T>& mag, damp::array<int, NX>& s, damp::array<int, M>& e) {
    static_assert(M >= 2 * NX);
    if (!gebal_log2_scale(mag, e)) {
        return false;
    }
    const int* const at = e.data(); // g++ -O3 folds the M-sized instances, then warns on an array type of the larger M
    constexpr int    kCap = 60;
    bool             any = false;
    for (size_t i = 0; i < NX; ++i) {
        const T half = damp::clamp(static_cast<T>(at[NX + i] - at[i]) * static_cast<T>(0.5), static_cast<T>(-kCap), static_cast<T>(kCap));
        s[i] = static_cast<int>(damp::nearbyint(half)); // |half| ≤ kCap: the cast is in range
        any = any || s[i] != 0;
    }
    return any;
}

/**
 * @brief Symplectic diagonal balance of a 2n×2n Hamiltonian (symplectic_exponents()).
 *
 * The similarity D = diag(2^s, 2^{−s}) stays symplectic. H is replaced by D H D⁻¹. @p s receives the
 * state exponents; the original CARE solution is recovered by Xᵢⱼ *= 2^{sᵢ+sⱼ}.
 * A non-finite scaled entry leaves H untouched and @p s zero.
 */
template<size_t NX, typename T>
constexpr void balance_hamiltonian(Matrix<2 * NX, 2 * NX, T>& H, damp::array<int, NX>& s) {
    constexpr size_t M = 2 * NX;
    Matrix<M, M, T>  Mag = Matrix<M, M, T>::zeros();
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = 0; j < M; ++j) {
            if (i != j) {
                Mag(i, j) = damp::abs(H(i, j));
            }
        }
    }
    damp::array<int, M> e{};
    const bool          any = symplectic_exponents(Mag, s, e);
    if (!any) {
        return;
    }
    Matrix<M, M, T> Hb = H;
    for (size_t i = 0; i < M; ++i) {
        const int er = (i < NX) ? s[i] : -s[i - NX];
        for (size_t j = 0; j < M; ++j) {
            const int ec = (j < NX) ? s[j] : -s[j - NX];
            const T   v = scale_by_pow2(H(i, j), er - ec);
            if (!damp::isfinite(v)) {
                for (size_t k = 0; k < NX; ++k) {
                    s[k] = 0;
                }
                return;
            }
            Hb(i, j) = v;
        }
    }
    H = Hb;
}

/**
 * @brief True when the leading @p n eigenvalues of a real Schur form are stable.
 *
 * A block that crosses the cut, or whose real part is positive by more than a few
 * ulps of the largest entry of the form, means the stable subspace was not isolated.
 */
template<size_t M, typename T>
[[nodiscard]] constexpr bool schur_prefix_stable(const Matrix<M, M, T>& Tm, size_t n) {
    T tmax = T{0};
    for (size_t r = 0; r < M; ++r) {
        for (size_t c = 0; c < M; ++c) {
            tmax = damp::max(tmax, damp::abs(Tm(r, c)));
        }
    }
    const T margin = (eps<T>() * T{1024}) * tmax;
    size_t  i = 0;
    while (i < n) {
        const size_t b = schur_subdiagonal(Tm, i) ? size_t{2} : size_t{1};
        if (i + b > n) {
            return false;
        }
        const T re = (b == 2) ? (static_cast<T>(0.5) * (Tm(i, i) + Tm(i + 1, i + 1))) : Tm(i, i);
        if (re > margin) {
            return false;
        }
        i += b;
    }
    return true;
}

/**
 * @brief Laub's symmetry test on the stabilizing basis: U₁₁ᵀ U₂₁ ≈ symmetric.
 *
 * A large skew part means the selected subspace is not Lagrangian (the stable
 * eigenvalues were not separated from their unstable mirrors). The threshold
 * matches SciPy's: max(1000 ε, 0.1 ‖U₁₁ᵀ U₂₁‖), with the Frobenius norm in
 * place of the 1-norm.
 *
 * @see "A Schur method for solving algebraic Riccati equations" (Laub, 1979), Theorem 5
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr bool care_basis_symmetric(const Matrix<NX, NX, T>& U11, const Matrix<NX, NX, T>& U21) {
    const Matrix<NX, NX, T> gram = U11.transpose() * U21;
    const Matrix<NX, NX, T> skew = gram - gram.transpose();
    const T                 tol = damp::max(eps<T>() * T{1000}, static_cast<T>(0.1) * gram.norm());
    return skew.norm() <= tol;
}

/**
 * @brief X = U₂₁ U₁₁⁻¹ with rows of U₁₁ᵀ equilibrated before the LU solve.
 *
 * Row scaling leaves X unchanged and makes partial pivoting choose pivots by
 * their size relative to their row (scaled partial pivoting), so a basis with
 * rows of very different magnitude is not pivoted on its largest row alone; a
 * genuinely singular U₁₁ still has a zero row.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>>
care_basis_solve(const Matrix<NX, NX, T>& U11, const Matrix<NX, NX, T>& U21) {
    Matrix<NX, NX, T> Ut = U11.transpose();
    Matrix<NX, NX, T> Rt = U21.transpose();
    for (size_t i = 0; i < NX; ++i) {
        T row_max = T{0};
        for (size_t j = 0; j < NX; ++j) {
            row_max = damp::max(row_max, damp::abs(Ut(i, j)));
        }
        if (!(row_max > T{0}) || !damp::isfinite(row_max)) {
            return damp::nullopt;
        }
        const T inv = T{1} / row_max;
        for (size_t j = 0; j < NX; ++j) {
            Ut(i, j) *= inv;
            Rt(i, j) *= inv;
            if (!damp::isfinite(Ut(i, j)) || !damp::isfinite(Rt(i, j))) {
                return damp::nullopt;
            }
        }
    }
    const auto Xt = mat::lu_solve(Ut, Rt);
    if (!Xt) {
        return damp::nullopt;
    }
    return Xt.value().transpose();
}

/**
 * @brief Map a balanced CARE solution back to the original coordinates.
 *
 * X = D₁ X_b D₁ with D₁ = diag(2^s), then symmetrized.
 */
template<size_t NX, typename T>
constexpr Matrix<NX, NX, T> care_unscale(Matrix<NX, NX, T> X, const damp::array<int, NX>& s) {
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            X(i, j) = scale_by_pow2(X(i, j), s[i] + s[j]);
        }
    }
    return (X + X.transpose()) * static_cast<T>(0.5);
}

/** @brief The pencil H − λJ of a DARE's stationarity conditions on (x, λ, u), with neither R nor A inverted (dare_qz). */
template<size_t E, typename T>
struct SymplecticPencil {
    Matrix<E, E, T> H{}; ///< The map of this sample's x, λ, and u
    Matrix<E, E, T> J{}; ///< The map of the next one's
};

/** @copybrief SymplecticPencil */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr SymplecticPencil<(2 * NX) + NU, T> symplectic_pencil(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N
) {
    constexpr size_t                   M = 2 * NX;
    SymplecticPencil<(2 * NX) + NU, T> out{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            out.H(i, j) = A(i, j);
            out.H(NX + i, j) = -Q(i, j);
            out.J(NX + i, NX + j) = A(j, i);
        }
        out.H(NX + i, NX + i) = T{1};
        out.J(i, i) = T{1};
        for (size_t j = 0; j < NU; ++j) {
            out.H(i, M + j) = B(i, j);
            out.H(NX + i, M + j) = -N(i, j);
            out.H(M + j, i) = N(i, j);
            out.J(M + j, NX + i) = -B(i, j);
        }
    }
    for (size_t i = 0; i < NU; ++i) {
        for (size_t j = 0; j < NU; ++j) {
            out.H(M + i, M + j) = R(i, j);
        }
    }
    return out;
}

/**
 * @brief Solve the DARE from the stable deflating subspace of its extended symplectic pencil, by QZ
 *
 * With x₊ = Ax + Bu and the costate λ, the optimality conditions are H·z = J·z₊ on z = (x, λ, u):
 * @f[ H = \begin{bmatrix} A & 0 & B \\ -Q & I & -N \\ N^\top & 0 & R \end{bmatrix},\quad
 *     J = \begin{bmatrix} I & 0 & 0 \\ 0 & A^\top & 0 \\ 0 & -B^\top & 0 \end{bmatrix} @f]
 * Neither R nor A is inverted, so a singular R (with a cross term or without), a tiny one, and a
 * singular A (a delay chain, a deadbeat plant) are ordinary data. An orthogonal transform that
 * triangularizes the input columns (B, −N, R) leaves a 2NX×2NX pencil in (x, λ); its generalized
 * Schur form is ordered with the NX eigenvalues inside the unit circle first, and the leading
 * columns [U₁₁; U₂₁] of Z give X = U₂₁ U₁₁⁻¹.
 *
 * The pencil is balanced first by a symplectic scaling of the states and costates and a scaling of
 * the inputs, all exact powers of two.
 *
 * No precondition checks — use dare() for the validated entry point.
 *
 * @return X, or damp::nullopt when QZ does not converge, the pencil has not NX eigenvalues inside
 *         the circle that can be ordered first, or their subspace is not a graph over x
 * @see "A Generalized Eigenvalue Approach for Solving Riccati Equations" (Van Dooren, 1981), SIAM J.
 *      Sci. Stat. Comput. 2(2)
 * @see "Generalized Eigenproblem Algorithms and Software for Algebraic Riccati Equations" (Arnold &
 *      Laub, 1984), Proc. IEEE 72(12)
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> dare_qz(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N
) {
    constexpr size_t M = 2 * NX;
    constexpr size_t E = M + NU;
    auto [H, J] = symplectic_pencil(A, B, Q, R, N);

    Matrix<E, E, T> mag{};
    for (size_t i = 0; i < E; ++i) {
        for (size_t j = 0; j < E; ++j) {
            mag(i, j) = (i == j) ? T{0} : damp::abs(H(i, j)) + damp::abs(J(i, j));
        }
    }
    damp::array<int, NX> s{};
    damp::array<int, E>  e{};
    static_cast<void>(symplectic_exponents(mag, s, e));
    for (size_t i = 0; i < NX; ++i) { // D⁻¹(H − λJ)D with D = diag(2^e)
        e[i] = -s[i];
        e[NX + i] = s[i];
    }
    H = mat::detail::balanced(H, e);
    J = mat::detail::balanced(J, e);

    //! Householder on the input columns: below the first NU rows, no equation sees u.
    Matrix<E, NU, T> Hu = mat::block<E, NU>(H, 0, M);
    Matrix<E, M, T>  Hz = mat::block<E, M>(H, 0, 0);
    Matrix<E, M, T>  Jz = mat::block<E, M>(J, 0, 0);
    for (size_t k = 0; k < NU; ++k) {
        damp::array<T, E> v{};
        const T           beta = mat::detail::householder_vector(Hu, k, v);
        if (beta != T{0}) {
            mat::detail::apply_householder_left(Hu, v, beta, k, k);
            mat::detail::apply_householder_left(Hz, v, beta, k, 0);
            mat::detail::apply_householder_left(Jz, v, beta, k, 0);
        }
    }

    auto f = mat::detail::generalized_schur(Matrix<M, M, T>(mat::block<M, M>(Hz, NU, 0)), Matrix<M, M, T>(mat::block<M, M>(Jz, NU, 0)));
    if (!f.success || mat::detail::order_inside_unit_circle(f) != NX) {
        return damp::nullopt;
    }
    const Matrix<NX, NX, T> U11 = mat::block<NX, NX>(f.Z, 0, 0);
    const Matrix<NX, NX, T> U21 = mat::block<NX, NX>(f.Z, NX, 0);
    if (!care_basis_symmetric(U11, U21)) {
        return damp::nullopt;
    }
    const auto Xb = care_basis_solve(U11, U21);
    if (!Xb) {
        return damp::nullopt;
    }
    return care_unscale(*Xb, s);
}

/** @brief The cost with its cross term folded in: A − B R⁻¹ Nᵀ and Q − N R⁻¹ Nᵀ (R⁺ for a singular R). */
template<size_t NX, typename T>
struct CostPair {
    Matrix<NX, NX, T> A{}; ///< A − B R⁻¹ Nᵀ
    Matrix<NX, NX, T> Q{}; ///< Q − N R⁻¹ Nᵀ
};

/**
 * @copybrief CostPair
 *
 * Both differences cancel to roundoff for an output cost (Q = CᵀC, N = CᵀD, R = DᵀD), and the
 * PBH test balances the pair and scales its rows, which would lift that roundoff to a weight
 * or a coupling: a boundary mode of the zero dynamics then reads as seen. So an entry within
 * n·256·ε of the scale of its terms is set to zero: √(sᵢsⱼ) with sᵢ = max(|qᵢᵢ|, |(N R⁻¹ Nᵀ)ᵢᵢ|)
 * for Q (the tolerance riccati_weights_valid() allows), max(|aᵢⱼ|, |(B R⁻¹ Nᵀ)ᵢⱼ|) for A. The
 * scales follow the states' units, and with N = 0 nothing changes.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr CostPair<NX, T> cost_pair(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N
) {
    CostPair<NX, T> out{.A = A, .Q = Q};
    auto            Rinv_Nt = mat::cholesky_solve(R, N.transpose());
    if (!Rinv_Nt && !mat::all_of(N, [](T v) { return v == T{0}; })) {
        if (const auto R_pinv = mat::pseudo_inverse(R)) {
            Rinv_Nt = Matrix<NU, NX, T>(*R_pinv * N.transpose());
        }
    }
    if (Rinv_Nt) {
        const Matrix<NX, NX, T> BRN = B * Rinv_Nt.value();
        const Matrix<NX, NX, T> NRN = N * Rinv_Nt.value();
        out.A = A - BRN;
        out.Q = Q - NRN;
        out.Q = (out.Q + out.Q.t()) * T{0.5}; // the product is symmetric only to roundoff
        const T tol = static_cast<T>(NX) * T{256} * eps<T>();
        for (size_t i = 0; i < NX; ++i) {
            for (size_t j = 0; j < NX; ++j) {
                const T si = damp::max(damp::abs(Q(i, i)), damp::abs(NRN(i, i)));
                const T sj = damp::max(damp::abs(Q(j, j)), damp::abs(NRN(j, j)));
                if (damp::abs(out.Q(i, j)) <= tol * damp::sqrt(si * sj)) {
                    out.Q(i, j) = T{0};
                }
                if (damp::abs(out.A(i, j)) <= tol * damp::max(damp::abs(A(i, j)), damp::abs(BRN(i, j)))) {
                    out.A(i, j) = T{0};
                }
            }
        }
    }
    return out;
}

/** @brief @p M with each row, then each column, divided by its largest entry (a zero one left): the same rank, whatever the units. */
template<size_t R, size_t C, typename E>
constexpr Matrix<R, C, E> unit_rows_then_columns(Matrix<R, C, E> M) {
    using T = scalar_type_t<E>;
    for (size_t i = 0; i < R; ++i) {
        T row{0};
        for (size_t j = 0; j < C; ++j) {
            row = damp::max(row, damp::abs(M(i, j)));
        }
        for (size_t j = 0; j < C && row > T{0}; ++j) {
            M(i, j) = M(i, j) / row;
        }
    }
    for (size_t j = 0; j < C; ++j) {
        T col{0};
        for (size_t i = 0; i < R; ++i) {
            col = damp::max(col, damp::abs(M(i, j)));
        }
        for (size_t i = 0; i < R && col > T{0}; ++i) {
            M(i, j) = M(i, j) / col;
        }
    }
    return M;
}

/**
 * @brief Whether a combination of the inputs is free: R v = 0 and B v = 0, so neither the cost nor the
 *        plant feels it and R + BᵀXB is singular at every X
 *
 * The rank of [B; R], rows then columns brought to unit size, so it does not depend on the units of
 * the states or the inputs.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool has_free_input(const Matrix<NX, NU, T>& B, const Matrix<NU, NU, T>& R) {
    return mat::rank(unit_rows_then_columns(vcat(B, R))) < NU;
}

/**
 * @brief Whether the cost misses a motion at @p lambda: an x and u, not both zero, with
 *        (A − λI)x + Bu = 0 on which xᵀQx + 2xᵀNu + uᵀRu is zero
 *
 * An invariant zero of the plant seen through the cost. With R > 0 it is a mode of A_eff that Q_eff
 * does not see (cost_pair()); with a singular R the inputs the cost does not weigh can hide more of
 * them, such as the sampling zero of a double integrator at z = −1 from a cost on its position alone.
 * The closed loop has a pole at each stable one, so one on the stability boundary leaves no
 * stabilizing solution. The rank of [A − λI, B; Q, N; Nᵀ, R], A balanced, rows then columns brought
 * to unit size, to 64·ε: rounding splits the pencil's double eigenvalue there by O(√ε) along the
 * radius, so the point of the boundary nearest to a computed pole is the zero itself to O(ε), and a
 * zero a little inside, which is legal, is told from it.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool cost_misses_motion_at(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N,
    damp::complex<T>         lambda
) {
    using Cplx = damp::complex<T>;
    const auto                           pair = stability::detail::balanced_pair(A, B);
    Matrix<(2 * NX) + NU, NX + NU, Cplx> M{};
    const auto&                          e = pair.e;
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            M(i, j) = Cplx{pair.A(i, j)} - ((i == j) ? lambda : Cplx{});
            M(NX + i, j) = Cplx{scale_by_pow2(Q(i, j), e[i] + e[j])};
        }
        for (size_t j = 0; j < NU; ++j) {
            M(i, NX + j) = Cplx{pair.B(i, j)};
            M(NX + i, NX + j) = Cplx{scale_by_pow2(N(i, j), e[i])};
            M((2 * NX) + j, i) = M(NX + i, NX + j);
        }
    }
    for (size_t i = 0; i < NU; ++i) {
        for (size_t j = 0; j < NU; ++j) {
            M((2 * NX) + i, NX + j) = Cplx{R(i, j)};
        }
    }
    return mat::rank(unit_rows_then_columns(M), T{64} * eps<T>()) < NX + NU;
}

/**
 * @brief True when A − BK is stable with every pole off the stability boundary by more than
 *        roundoff: Schur (@p D discrete) or Hurwitz.
 *
 * The certificate that X is the stabilizing Riccati solution. SDA can converge to a
 * non-stabilizing fixed point (Q = 0 with unstable A gives X = 0), and the anti-stabilizing
 * CARE solution has a tiny residual too; the residual alone cannot tell them apart. Two bands
 * on the distance inside the boundary (1 − |λ| or −Re λ), with the norm of the balanced closed
 * loop ‖D⁻¹(A − BK)D‖_F (D the scaling of mat::detail::balance_exponents) as the scale where
 * one is needed, so the verdict does not depend on the states' units or the time unit:
 * - within n·ε·max(1, ‖D⁻¹(A − BK)D‖_F) (discrete) or n·ε·‖D⁻¹(A − BK)D‖_F (continuous),
 *   the pole is on the boundary to within the roundoff of computing it: refused. No
 *   stabilizing solution has one.
 * - within √ε (discrete: |λ| has no units) or 4·√ε·‖D⁻¹(A − BK)D‖_F (continuous), the pole
 *   must be controllable, PBH on (A, B), and seen by the cost, the same test on
 *   (A_effᵀ, Q_eff) (cost_pair()). An uncontrollable mode is invariant under feedback, so one
 *   on the boundary stays there whatever X is. The maximal solution of a problem with a
 *   controllable boundary mode that Q does not see (a position loop that weights only
 *   velocity) leaves that mode's pole on the boundary too. Either is computed only to
 *   roundoff, amplified by the pole's condition number, or to O(√ε) when defective. The CARE's
 *   boundary pole is a defective double root of the Hamiltonian and lands up to about 2× outside
 *   √ε·‖D⁻¹(A − BK)D‖_F, hence the wider continuous band; the rank tests tell both cases from a
 *   lightly damped pole, so a wider band refuses only poles that fail them.
 * - with a pole within 16× that band, a boundary mode of A_eff that Q_eff does not see (the
 *   same test on the open loop's eigenvalues) is refused: no stabilizing solution exists, and
 *   the solve can leave that pole O(√ε) inside, up to 2× outside the band.
 * - with a singular R, a pole within 16× that band must not be a motion on the boundary the cost misses
 *   (cost_misses_motion_at()), tested at the boundary's nearest point.
 *
 * eigenvalues balances the closed loop, so the poles are computed to a relative
 * accuracy independent of the states' units. Where it isolates a pole by a permutation that pole is
 * exact, and its scaling of the rest is D whenever nothing is isolated. The PBH tests run on pairs
 * balanced by stability::detail::balanced_pair, which keeps a scaling only where it pays.
 *
 * @param ev The eigenvalues of @p Acl, which the solve computes once, for this test and for its
 *           result's poles
 * @see "Controllability and observability conditions of linear autonomous systems" (Hautus, 1969)
 */
template<TimeDomain D, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool closed_loop_certified(
    const Matrix<NX, NX, T>&       A,
    const Matrix<NX, NU, T>&       B,
    const Matrix<NX, NX, T>&       Q,
    const Matrix<NU, NU, T>&       R,
    const Matrix<NX, NU, T>&       N,
    const Matrix<NX, NX, T>&       Acl,
    const mat::EigenResult<NX, T>& ev
) {
    if (!ev.success) {
        return false;
    }
    constexpr bool     kDiscrete = D == TimeDomain::discrete;
    const T            bal_norm = balanced_norm(Acl); // the scale of the poles' roundoff
    const T            on_boundary = on_boundary_band<D, NX>(bal_norm);
    const T            band = damp::sqrt(eps<T>()) * (kDiscrete ? T{1} : T{4} * bal_norm);
    damp::array<T, NX> margin{};
    bool               in_band = false;
    bool               near = false;
    for (size_t i = 0; i < NX; ++i) {
        margin[i] = kDiscrete ? (T{1} - ev.values[i].abs()) : -ev.values[i].real(); // distance inside the boundary
        if (!damp::isfinite(margin[i]) || !(margin[i] > on_boundary)) {
            return false;
        }
        in_band = in_band || (margin[i] <= band);
        near = near || (margin[i] <= T{16} * band);
    }
    if (!near) {
        return true;
    }
    //! A boundary mode the cost does not see leaves no stabilizing solution, but the solve puts
    //! its pole only O(√ε) inside, at times outside the band: the open loop's is tested too.
    const auto              cost = cost_pair(A, B, Q, R, N);
    const Matrix<NX, NX, T> cost_At = cost.A.transpose();
    if (stability::detail::uncontrollable_mode<D>(cost_At, cost.Q, stability::detail::Modes::on_boundary)) {
        return false;
    }
    if (kDiscrete && !mat::cholesky(R).has_value()) {
        for (size_t i = 0; i < NX; ++i) {
            if (margin[i] <= T{16} * band && cost_misses_motion_at(A, B, Q, R, N, ev.values[i] / ev.values[i].abs())) {
                return false;
            }
        }
    }
    if (!in_band) {
        return true;
    }
    const auto pair = stability::detail::balanced_pair(A, B);
    const auto seen = stability::detail::balanced_pair(cost_At, cost.Q);
    for (size_t i = 0; i < NX; ++i) {
        if (margin[i] <= band && (stability::detail::uncontrollable_at(pair, ev.values[i]) || stability::detail::uncontrollable_at(seen, ev.values[i]))) {
            return false;
        }
    }
    return true;
}

/**
 * @brief Solve CARE via an ordered real Schur method (Laub), symplectically balanced.
 *
 * Solves AᵀX + XA − (XB + N)R⁻¹(BᵀX + Nᵀ) + Q = 0 from the stable invariant
 * subspace of the Hamiltonian
 *
 *     H = ⎡  A   −G  ⎤,   G = B R⁻¹ Bᵀ   (cross-term N folded into A, Q first)
 *         ⎣ −Q   −Aᵀ ⎦
 *
 * H is symplectically balanced, reduced to real Schur form Zᵀ H Z = T
 * (Hessenberg + Francis double-shift QR), and reordered so the NX stable
 * eigenvalues (Re λ < 0) lead. The leading Schur vectors [U₁₁; U₂₁] span the
 * stabilizing subspace and X = U₂₁ U₁₁⁻¹, mapped back from the balanced scaling.
 *
 * X is then polished by Newton steps (riccati_newton_polish()) until its relative
 * residual reaches the n·ε rounding floor: the Schur solution of an ill-conditioned
 * problem (cond U₁₁ large) is accurate only to κ·ε and needs it.
 *
 * Fails with not_converged unless the reorder isolates exactly NX stable eigenvalues,
 * U₁₁ᵀ U₂₁ passes Laub's symmetry test, U₁₁ is nonsingular, and the relative residual is at
 * most 32·n·ε times its rounding floor (riccati_residual_certified()), and with
 * not_stabilizable unless the closed loop A − BK is Hurwitz with no pole on the imaginary
 * axis (closed_loop_certified()). solve_care() checks the weights and classifies a failure
 * by the problem's structure (riccati_failure()).
 *
 * @see "A Schur method for solving algebraic Riccati equations" (Laub, 1979), IEEE Trans. Autom. Control 24(6),
 *      https://doi.org/10.1109/TAC.1979.1102178
 * @see "Symplectic Balancing of Hamiltonian Matrices" (Benner, 2001), SIAM J. Sci. Comput. 22(5),
 *      https://doi.org/10.1137/S1064827500367993
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.6 (the ordered Schur form)
 */
template<size_t NX, size_t NU, typename T = double>
constexpr RiccatiSolution<NX, T> care_schur(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{}
) {
    //! G = B R⁻¹ Bᵀ and cross-term reduction A_eff = A − B R⁻¹ Nᵀ,
    //! Q_eff = Q − N R⁻¹ Nᵀ — solved against R rather than forming R⁻¹.
    using design::DesignStatus;
    RiccatiSolution<NX, T> out{};
    const auto             R_lu = mat::lu(R); // once, for both
    if (!R_lu) {
        out.status = DesignStatus::bad_weights; // R singular
        return out;
    }
    const auto Rinv_Bt_opt = mat::detail::lu_solved(*R_lu, B.transpose());
    const auto Rinv_Nt_opt = mat::detail::lu_solved(*R_lu, N.transpose());
    if (!Rinv_Bt_opt || !Rinv_Nt_opt) {
        out.status = DesignStatus::bad_weights; // R singular
        return out;
    }
    //! G and Q_eff are symmetric only to roundoff as products; made exactly symmetric, H is
    //! Hamiltonian to the last bit and Laub's symmetry test reads only the solve's error.
    const Matrix<NX, NX, T> G = mat::detail::symmetric_product(B, Rinv_Bt_opt.value());
    const Matrix<NX, NX, T> Q_fold = Q - N * Rinv_Nt_opt.value();
    const Matrix<NX, NX, T> A_eff = A - B * Rinv_Nt_opt.value();
    const Matrix<NX, NX, T> Q_eff = (Q_fold + Q_fold.t()) * T{0.5};

    //! Assemble the 2NX×2NX Hamiltonian H = [[A_eff, −G], [−Q_eff, −A_effᵀ]]
    //! and balance it before the Schur reduction.
    constexpr size_t     M = 2 * NX;
    Matrix<M, M, T>      H = Matrix<M, M, T>::zeros();
    damp::array<int, NX> scale{};
    mat::block<NX, NX>(H, 0, 0) = A_eff;
    mat::block<NX, NX>(H, 0, NX) = G * T{-1};
    mat::block<NX, NX>(H, NX, 0) = Q_eff * T{-1};
    mat::block<NX, NX>(H, NX, NX) = A_eff.transpose() * T{-1};
    balance_hamiltonian(H, scale);

    //! Real Schur form Zᵀ H Z = T, accumulating Schur vectors in Z, at a safe scale (schur_reduce).
    Matrix<M, M, T>   T_schur = H;
    Matrix<M, M, T>   Z;
    damp::array<T, M> wr{};
    damp::array<T, M> wi{};
    if (!mat::detail::schur_reduce(T_schur, Z, wr, wi)) {
        return out; // not_converged
    }

    //! Reorder the NX stable eigenvalues (Re λ < 0) into the leading block. A
    //! short count, or a leading block whose real part is positive, means the
    //! stable spectrum was not separated.
    if (reorder_schur(T_schur, Z, [](const damp::complex<T>& lambda) { return lambda.real() < T{0}; }) != NX || !schur_prefix_stable(T_schur, NX)) {
        return out; // not_converged
    }

    const Matrix<NX, NX, T> U11 = mat::block<NX, NX>(Z, 0, 0);
    const Matrix<NX, NX, T> U21 = mat::block<NX, NX>(Z, NX, 0);
    if (!care_basis_symmetric(U11, U21)) {
        return out; // not_converged
    }
    //! A singular U₁₁ means the stable subspace is not a graph over x (an unstabilizable
    //! (A, B), which solve_care classifies).
    const auto Xb = care_basis_solve(U11, U21);
    if (!Xb) {
        return out; // not_converged
    }

    //! Undo the symplectic scaling, polish to the rounding floor, then certify: the residual
    //! (on the original data, in the factored form) and the closed loop A − BK.
    const auto sol = riccati_newton_polish<TimeDomain::continuous>(A, B, Q, R, N, care_unscale(Xb.value(), scale));
    if (!riccati_residual_certified(sol.r)) {
        return out; // not_converged
    }
    const auto poles = mat::eigenvalues(sol.r.Acl);
    if (!closed_loop_certified<TimeDomain::continuous>(A, B, Q, R, N, sol.r.Acl, poles)) {
        out.status = DesignStatus::not_stabilizable;
        return out;
    }
    out.X = sol.X;
    out.e = poles.values;
    out.status = DesignStatus::ok;
    return out;
}

/** @brief The largest |mᵢᵢ|: the scale of a symmetric PSD matrix. */
template<size_t N, typename T>
[[nodiscard]] constexpr T diag_max(const Matrix<N, N, T>& M) {
    T out = T{0};
    for (size_t i = 0; i < N; ++i) {
        out = damp::max(out, damp::abs(M(i, i)));
    }
    return out;
}

/**
 * @brief Positive semidefinite test: Cholesky of M + δI with δ = N·256·eps·scale, the scale of the
 *        data M was formed from.
 *
 * The shift is relative to the data's scale, so a uniformly tiny M is judged the same as a
 * unit one; the floor at the smallest normal keeps M = 0 PSD. A matrix formed by cancellation
 * (a Schur complement) passes the scale of its terms: its own diagonal is then roundoff.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool is_psd(const Matrix<N, N, T>& M, T scale) {
    //! Above cholesky's pivot floor (16·(i+1)·eps of the pivot's terms, i < N), so a shifted zero pivot clears it.
    const T shift = (static_cast<T>(N) * T{256} * eps<T>() * scale) + damp::numeric_limits<T>::min();
    return mat::cholesky(M + Matrix<N, N, T>::identity() * shift).has_value();
}

/** @brief Positive semidefinite test with the shift scaled to M's own diagonal, max|mᵢᵢ|. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool is_psd(const Matrix<N, N, T>& M) {
    return is_psd(M, diag_max(M));
}

/** @brief [[Q, N], [Nᵀ, R]] is positive semidefinite, tested with its rows and columns scaled to a unit diagonal. */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool joint_weight_psd(const Matrix<NX, NX, T>& Q, const Matrix<NU, NU, T>& R, const Matrix<NX, NU, T>& N) {
    damp::array<T, NX> q{};
    damp::array<T, NU> r{};
    for (size_t i = 0; i < NX; ++i) {
        q[i] = damp::sqrt(damp::max(Q(i, i), T{0}));
    }
    for (size_t i = 0; i < NU; ++i) {
        r[i] = damp::sqrt(damp::max(R(i, i), T{0}));
    }
    //! m/(a·b), in two divisions so a·b does not underflow; a zero diagonal leaves the entry as it is.
    const auto over = [](T m, T a, T b) { return (m / ((a > T{0}) ? a : T{1})) / ((b > T{0}) ? b : T{1}); };

    Matrix<NX + NU, NX + NU, T> joint{};
    bool                        zero_rows = true;
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            joint(i, j) = over(Q(i, j), q[i], q[j]);
        }
        for (size_t j = 0; j < NU; ++j) {
            joint(i, NX + j) = over(N(i, j), q[i], r[j]);
            joint(NX + j, i) = joint(i, NX + j);
            zero_rows = zero_rows && (N(i, j) == T{0} || (q[i] > T{0} && r[j] > T{0}));
        }
    }
    for (size_t i = 0; i < NU; ++i) {
        for (size_t j = 0; j < NU; ++j) {
            joint(NX + i, NX + j) = over(R(i, j), r[i], r[j]);
        }
    }
    return zero_rows && is_psd(joint, T{1});
}

/**
 * @brief The weights of a Riccati equation are consistent: Q and R symmetric, Q PSD, and the
 *        joint weight [[Q, N], [Nᵀ, R]] PSD.
 *
 * With R positive definite the joint weight is PSD iff its Schur complement Q − N R⁻¹ Nᵀ is. A
 * singular R (only when @p singular_r) is tested through the joint weight itself, scaled to a unit
 * diagonal so the verdict does not depend on the units of the states or the inputs. A state or an
 * input of zero weight must then have a zero row.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool riccati_weights_valid(
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N,
    bool                     singular_r
) {
    if (!mat::is_symmetric_or_hermitian(R) || !mat::is_symmetric_or_hermitian(Q) || !is_psd(Q)) {
        return false;
    }
    if (!mat::cholesky(R).has_value()) {
        return singular_r && is_psd(R) && joint_weight_psd(Q, R, N);
    }
    const auto Rinv_Nt = mat::cholesky_solve(R, N.transpose());
    if (!Rinv_Nt.has_value()) {
        return false;
    }
    //! The complement cancels to roundoff for a cost on z = Cx + Du (Q = CᵀC, N = CᵀD, R = DᵀD),
    //! so its shift scales with its terms, not with its own diagonal.
    const Matrix<NX, NX, T> NRN = N * Rinv_Nt.value();
    const Matrix<NX, NX, T> S = Q - NRN;
    return is_psd(Matrix<NX, NX, T>((S + S.t()) * T{0.5}), damp::max(diag_max(Q), diag_max(NRN)));
}

/**
 * @brief Why a Riccati solve with valid weights failed, from the problem's structure.
 *
 * A stabilizing solution exists iff (A, B) is stabilizable and no mode on the stability
 * boundary is unseen by the cost, i.e. (A − B R⁻¹ Nᵀ, Q − N R⁻¹ Nᵀ) has no unobservable
 * eigenvalue on it (R⁺ for a singular R). So: not_stabilizable when (A, B) is not stabilizable, bad_weights when such
 * a mode is unseen (Q is what to change), else `otherwise`: a solver that did not converge, or a
 * certificate that failed.
 *
 * @see "Optimal Control" (Anderson & Moore, 1990), §3.3 and §4.3
 */
template<TimeDomain D, size_t NX, size_t NU, typename T>
constexpr design::DesignStatus riccati_failure(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N,
    design::DesignStatus     otherwise
) {
    if (stability::detail::uncontrollable_mode<D>(A, B, stability::detail::Modes::unstable)) {
        return design::DesignStatus::not_stabilizable;
    }
    const auto cost = cost_pair(A, B, Q, R, N);
    if (stability::detail::uncontrollable_mode<D>(Matrix<NX, NX, T>(cost.A.transpose()), cost.Q, stability::detail::Modes::on_boundary)) {
        return design::DesignStatus::bad_weights; // a boundary mode the cost does not see
    }
    return otherwise;
}

/**
 * @brief The stabilizing solution of the DARE with the state unweighted (Q = 0, N folded into A), where Hewer's iteration can start.
 *
 * Its gain stabilizes the same (A, B), so riccati_newton_polish() goes from it to the solution for
 * any Q. It serves a control so dear that X, about R/‖B‖², dwarfs Q: the basis QZ solves for then
 * has entries of both sizes, and float loses the small ones. With Q = 0 the solution scales with R,
 * so it is solved with R near ‖B‖² and scaled back, by powers of two.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> dare_unweighted_state(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N
) {
    const int         k = mat::detail::binary_exponent(diag_max(R)) - (2 * mat::detail::binary_exponent(B.norm()));
    Matrix<NU, NU, T> R_unit = R;
    mat::detail::scale_entries(R_unit, -k);
    auto X = dare_qz(cost_pair(A, B, Q, R, N).A, B, Matrix<NX, NX, T>{}, R_unit, Matrix<NX, NU, T>{});
    if (X) {
        mat::detail::scale_entries(*X, k);
    }
    return X;
}

/**
 * @brief Write 0 for the entries of a Riccati solution @p X between states that nothing couples
 *
 * States and inputs are the nodes of a graph, with an edge where A, B, Q, R, or N has a nonzero. Between
 * two connected components the equation splits, so X is exactly 0 there. A solver that works by rotations
 * of all the states (QZ, the Hamiltonian's Schur form) leaves rounding in its place, which a gain would
 * carry to its Law as products. No tolerance: the zeros are the problem's.
 */
template<size_t NX, size_t NU, typename T>
constexpr void clear_uncoupled(
    Matrix<NX, NX, T>&       X,
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N
) {
    damp::array<size_t, NX + NU> component{}; // the lowest node each one reaches, the inputs after the states
    for (size_t i = 0; i < NX + NU; ++i) {
        component[i] = i;
    }
    const auto coupled = [&](size_t i, size_t j) { // i < j
        if (j < NX) {
            return A(i, j) != T{0} || A(j, i) != T{0} || Q(i, j) != T{0};
        }
        return (i < NX) ? (B(i, j - NX) != T{0} || N(i, j - NX) != T{0}) : (R(i - NX, j - NX) != T{0});
    };
    for (bool changed = true; changed;) { // a label only falls: at most NX + NU passes
        changed = false;
        for (size_t i = 0; i < NX + NU; ++i) {
            for (size_t j = i + 1; j < NX + NU; ++j) {
                if (component[i] != component[j] && coupled(i, j)) {
                    component[i] = component[j] = damp::min(component[i], component[j]);
                    changed = true;
                }
            }
        }
    }
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            if (component[i] != component[j]) {
                X(i, j) = T{0};
            }
        }
    }
}

/**
 * @brief dare() with the reason it failed: bad_weights, not_stabilizable, or not_converged.
 *
 * Inconsistent weights (riccati_weights_valid(); R must be positive definite for SDA) are
 * bad_weights. A solve that fails is classified once, on the
 * failure path, by riccati_failure(): an (A, B) that is not stabilizable is not_stabilizable,
 * a boundary mode the cost does not see and a failure with a singular R are bad_weights, and
 * otherwise a solver that stopped without a certified residual is not_converged and a closed loop
 * that fails its certificate not_stabilizable.
 *
 * With a singular R a stabilizable pair has a solution unless the weights leave none: an input
 * neither R nor the plant feels (has_free_input()), or a motion on the unit circle the cost misses
 * (cost_misses_motion_at()). Which step of the solve breaks on one is up to rounding, so every such
 * failure is bad_weights, in float and in double.
 *
 * There are two solvers because each does what the other does not. SDA needs R > 0 and reduces no
 * pencil: on six states and two inputs it took under half the constant evaluation QZ did, and the
 * compiler's budget is what limits a constexpr design, so it goes first. QZ never divides by R, so
 * it takes a singular or very small one, and an unstable A with Q = 0, where SDA stops at X = 0.
 * Neither holds an X far above Q in float, an unstable plant's under a large R, which Hewer's
 * iteration reaches from dare_unweighted_state().
 */
template<size_t NX, size_t NU, typename T>
constexpr RiccatiSolution<NX, T> solve_dare(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N,
    DAREMethod               method
) {
    using design::DesignStatus;
    RiccatiSolution<NX, T> out{};
    out.status = DesignStatus::bad_weights;
    if (!riccati_weights_valid(Q, R, N, method != DAREMethod::SDA)) {
        return out;
    }
    const bool r_is_pd = mat::cholesky(R).has_value();

    //! Polish to the rounding floor (SDA stops on the size of its step, which says nothing about
    //! the residual), then certify the residual and the closed loop: a fixed point whose A − BK is
    //! not Schur stable is not the stabilizing solution. Finiteness is tested on the bits: under
    //! -ffast-math a NaN iterate can pass every comparison downstream.
    const auto certify = [&](const damp::optional<Matrix<NX, NX, T>>& X) {
        if (!X.has_value() || !mat::all_of(*X, [](T v) { return damp::isfinite(v); })) {
            return DesignStatus::not_converged;
        }
        const auto sol = riccati_newton_polish<TimeDomain::discrete>(A, B, Q, R, N, *X);
        if (!riccati_residual_certified(sol.r)) {
            return DesignStatus::not_converged;
        }
        const auto poles = mat::eigenvalues(sol.r.Acl);
        if (!closed_loop_certified<TimeDomain::discrete>(A, B, Q, R, N, sol.r.Acl, poles)) {
            return DesignStatus::not_stabilizable;
        }
        out.X = sol.X;
        clear_uncoupled(out.X, A, B, Q, R, N); // SDA's products keep these zeros, QZ's rotations do not
        out.e = poles.values;
        return DesignStatus::ok;
    };
    const bool use_sda = method == DAREMethod::SDA || (method == DAREMethod::Auto && r_is_pd);
    if (r_is_pd || !has_free_input(B, R)) {
        out.status = certify(use_sda ? dare_sda(A, B, Q, R, N) : dare_qz(A, B, Q, R, N));
    }
    //! SDA works with G = B R⁻¹ Bᵀ, and I + GₖHₖ has condition about ‖G‖‖X‖: a tiny R (cheap
    //! control) costs it that many digits, all of them in float (R = 10⁻⁸ against
    //! 1/ε_float ≈ 10⁷). With Q = 0 and an unstable A it stays at the fixed point X = 0. QZ has
    //! neither trouble, so Auto asks it whenever SDA's answer does not certify on a stabilizable
    //! pair (an unstabilizable one has no answer).
    if (out.status != DesignStatus::ok && use_sda && method == DAREMethod::Auto && !stability::detail::uncontrollable_mode<TimeDomain::discrete>(A, B, stability::detail::Modes::unstable)) {
        out.status = certify(dare_qz(A, B, Q, R, N));
        if (out.status != DesignStatus::ok && certify(dare_unweighted_state(A, B, Q, R, N)) == DesignStatus::ok) {
            out.status = DesignStatus::ok;
        }
    }
    if (out.status != DesignStatus::ok) {
        out.status = riccati_failure<TimeDomain::discrete>(A, B, Q, R, N, r_is_pd ? out.status : DesignStatus::bad_weights);
    }
    return out;
}

/**
 * @brief care() with the reason it failed.
 *
 * Q or R not symmetric, Q not PSD, R not positive definite, or the joint weight
 * [[Q, N], [Nᵀ, R]] not PSD is bad_weights (riccati_weights_valid(): the weights are what to
 * change). A failed Schur solve is classified as the DARE's is (riccati_failure()), so the
 * same defect gets the same status in either domain.
 */
template<size_t NX, size_t NU, typename T>
constexpr RiccatiSolution<NX, T> solve_care(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N
) {
    if (!riccati_weights_valid(Q, R, N, false)) {
        RiccatiSolution<NX, T> out{};
        out.status = design::DesignStatus::bad_weights;
        return out;
    }
    auto sol = care_schur(A, B, Q, R, N);
    if (sol.status != design::DesignStatus::ok) {
        sol.status = riccati_failure<TimeDomain::continuous>(A, B, Q, R, N, sol.status);
    } else {
        clear_uncoupled(sol.X, A, B, Q, R, N);
    }
    return sol;
}

} // namespace detail

namespace design {

// the bare gain, which riccati.hpp defines
template<size_t NX, size_t NU, typename T>
struct [[nodiscard]] LQRResult;

/**
 * @brief The Riccati solvers and their checks under the designs' own detail: the LQ, Kalman, and
 *        MPC designs call them as dare() and care() do. The Van Loan integral below is the designs' alone.
 */
namespace detail {

using ::damp::detail::exp_series;
using ::damp::detail::is_psd;
using ::damp::detail::riccati_failure;
using ::damp::detail::series_settled;
using ::damp::detail::series_terms;
using ::damp::detail::solve_care;
using ::damp::detail::solve_dare;

/** @brief Whether every |mᵢⱼ| of @p m is at most @p most. */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr bool entries_within(const Matrix<N, M, T>& m, T most) {
    return mat::all_of(m, [most](T v) { return damp::abs(v) <= most; });
}

/**
 * @brief The least standard deviation of each state that is more than rounding in A_cl P A_clᵀ + W Wᵀ: 4·N·ε times the
 *        terms that A_cl sums into it, and the @p terms that cancel in W
 *
 * All that a state no noise moves has for one, such as a late reading of a combination that stays put.
 */
template<size_t N, typename T>
constexpr ColVec<N, T> least_deviations(const Matrix<N, N, T>& Acl, const Matrix<N, N, T>& P, const ColVec<N, T>& terms) {
    constexpr T  kRounding = static_cast<T>(4 * N) * eps<T>();
    ColVec<N, T> out = terms * kRounding;
    for (size_t j = 0; j < N; ++j) {
        const T deviation = kRounding * damp::sqrt(damp::max(P(j, j), T{0}));
        for (size_t i = 0; i < N; ++i) {
            out[i] += damp::abs(Acl(i, j)) * deviation;
        }
    }
    return out;
}

/**
 * @brief The largest change of an entry from the covariance @p before to @p after, in the standard deviations of its two
 *        states: of those with more than their @p least, as the others are 0 to rounding, which changes by all of itself
 */
template<size_t N, typename T>
[[nodiscard]] constexpr T covariance_move(const Matrix<N, N, T>& before, const Matrix<N, N, T>& after, const ColVec<N, T>& least) {
    const auto moves = [&](size_t i) { return after(i, i) > least[i] * least[i]; };
    T          square{0};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j <= i && moves(i); ++j) {
            const T step = after(i, j) - before(i, j);
            square = moves(j) ? damp::max(square, step * step / (after(i, i) * after(j, j))) : square;
        }
    }
    return damp::sqrt(square);
}

/**
 * @brief The sum P = Σ Fʲ W Wᵀ (Fᵀ)ʲ over j ≥ 0, on factors: a covariance whatever was rounded, singular ones included
 *
 * Smith's doubling: with S Sᵀ the first 2ᵏ terms, [S, F^(2ᵏ) S] holds twice as many. Each sum is triangularized
 * (triangularize()) and never formed, which is where a variance much smaller than another loses its digits. The last
 * one adds less than ε to every variance.
 *
 * @return Empty for an F that is not stable to rounding
 * @see "Matrix Equation XA + BX = C" (Smith, 1968), SIAM Journal on Applied Mathematics 16(1)
 */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> summed_covariance(Matrix<N, N, T> F, Matrix<N, M, T> W) {
    const auto row_square = [](const Matrix<N, N, T>& m, size_t i) {
        T sum{0};
        for (size_t j = 0; j < N; ++j) {
            sum += m(i, j) * m(i, j);
        }
        return sum;
    };
    Matrix<N, N, T> S{};
    triangularize<FactorShape::dense>(S, W);

    // A product of two entries of at most kLargest, summed, is finite. The doublings go past the slowest pole that a
    // Riccati solver certifies, n·ε inside the unit circle.
    constexpr T   kLargest = damp::sqrt(damp::numeric_limits<T>::max()) / static_cast<T>(4 * N);
    constexpr int kDoublings = 64;
    for (int k = 0; k < kDoublings && entries_within(F, kLargest) && entries_within(S, kLargest); ++k) {
        Matrix<N, N, T> sum = S; // F S, the terms from 2ᵏ on, then the factor of both
        times_factor_in_place(F, sum);
        if (!entries_within(sum, kLargest)) {
            break;
        }
        bool settled = true;
        for (size_t i = 0; i < N; ++i) {
            settled = settled && (row_square(sum, i) <= eps<T>() * row_square(S, i));
        }
        triangularize<FactorShape::lower>(sum, S);
        S = sum;
        if (settled) {
            return covariance_of_factor(S);
        }
        F = Matrix<N, N, T>(F * F);
    }
    return damp::nullopt;
}

/**
 * @brief The factor of I + E, with E = Σ Φʲ E₀ (Φᵀ)ʲ over j ≥ 0 by Smith's doubling: what is left of a covariance
 *        equation in the coordinates of a P near its solution (settled_covariance())
 * @return Empty for a Φ that is not stable to rounding, or an E past −I
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> correction_factor(Matrix<N, N, T> Phi, Matrix<N, N, T> E) {
    constexpr T   kLargest = damp::sqrt(damp::sqrt(damp::numeric_limits<T>::max())) / static_cast<T>(2 * N); // four factors, summed, are finite
    constexpr int kDoublings = 64;
    for (int k = 0; k < kDoublings && entries_within(Phi, kLargest) && entries_within(E, kLargest); ++k) {
        const Matrix<N, N, T> later = Phi * E * Phi.t(); // the terms from 2ᵏ on
        E += (later + later.t()) * T{0.5};
        if (entries_within(later, eps<T>())) {
            Matrix<N, N, T> S{};
            if (!semidefinite_factor(Matrix<N, N, T>(E + Matrix<N, N, T>::identity()), S)) {
                return damp::nullopt;
            }
            return S;
        }
        Phi = Matrix<N, N, T>(Phi * Phi);
    }
    return damp::nullopt;
}

/**
 * @brief Moves @p P, near the solution of P = F P Fᵀ + W Wᵀ, to that solution, each variance to its own digits: the
 *        covariance that a filter with the closed loop F and the noise W settles at
 *
 * In the coordinates of a factor S₀ of P, P itself is the identity, and the solution I + E (correction_factor()) with
 * @f[
 *   E = \sum_{j \ge 0} \Phi^j E_0 (\Phi^j)^\top, \qquad \Phi = S_0^{-1} F S_0, \qquad E_0 = \Phi \Phi^\top + S_0^{-1} W W^\top S_0^{-\top} - I .
 * @f]
 * A variance much smaller than another is an entry of size 1 there. The powers of Φ do not grow, as those of an F far
 * from normal do in the plant's own coordinates (a filter whose reading barely sees an unstable mode), since
 * I − Φ Φᵀ = S₀⁻¹ W Wᵀ S₀⁻ᵀ is positive semidefinite. Their rounding multiplies E alone, which is small.
 *
 * An E₀ at rounding leaves P as it is, which most designs in double do: that costs no sum. A zero pivot of S₀ is
 * no coordinate, and the solution is then summed as it is (summed_covariance()).
 *
 * @param P The solution's approximation, such as a Riccati solver's
 * @param F The closed loop
 * @param W A factor of the noise
 * @param terms The size of the terms that cancel in each row of W: 0 where none do
 * @return How far P moved (covariance_move()). Empty, with P as it was, for an F that is not stable to rounding.
 */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr damp::optional<T> settle_covariance(Matrix<N, N, T>& P, const Matrix<N, N, T>& F, const Matrix<N, M, T>& W, const ColVec<N, T>& terms = {}) {
    const ColVec<N, T>              least = least_deviations(F, P, terms);
    damp::optional<Matrix<N, N, T>> next{};
    if (Matrix<N, N, T> S0{}; factor_covariance(P, S0)) {
        bool            full = true;
        Matrix<N, N, T> basis = S0;
        for (size_t i = 0; i < N; ++i) {
            if (!(S0(i, i) > T{0})) {
                const T size = damp::max(damp::sqrt(damp::max(P(i, i), T{0})), least[i]);
                basis(i, i) = (size > T{0}) ? size : T{1};
                full = false;
            }
        }
        const auto start = mat::solve(basis.lower_triangle(), S0);
        const auto flow = mat::solve(basis.lower_triangle(), Matrix<N, N, T>(F * S0));
        const auto noise = mat::solve(basis.lower_triangle(), W);
        if (!start || !flow || !noise) {
            return damp::nullopt;
        }
        const Matrix<N, N, T> E = (*flow * flow->t()) + (*noise * noise->t()) - (*start * start->t());
        if (entries_within(E, static_cast<T>(4 * N) * eps<T>())) {
            return T{0};
        }
        if (full) {
            if (auto S = correction_factor(*flow, E)) {
                times_factor_in_place(S0, *S);
                next = covariance_of_factor(*S);
            }
        }
    }
    if (!next) {
        next = summed_covariance(F, W);
    }
    if (!next || !factorable_covariance(*next)) {
        return damp::nullopt;
    }
    const T moved = covariance_move(P, *next, least);
    P = *next;
    return moved;
}

/**
 * @brief Refines a Riccati solution and its gain by Hewer's iteration until it settles: @p step puts the solution right
 *        for its gain (settle_covariance()), takes the gain of that, and returns how far the solution moved
 *
 * A Riccati solver's X is right relative to its largest entry. That can be every digit of an entry much smaller, or of a
 * combination of states, and a gain that rests on it is then far off as well. From close by, the error left after a
 * step is about the square of its move, so a move within √ε is the last, and from far off a step halves the error.
 * Rounding can keep the solution moving by a little more, which ends it too. One step is enough for nearly every design.
 *
 * @return ok, or not_converged where a step fails or the solution does not settle
 * @see "An iterative technique for the computation of the steady state gains for the discrete
 *      optimal regulator" (Hewer, 1971)
 */
template<typename T, typename Step>
constexpr DesignStatus settle_riccati(const Step& step) {
    constexpr int kSteps = 16;
    constexpr T   kRounding = static_cast<T>(0.1); // what rounding may keep moving, of a standard deviation
    T             last = damp::numeric_limits<T>::max();
    for (int k = 0; k < kSteps; ++k) {
        const damp::optional<T> moved = step();
        if (!moved) {
            return DesignStatus::not_converged;
        }
        if (*moved * *moved <= eps<T>() || *moved >= last) {
            return (*moved <= kRounding) ? DesignStatus::ok : DesignStatus::not_converged;
        }
        last = *moved;
    }
    return DesignStatus::not_converged;
}

/** @brief A linear system's motion over one period and the integral of a weight along it (van_loan). */
template<size_t N, typename T>
struct VanLoan {
    Matrix<N, N, T> Phi{}; ///< e^{F·Ts}
    Matrix<N, N, T> W{};   ///< ∫₀^Ts e^{Fᵀτ} S e^{Fτ} dτ, symmetric to the last bit
};

/** @brief The ‖F‖·Ts past which a float's integral over Ts is taken in double, as its doublings lose about ‖F‖·Ts·ε (van_loan). */
inline constexpr float kFloatIntegralReach = 32.0F;

/** @brief @p M rounded to float, or empty where an entry is past float's range. */
template<size_t R, size_t C>
[[nodiscard]] constexpr damp::optional<Matrix<R, C, float>> rounded_to_float(const Matrix<R, C, double>& M) {
    if (!mat::all_of(M, [](double v) { return damp::abs(v) <= static_cast<double>(damp::numeric_limits<float>::max()); })) {
        return damp::nullopt;
    }
    return damp::as<float>(M);
}

/**
 * @brief e^{F·Ts} and ∫₀^Ts e^{Fᵀτ} S e^{Fτ} dτ (Van Loan), by the series of the pair (e^{Fh} − I, W(h)), then doubled
 *
 * The integral of a cost (F = Ā, S = Q̄) or of process noise (F = Aᵀ, S = G Q_c Gᵀ) over one
 * period. A single exponential of @f$ [-F^\top\; S;\, 0\; F]\,T_s @f$ gives
 * @f$ W = M_{22}^\top M_{12} @f$, but a fast stable mode makes @f$ e^{-F^\top T_s} @f$ grow
 * like @f$ e^{|\lambda| T_s} @f$, so @f$ M_{12} @f$ is that large and the product carries an
 * absolute error of @f$ \varepsilon\, e^{|\lambda| T_s} \|S\| @f$ (from |λ|·Ts ≈ 35 in
 * double, 15 in float). The pair is taken instead at @f$ h = T_s/2^s @f$ with
 * @f$ \|F\|_F h \le 1/2 @f$, where nothing cancels, and doubled s times:
 * @f$ W(2h) = W(h) + e^{F^\top h} W(h) e^{F h} @f$, @f$ e^{2Fh} = (e^{Fh})^2 @f$.
 *
 * The doubling runs on @f$ Y = e^{Fh} - I @f$,
 * @f[
 *   W \leftarrow 2W + Y^\top W + W Y + Y^\top W Y, \quad Y \leftarrow 2Y + Y^2,
 * @f]
 * because a fast mode makes h so short that a slow mode's entry of @f$ e^{Fh} @f$ is 1 to within a
 * few ε: squared, the rounding of that entry doubles every time, to @f$ 2^s \varepsilon @f$, while Y
 * holds the slow mode to its own relative precision.
 *
 * At h both come from their Taylor series, on N × N matrices rather than the block's 2N × 2N. The
 * integrand is @f$ e^{\mathcal{L}\tau} S @f$ with @f$ \mathcal{L}(X) = F^\top X + X F @f$, so
 * @f[
 *   W(h) = \sum_{k \ge 0} T_k, \quad T_0 = S h, \quad
 *   T_k = \frac{h}{k + 1} \left( F^\top T_{k-1} + T_{k-1} F \right),
 * @f]
 * and one product gives both halves of a term, the second the first's transpose. The sum ends at the
 * first term too small to change an entry (series_settled()): at once for F = 0, and
 * with every term there is for a nilpotent F, a chain of integrators. A later term has nothing to
 * add then, short of a cancellation inside the sum: an entry's next term is made of the entries'
 * last ones. Where an entry does cancel, the sum runs to series_terms(), by which it has converged
 * for every F and S, so no input leaves it unconverged.
 *
 * In float, a period with @f$ \|F\|_F T_s > 32 @f$ runs in double, and only the result is rounded.
 * Where a slow mode and a fast one share the states, each entry of Fh and of Y holds both, rounded to
 * ε of the fast one. The doublings settle the fast mode and double the slow one, and that rounding with
 * it, to about @f$ \varepsilon \|F\| T_s @f$ of the slow mode's rate. In float that is 1 % at
 * @f$ \|F\| T_s = 10^5 @f$, and it leaves a W that is nearly singular indefinite well before. Holding
 * W on a factor through the doublings keeps it semidefinite, and nearly as far off. A design in float made on a
 * device links the double arithmetic for it, about 10 KB of flash for four states on a Cortex-M4F.
 *
 * Limits. The error is a few ε of ‖W‖, with a fast stable mode beside slow ones too, and in
 * double up to about @f$ \varepsilon \|F\| T_s @f$ where the states mix them. A
 * strongly non-normal F (couplings far above its eigenvalues, as with states in very different units)
 * has an ill-conditioned exponential and loses digits with it.
 *
 * @param F  The motion's matrix, ż = F z
 * @param S  The weight; only its symmetric part counts
 * @param Ts The period [s]
 * @return e^{F·Ts} and W, or damp::nullopt on a non-finite entry or result (an unstable mode that
 *         overflows over the period)
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), §3
 * @see "Series Representations for the Weighting Matrices in the Sampled-Data Optimal Linear Regulator
 *      Problem" (Armstrong, 1978), IEEE TAC 23(3) (the Taylor series of W and its doubling)
 * @see "Nineteen Dubious Ways to Compute the Exponential of a Matrix, Twenty-Five Years Later"
 *      (Moler & Van Loan, 2003), §3 (the series and its truncation, scaling and squaring)
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<VanLoan<N, T>> van_loan(const Matrix<N, N, T>& F, const Matrix<N, N, T>& S, T Ts) {
    T a = F.norm() * damp::abs(Ts);
    if (!damp::isfinite(a)) {
        return damp::nullopt;
    }
    if constexpr (damp::is_same_v<T, float>) {
        if (a > kFloatIntegralReach) {
            const auto wide = van_loan(damp::as<double>(F), damp::as<double>(S), static_cast<double>(Ts));
            if (!wide) {
                return damp::nullopt;
            }
            const auto Phi = rounded_to_float(wide->Phi);
            const auto W = rounded_to_float(wide->W);
            return (Phi && W) ? damp::optional<VanLoan<N, T>>(VanLoan<N, T>{.Phi = *Phi, .W = *W}) : damp::nullopt;
        }
    }
    //! a is finite, so it reaches ½ within max_exponent + 1 halvings.
    constexpr int max_halvings = damp::numeric_limits<T>::max_exponent + 1;
    int           s = 0;
    T             h = Ts;
    while (a > T{0.5} && s < max_halvings) {
        a *= T{0.5};
        h *= T{0.5};
        ++s;
    }
    // Rescale an extreme S by an exact power of two so its series terms neither flush to zero
    // under FTZ/DAZ nor overflow during squaring; normal S pays only the max-entry scan.
    T smax = T{0};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            const T v = damp::abs(S(i, j));
            if (!damp::isfinite(v)) {
                return damp::nullopt;
            }
            if (v > smax) {
                smax = v;
            }
        }
    }
    constexpr T kScaleLo = damp::numeric_limits<T>::min() / (eps<T>() * eps<T>());
    constexpr T kScaleHi = damp::numeric_limits<T>::max() * eps<T>();
    const int   s_exp = (smax > T{0} && (smax < kScaleLo || smax > kScaleHi)) ? mat::detail::binary_exponent(smax) : 0;
    const auto  scaled_S = [&](size_t i, size_t j) { return (s_exp != 0) ? mat::detail::scale_by_pow2(S(i, j), -s_exp) : S(i, j); };

    const Matrix<N, N, T> Fh = F * h;
    const Matrix<N, N, T> Fht = Fh.t();
    Matrix<N, N, T>       Y = exp_series(Fh); // e^{Fh} − I
    Matrix<N, N, T>       W{};
    const T               half_h = h * T{0.5};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            W(i, j) = (scaled_S(i, j) + scaled_S(j, i)) * half_h;
        }
    }
    Matrix<N, N, T> dW = W;
    constexpr int   kTerms = series_terms<T>(N);
    for (int k = 1; k <= kTerms; ++k) {
        const Matrix<N, N, T> FtW = Fht * dW;
        dW = (FtW + FtW.t()) * (T{1} / static_cast<T>(k + 1));
        W = W + dW;
        if (series_settled(dW, W)) {
            break;
        }
    }
    for (int k = 0; k < s; ++k) {
        const Matrix<N, N, T> YtW = Y.t() * W;
        W = (W * T{2}) + (YtW + YtW.t()) + mat::detail::symmetric_product(YtW, Y);
        Y = (Y * T{2}) + (Y * Y);
    }
    if (s_exp != 0) {
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = 0; j < N; ++j) {
                W(i, j) = mat::detail::scale_by_pow2(W(i, j), s_exp);
            }
        }
    }
    const VanLoan<N, T> out{.Phi = Matrix<N, N, T>::identity() + Y, .W = W};
    const auto          finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(out.W, finite) || !mat::all_of(out.Phi, finite)) {
        return damp::nullopt; // an unstable mode overflowed over the period
    }
    return out;
}

/** @brief ∫₀^Ts e^{Fᵀτ} S e^{Fτ} dτ alone (van_loan): a cost (F = Ā, S = Q̄) or process noise (F = Aᵀ, S = G Q_c Gᵀ) over one period. */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> van_loan_integral(const Matrix<N, N, T>& F, const Matrix<N, N, T>& S, T Ts) {
    const auto pair = van_loan(F, S, Ts);
    if (!pair) {
        return damp::nullopt;
    }
    return pair->W;
}

/**
 * @brief The weights per step of the continuous cost (@p Q, @p R, @p N) on ẋ = @p A·x + @p B·u
 *        under a zero-order hold over @p Ts, on the bare matrices of the model a design samples.
 *        Empty when @p Ts is not finite and positive, or the integral overflows or is not finite.
 *
 * The continuous cost and its sampled form are equal for an input held over each period:
 * @f[
 *   J = \int_0^\infty \big( x^\top Q x + 2 x^\top N u + u^\top R u \big)\, dt
 *     = \sum_k \big( x_k^\top Q_d x_k + 2 x_k^\top N_d u_k + u_k^\top R_d u_k \big).
 * @f]
 * The continuous weights used as they are on the sampled plant are accurate only to first order in
 * @f$ T_s @f$. Even with @f$ N = 0 @f$ the sampled cost has a cross term @f$ N_d @f$, as the state
 * moves under the held input within a period.
 *
 * The held input joins the state as constant states, @f$ \bar A = [A\;B;\,0\;0] @f$ with the
 * weight @f$ \bar Q = [Q\;N;\,N^\top\;R] @f$, and the weights per step are the blocks of
 * @f$ \int_0^{T_s} e^{\bar A^\top \tau} \bar Q e^{\bar A \tau} d\tau @f$ (van_loan_integral). MATLAB®'s
 * `lqrd` discretizes its cost in this way.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<LQRCost<NX, NU, T>> cost_per_step(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    T                        Ts,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{}
) {
    constexpr size_t NA = NX + NU; // augmented (state + held input) dimension
    if (!damp::finite_positive(Ts)) {
        return damp::nullopt; // a negative period integrates to negative weights
    }

    //! Augmented dynamics Ā = [A B; 0 0] and weight Q̄ = [Q N; Nᵀ R]
    const Matrix<NU, NX, T> Nt = N.t();
    Matrix<NA, NA, T>       Abar{};
    mat::block<NX, NX>(Abar, 0, 0) = A;
    mat::block<NX, NU>(Abar, 0, NX) = B;

    Matrix<NA, NA, T> Qbar{};
    mat::block<NX, NX>(Qbar, 0, 0) = Q;
    mat::block<NX, NU>(Qbar, 0, NX) = N;
    mat::block<NU, NX>(Qbar, NX, 0) = Nt;
    mat::block<NU, NU>(Qbar, NX, NX) = R;

    //! Q̄_d = ∫₀^Ts e^{Āᵀτ} Q̄ e^{Āτ} dτ, symmetric
    const auto W = van_loan_integral(Abar, Qbar, Ts);
    if (!W) {
        return damp::nullopt;
    }
    const Matrix<NA, NA, T>& Qbar_d = *W;

    return LQRCost<NX, NU, T>{
        mat::block<NX, NX>(Qbar_d, 0, 0),
        mat::block<NU, NU>(Qbar_d, NX, NX),
        mat::block<NX, NU>(Qbar_d, 0, NX),
    };
}

/**
 * @brief Optimal LQR state-feedback gain from a Riccati solution
 *
 * Given the DARE solution @f$ S @f$, computes the gain @f$ K @f$ for @f$ u = -Kx @f$:
 * @f[
 *   K = (R + B^\top S B)^{-1} (B^\top S A + N^\top).
 * @f]
 * @f$ R + B^\top S B @f$ is symmetric positive definite, so the system is solved
 * by Cholesky factorization rather than forming an explicit inverse — the
 * numerically stabler and cheaper route. discrete_lqr's gain.
 *
 * @see damp::dare() — produces the Riccati solution S
 * @see "Optimal Control" (Anderson & Moore, 1990), §4.3
 *
 * @param A  State transition matrix (NX × NX)
 * @param B  Input matrix (NX × NU)
 * @param S  DARE solution (NX × NX, symmetric positive semidefinite)
 * @param R  Input cost matrix (NU × NU, positive semidefinite, with R + BᵀSB positive definite)
 * @param N  Cross-term cost matrix (NX × NU, default: zero)
 * @return Optimal gain K (NU × NX) or damp::nullopt if the Cholesky solve fails
 */
template<size_t NX, size_t NU, typename T = double>
[[nodiscard]] constexpr damp::optional<Matrix<NU, NX, T>> lqr_gain(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& S,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{}
) {
    const Matrix<NU, NU, T> denom = R + B.t() * S * B;
    const Matrix<NU, NX, T> rhs = B.t() * S * A + N.t();
    return mat::cholesky_solve(denom, rhs);
}

/**
 * @brief Refines an LQ design's S and K (settle_riccati()): S as the cost of the law u = −K x, then the K of that S, and
 *        at the end the poles of a K that moved
 *
 * S = (A − B K)ᵀ S (A − B K) + W Wᵀ, with W Wᵀ the stage cost [I −Kᵀ] [Q N; Nᵀ R] [I −Kᵀ]ᵀ, factored as a whole. A cost
 * that is positive semidefinite only to the solver's rounding does not factor, and keeps the solver's S.
 */
template<size_t NX, size_t NU, typename T>
constexpr DesignStatus settle_cost(
    LQRResult<NX, NU, T>&    out,
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N
) {
    constexpr size_t  NZ = NX + NU;
    Matrix<NZ, NZ, T> cost{};
    mat::block<NX, NX>(cost, 0, 0) = Q;
    mat::block<NX, NU>(cost, 0, NX) = N;
    mat::block<NU, NX>(cost, NX, 0) = N.t();
    mat::block<NU, NU>(cost, NX, NX) = R;
    Matrix<NZ, NZ, T> factor{};
    if (!factor_covariance(cost, factor)) {
        return DesignStatus::ok;
    }
    const Matrix<NX, NZ, T> on_x = mat::block<NX, NZ>(factor, 0, 0);
    const Matrix<NU, NZ, T> on_u = mat::block<NU, NZ>(factor, NX, 0);

    ColVec<NX, T> terms{}; // on_x and Kᵀ on_u cancel for a cost on an output that u can hold at 0: S is then 0
    for (size_t i = 0; i < NX; ++i) {
        terms[i] = damp::sqrt(damp::max(Q(i, i), T{0}));
    }

    bool               moved = false; // K, and the closed loop with it
    const DesignStatus status = settle_riccati<T>([&]() -> damp::optional<T> {
        const auto move = settle_covariance(out.S, Matrix<NX, NX, T>((A - (B * out.K)).t()), Matrix<NX, NZ, T>(on_x - (out.K.t() * on_u)), terms);
        const auto K = move ? lqr_gain(A, B, out.S, R, N) : damp::nullopt;
        if (!K) {
            return damp::nullopt;
        }
        moved = moved || !(*K == out.K);
        out.K = *K;
        return move;
    });
    if (status == DesignStatus::ok && moved) {
        const auto poles = stability::closed_loop_poles(A, B, out.K);
        if (!poles) {
            return DesignStatus::not_converged;
        }
        out.e = *poles;
    }
    return status;
}

/**
 * @brief Discrete-time Linear-Quadratic Regulator design
 *
 * Computes the optimal state-feedback gain @f$ K @f$ that minimizes
 * @f[
 *   J = \sum_k \bigl( x_k^\top Q x_k + u_k^\top R u_k + 2 x_k^\top N u_k \bigr)
 * @f]
 * subject to the discrete-time dynamics @f$ x_{k+1} = A x_k + B u_k @f$.
 *
 * The gain is applied as @f$ u = -Kx @f$. The solution is found via the Discrete
 * Algebraic Riccati Equation (DARE). Bare matrices carry no sample time: the result is
 * @c discrete, with no sample time; design::state_feedback keeps the plant's Ts on its own result. The gain
 * kernel of design::state_feedback and design::mpc's terminal cost; MATLAB®'s dlqr is
 * matlab::dlqr, through design::state_feedback.
 *
 * @see damp::dare() for the underlying Riccati solver
 * @see "Optimal Control" (Anderson & Moore, 1990), Chapter 4
 *
 * @param A  State transition matrix (NX × NX)
 * @param B  Control input matrix (NX × NU)
 * @param Q  State cost matrix (NX × NX, positive semidefinite)
 * @param R  Input cost matrix (NU × NU, positive semidefinite: a singular one solves on dare_qz)
 * @param N  Cross-term cost matrix (NX × NU, default: zero)
 * @return LQRResult with gain K, Riccati solution S, closed-loop poles, and status
 */
template<size_t NX, size_t NU, typename T = double>
constexpr LQRResult<NX, NU, T> discrete_lqr(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{}
) {
    LQRResult<NX, NU, T> out{.discrete = true};
    const auto           sol = solve_dare(A, B, Q, R, N, DAREMethod::Auto);
    if (sol.status != DesignStatus::ok) {
        return set_status(out, sol.status);
    }
    const auto K = lqr_gain(A, B, sol.X, R, N);
    if (!K) {
        return set_status(out, DesignStatus::singular); // R + BᵀSB not positive definite
    }
    out.K = K.value();
    out.S = sol.X;
    out.e = sol.e;
    return set_status(out, settle_cost(out, A, B, Q, R, N));
}

/** @brief discrete_lqr on a cost: the DARE with @p cost's Q, R, and N. */
template<size_t NX, size_t NU, typename T>
constexpr LQRResult<NX, NU, T> discrete_lqr(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const LQRCost<NX, NU, T>& cost) {
    return discrete_lqr(A, B, cost.Q, cost.R, cost.N);
}

/**
 * @brief Continuous-time Linear-Quadratic Regulator design
 *
 * Computes the optimal state-feedback gain @f$ K @f$ that minimizes
 * @f[
 *   J = \int_0^\infty \bigl( x^\top Q x + u^\top R u + 2 x^\top N u \bigr)\, dt
 * @f]
 * subject to the continuous-time dynamics @f$ \dot x = A x + B u @f$, applied as
 * @f$ u = -Kx @f$. Solves the Continuous Algebraic Riccati Equation (CARE) for
 * the stabilizing @f$ S @f$, then forms the gain via
 * @f$ R K^\top = B^\top S + N^\top @f$ (solve, not explicit @f$ R^{-1} @f$).
 *
 * Unlike discrete_lqr, the returned `e` are continuous-time (s-plane) closed-loop poles of
 * @f$ (A - BK) @f$ and @c discrete is false, so @c is_stable tests @f$ \mathrm{Re}(e) < 0 @f$. The
 * continuous gain kernel of design::state_feedback on a continuous plant with no Ts; MATLAB®'s
 * lqr is matlab::lqr, through design::state_feedback.
 *
 * @see damp::care() for the underlying Riccati solver
 * @see "Optimal Control" (Anderson & Moore, 1990), §3.3
 *
 * @param A  State matrix (NX × NX)
 * @param B  Control input matrix (NX × NU)
 * @param Q  State cost matrix (NX × NX, positive semidefinite)
 * @param R  Input cost matrix (NU × NU, positive definite)
 * @param N  Cross-term cost matrix (NX × NU, default: zero)
 * @return LQRResult with gain K, CARE solution S, continuous-time poles, and status
 */
template<size_t NX, size_t NU, typename T = double>
constexpr LQRResult<NX, NU, T> continuous_lqr(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{}
) {
    LQRResult<NX, NU, T> out{};
    const auto           sol = solve_care(A, B, Q, R, N);
    if (sol.status != DesignStatus::ok) {
        return set_status(out, sol.status);
    }
    // K = R⁻¹(BᵀS + Nᵀ) as the solve R·K = BᵀS + Nᵀ, not an explicit R⁻¹
    const auto K = mat::lu_solve(R, (B.transpose() * sol.X) + N.transpose());
    if (!K) {
        return set_status(out, DesignStatus::bad_weights); // R singular
    }
    out.K = K.value();
    out.S = sol.X;
    out.e = sol.e;
    return set_status(out, DesignStatus::ok);
}

} // namespace detail
} // namespace design
} // namespace damp
