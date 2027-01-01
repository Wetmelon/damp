// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/lyapunov.hpp"

/**
 * @file lyapunov_design.hpp
 * @brief Solves the Lyapunov equations on the complex Schur form: Bartels–Stewart for X, Hammarling's method for its
 *        Cholesky factor, and the residual that certifies each.
 */

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace detail {

/** @brief The time domain of a model or an equation, which sets its stability boundary: the imaginary axis, or the unit circle. */
enum class TimeDomain : uint8_t {
    continuous, ///< ẋ = A x: stable where every Re λ < 0
    discrete,   ///< xₖ₊₁ = A xₖ: stable where every |λ| < 1
};

/** @brief The time domain of a loop of sample time @p Ts: continuous at 0. */
template<typename T>
[[nodiscard]] constexpr TimeDomain domain_of(T Ts) {
    return (Ts > T{0}) ? TimeDomain::discrete : TimeDomain::continuous;
}

/** @brief The sides of a matrix that a change of the states' coordinates multiplies. */
enum class SchurSides : uint8_t {
    left, ///< An input matrix's, B ← D⁻¹B
    both, ///< A quadratic form's, Q ← D⁻¹QD⁻¹
};

/** @brief Complex Schur form of a balanced A: A = D·U·S·Uᴴ·D⁻¹ with D = diag(2^e) (mat::detail::real_schur). The units of D⁻¹AD are the balanced units. */
template<size_t N, typename T>
struct ComplexSchur {
    Matrix<N, N, damp::complex<T>> S{};       ///< Upper triangular, the eigenvalues on its diagonal
    Matrix<N, N, damp::complex<T>> U{};       ///< Unitary Schur vectors of the balanced matrix
    damp::array<int, N>            e{};       ///< Balancing exponents
    T                              smax{};    ///< max |sᵢⱼ|, the scale for singularity tests
    bool                           ok{false}; ///< The Francis iteration converged
};

/**
 * @brief Complex Schur form from the standardized real Schur form.
 *
 * A standardized complex block @f$ \bigl[\begin{smallmatrix} m & b \\ c & m \end{smallmatrix}\bigr] @f$
 * (bc < 0) has the eigenvector @f$ [b,\; i\omega] @f$ for @f$ \lambda = m + i\omega @f$,
 * @f$ \omega = \sqrt{|b|}\sqrt{|c|} @f$; the unitary G with that first column triangularizes it.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.4.1 (real and complex Schur forms)
 */
template<size_t N, typename T>
[[nodiscard]] constexpr ComplexSchur<N, T> complex_schur(const Matrix<N, N, T>& A) {
    using C = damp::complex<T>;
    ComplexSchur<N, T> out{};
    const auto         rs = mat::detail::real_schur(A, mat::detail::BalanceFor::balanced_units);
    if (!rs.success) {
        return out;
    }
    out.e = rs.e;
    const Matrix<N, N, T>& H = rs.T_form;
    const Matrix<N, N, T>& Z = rs.Z;
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            out.S(i, j) = C{H(i, j), T{0}};
            out.U(i, j) = C{Z(i, j), T{0}};
        }
    }
    for (size_t k = 0; k + 1 < N; ++k) {
        if (H(k + 1, k) == T{0}) {
            continue;
        }
        const T m = H(k, k);
        const T b = H(k, k + 1);
        const T w = mat::detail::sqrt_abs_product(b, H(k + 1, k));
        const T nv = damp::hypot(b, w);
        const C g00{b / nv, T{0}}; // G = [[g00, g01], [g10, g11]], first column the eigenvector
        const C g10{T{0}, w / nv};
        const C g01 = -damp::conj(g10);
        const C g11 = damp::conj(g00);
        for (size_t j = k; j < N; ++j) { // S ← Gᴴ S
            const C r0 = out.S(k, j);
            const C r1 = out.S(k + 1, j);
            out.S(k, j) = (damp::conj(g00) * r0) + (damp::conj(g10) * r1);
            out.S(k + 1, j) = (damp::conj(g01) * r0) + (damp::conj(g11) * r1);
        }
        for (size_t i = 0; i <= k + 1; ++i) { // S ← S G
            const C c0 = out.S(i, k);
            const C c1 = out.S(i, k + 1);
            out.S(i, k) = (c0 * g00) + (c1 * g10);
            out.S(i, k + 1) = (c0 * g01) + (c1 * g11);
        }
        for (size_t i = 0; i < N; ++i) { // U ← U G
            const C c0 = out.U(i, k);
            const C c1 = out.U(i, k + 1);
            out.U(i, k) = (c0 * g00) + (c1 * g10);
            out.U(i, k + 1) = (c0 * g01) + (c1 * g11);
        }
        out.S(k, k) = C{m, w};
        out.S(k + 1, k + 1) = C{m, -w};
        out.S(k + 1, k) = C{T{0}, T{0}};
        ++k;
    }
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = i; j < N; ++j) {
            out.smax = damp::max(out.smax, damp::abs(out.S(i, j)));
        }
    }
    out.ok = true;
    return out;
}

/** @brief A right-hand side in balanced units: 2^shift·D⁻¹·M, and ·D⁻¹ on the right with SchurSides::both, its largest entry near 1. */
template<size_t N, size_t M, typename T>
struct BalancedRhs {
    Matrix<N, M, T> value{};  ///< The scaled entries
    int             shift{0}; ///< log2 of the common factor, taken out of the solution again
};

template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr BalancedRhs<N, M, T> balanced_rhs(const damp::array<int, N>& e, const Matrix<N, M, T>& X, SchurSides sides) {
    const auto exponent = [&](size_t i, size_t j) { return sides == SchurSides::both ? -e[i] - e[j] : -e[i]; };
    int        top = 0;
    bool       any = false;
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < M; ++j) {
            if (X(i, j) != T{0}) {
                const int ex = mat::detail::binary_exponent(X(i, j)) + exponent(i, j);
                top = any ? damp::max(top, ex) : ex;
                any = true;
            }
        }
    }
    BalancedRhs<N, M, T> out{.shift = -top};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < M; ++j) {
            out.value(i, j) = mat::detail::scale_by_pow2(X(i, j), exponent(i, j) - top);
        }
    }
    return out;
}

/** @brief Uᴴ·M, and ·U on the right with SchurSides::both: a real matrix in balanced units into the Schur coordinates. */
template<size_t N, size_t M, typename T>
constexpr Matrix<N, M, damp::complex<T>> to_schur_coordinates(const ComplexSchur<N, T>& cs, const Matrix<N, M, T>& X, SchurSides sides) {
    using C = damp::complex<T>;
    Matrix<N, M, C> out{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < M; ++j) {
            C acc{};
            for (size_t k = 0; k < N; ++k) {
                acc += damp::conj(cs.U(k, i)) * X(k, j);
            }
            out(i, j) = acc;
        }
    }
    if (sides == SchurSides::both) {
        if constexpr (N == M) {
            Matrix<N, M, C> right{};
            for (size_t i = 0; i < N; ++i) {
                for (size_t j = 0; j < M; ++j) {
                    C acc{};
                    for (size_t k = 0; k < N; ++k) {
                        acc += out(i, k) * cs.U(k, j);
                    }
                    right(i, j) = acc;
                }
            }
            return right;
        }
    }
    return out;
}

/**
 * @brief Bartels–Stewart on the complex Schur form: S Y + Y Sᴴ = −C or S Y Sᴴ − Y = −C.
 *
 * Column j of Y, last to first, solves an upper triangular system: continuous
 * @f$ (S + \bar\lambda_j I)\,y_j = -c_j - \sum_{k>j} \bar s_{jk}\, y_k @f$; discrete
 * @f$ (\bar\lambda_j S - I)\,y_j = -c_j - S\sum_{k>j} \bar s_{jk}\, y_k @f$. A pivot
 * @f$ \lambda_i + \bar\lambda_j @f$ (or @f$ \lambda_i\bar\lambda_j - 1 @f$) at or below
 * 64·N·ε of its scale means no unique solution.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, damp::complex<T>>>
schur_lyapunov(const ComplexSchur<N, T>& cs, const Matrix<N, N, damp::complex<T>>& Cm, TimeDomain domain) {
    using C = damp::complex<T>;
    const bool      discrete = domain == TimeDomain::discrete;
    const T         floor = static_cast<T>(64 * N) * eps<T>();
    const T         tol = discrete ? floor * ((cs.smax * cs.smax) + T{1}) : floor * cs.smax;
    Matrix<N, N, C> Y{};
    for (size_t jj = N; jj-- > 0;) {
        const C           lj = damp::conj(cs.S(jj, jj));
        damp::array<C, N> rhs{};
        damp::array<C, N> w{};
        for (size_t i = 0; i < N; ++i) {
            rhs[i] = -Cm(i, jj);
            for (size_t k = jj + 1; k < N; ++k) {
                w[i] += damp::conj(cs.S(jj, k)) * Y(i, k);
            }
        }
        if (discrete) {
            for (size_t i = 0; i < N; ++i) {
                C sw{};
                for (size_t l = i; l < N; ++l) {
                    sw += cs.S(i, l) * w[l];
                }
                rhs[i] -= sw;
            }
        } else {
            for (size_t i = 0; i < N; ++i) {
                rhs[i] -= w[i];
            }
        }
        for (size_t ii = N; ii-- > 0;) {
            C acc{};
            for (size_t l = ii + 1; l < N; ++l) {
                acc += cs.S(ii, l) * Y(l, jj);
            }
            const C piv = discrete ? ((lj * cs.S(ii, ii)) - C{T{1}, T{0}}) : (cs.S(ii, ii) + lj);
            if (!(damp::abs(piv) > tol)) {
                return damp::nullopt;
            }
            Y(ii, jj) = (rhs[ii] - (discrete ? (lj * acc) : acc)) / piv;
        }
    }
    return Y;
}

/** @brief Re(U·Y·Uᴴ): back from the Schur coordinates, in balanced units. */
template<size_t N, typename T>
constexpr Matrix<N, N, T> from_schur_coordinates(const ComplexSchur<N, T>& cs, const Matrix<N, N, damp::complex<T>>& Y) {
    using C = damp::complex<T>;
    Matrix<N, N, C> UY{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            C acc{};
            for (size_t k = 0; k < N; ++k) {
                acc += cs.U(i, k) * Y(k, j);
            }
            UY(i, j) = acc;
        }
    }
    Matrix<N, N, T> X{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            C acc{};
            for (size_t k = 0; k < N; ++k) {
                acc += UY(i, k) * damp::conj(cs.U(j, k));
            }
            X(i, j) = acc.real();
        }
    }
    return X;
}

/** @brief What a Lyapunov equation leaves over at X, and how that compares with its own terms. */
template<size_t N, typename T>
struct LyapunovResidual {
    Matrix<N, N, T> R{};         ///< A·X + X·Aᵀ + Q, or A·X·Aᵀ − X + Q
    bool            small{true}; ///< Every |Rᵢⱼ| is at most 256·ε of the same sum formed from magnitudes
};

/**
 * @brief The residual of a Lyapunov equation at @p X, entry by entry against the size of its terms.
 *
 * With |R| ≤ τ·W, W the sum formed from |A|, |X|, and |Q|, X is off by no more than τ/ε times what
 * relative errors of ε in the entries of A and Q move it by, whatever the units of the states. A bound
 * on norms says less: 10⁻²⁰ in the last row of a slow companion matrix is lost beside its ones.
 * |Xᵢⱼ| counts as at least √|Xᵢᵢ·Xⱼⱼ| in W, so an entry that is 0 exactly, as every second one
 * of a companion matrix's Gramian is, is not held to its own roundoff.
 *
 * @see "Accuracy and Stability of Numerical Algorithms" (Higham, 2002), §7.2 (componentwise backward error) and §16.2 (Lyapunov equations)
 */
template<size_t N, typename T>
[[nodiscard]] constexpr LyapunovResidual<N, T>
lyapunov_residual(const Matrix<N, N, T>& A, const Matrix<N, N, T>& X, const Matrix<N, N, T>& Q, TimeDomain domain) {
    const bool             discrete = domain == TimeDomain::discrete;
    LyapunovResidual<N, T> out{};
    damp::array<T, N>      root{}; // √|Xᵢᵢ|
    for (size_t i = 0; i < N; ++i) {
        root[i] = damp::sqrt(damp::abs(X(i, i)));
    }
    Matrix<N, N, T> Aa{}; // |A|
    Matrix<N, N, T> Xa{}; // the size of X
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            Aa(i, j) = damp::abs(A(i, j));
            Xa(i, j) = damp::max(damp::abs(X(i, j)), root[i] * root[j]);
        }
    }
    const Matrix<N, N, T> At = A.transpose();
    const Matrix<N, N, T> Aat = Aa.transpose();
    const Matrix<N, N, T> AX = A * X;
    const Matrix<N, N, T> AXa = Aa * Xa;
    const Matrix<N, N, T> right = discrete ? AX * At : X * At;
    const Matrix<N, N, T> right_size = discrete ? AXa * Aat : Xa * Aat;
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            out.R(i, j) = Q(i, j) + (discrete ? -X(i, j) : AX(i, j)) + right(i, j);
            const T size = damp::abs(Q(i, j)) + (discrete ? Xa(i, j) : AXa(i, j)) + right_size(i, j);
            out.small = out.small && damp::abs(out.R(i, j)) <= T{256} * eps<T>() * size;
        }
    }
    return out;
}

/** @brief One solve on the Schur form for the right-hand side @p R, all in balanced units. */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> schur_solve(const ComplexSchur<N, T>& cs, const Matrix<N, N, T>& R, TimeDomain domain) {
    const auto Y = schur_lyapunov(cs, to_schur_coordinates(cs, R, SchurSides::both), domain);
    if (!Y) {
        return damp::nullopt;
    }
    return from_schur_coordinates(cs, *Y);
}

/**
 * @brief Bartels–Stewart on the balanced equation, refined until its residual is small entry by entry.
 *
 * The Schur form always keeps the balancing D (mat::detail::BalanceFor::balanced_units), so its roundoff
 * is relative to D⁻¹AD, where the slow modes of a companion matrix show. A nearly triangular A
 * whose small entries D scales up loses digits to that roundoff instead: a step of refinement on the
 * same Schur form brings them back, as the residual is formed from A's own entries. A matrix of one
 * scale passes at the first solve. An equation that four solves do not bring there is refused.
 *
 * @see "Iterative Refinement Implies Numerical Stability for Gaussian Elimination" (Skeel, 1980), Math. Comp. 35(151)
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> bartels_stewart(const Matrix<N, N, T>& A, const Matrix<N, N, T>& Q, TimeDomain domain) {
    const auto cs = complex_schur(A);
    if (!cs.ok) {
        return damp::nullopt;
    }
    const Matrix<N, N, T>  Ab = mat::detail::balanced(A, cs.e);
    const auto             rhs = balanced_rhs(cs.e, Q, SchurSides::both);
    const bool             symmetric = mat::detail::is_hermitian_within(Q, T{0});
    Matrix<N, N, T>        X{};
    LyapunovResidual<N, T> left{.R = rhs.value, .small = false};
    for (int solves = 0; solves < 4 && !left.small; ++solves) {
        const auto dX = schur_solve(cs, left.R, domain);
        if (!dX) {
            return damp::nullopt;
        }
        X += *dX;
        // A symmetric Q has a symmetric X. The two triangles come out of different roundings (their
        // gap grows with the conditioning, not ε alone), so return their mean: in norm it is no farther
        // from the solution than X, and a symmetric X is what Cholesky and the gramians expect.
        if (symmetric) {
            for (size_t i = 0; i < N; ++i) {
                for (size_t j = i + 1; j < N; ++j) {
                    const T mean = (T{0.5} * X(i, j)) + (T{0.5} * X(j, i));
                    X(i, j) = mean;
                    X(j, i) = mean;
                }
            }
        }
        left = lyapunov_residual(Ab, X, rhs.value, domain);
    }
    if (!left.small) {
        return damp::nullopt;
    }
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            X(i, j) = mat::detail::scale_by_pow2(X(i, j), cs.e[i] + cs.e[j] - rhs.shift);
        }
    }
    if (!mat::all_of(X, [](T v) { return damp::isfinite(v); })) {
        return damp::nullopt; // an entry past the largest number
    }
    return X;
}

/**
 * @brief Hammarling's method on the complex Schur form: the upper triangular R̃ with X̃ = R̃ R̃ᴴ.
 *
 * With S = [[S₁, a], [0, λ]], the last row of the current B written bᴴ, and R̃ = [[R₁, u], [0, μ]]:
 * - continuous: @f$ \mu = \|b\|/\sqrt{-2\,\mathrm{Re}\,\lambda} @f$,
 *   @f$ (S_1 + \bar\lambda I)u = -a\mu - B_1\beta @f$ with @f$ \beta = b/\mu @f$, and the
 *   leading problem continues with @f$ B_1 - u\beta^H @f$;
 * - discrete: @f$ \mu = \|b\|/\sqrt{1-|\lambda|^2} @f$,
 *   @f$ (\bar\lambda S_1 - I)u = -a\bar\lambda\mu - B_1\beta @f$, and with
 *   @f$ y = S_1 u + a\mu @f$, @f$ s = \|\beta\| @f$, @f$ v = B_1\beta/s @f$ the leading
 *   problem continues with @f$ [\,s y - \lambda v,\; B_1 H_{:,2:m}\,] @f$, H the Householder
 *   reflector that takes β/s to a multiple of e₁ (its other columns span β⊥).
 * β is formed as (b/‖b‖)·√(−2 Re λ) (or ·√(1−|λ|²)), bounded however small ‖b‖ is.
 *
 * @see "Numerical Solution of the Stable, Non-negative Definite Lyapunov Equation" (Hammarling, 1982), IMA J. Numer. Anal. 2(3), §5–6
 */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, damp::complex<T>>>
hammarling(const ComplexSchur<N, T>& cs, Matrix<N, M, damp::complex<T>> Bw, TimeDomain domain) {
    using C = damp::complex<T>;
    const bool      discrete = domain == TimeDomain::discrete;
    Matrix<N, N, C> R{};
    for (size_t kk = N; kk-- > 0;) {
        const C lam = cs.S(kk, kk);
        T       denom{};
        if (discrete) {
            const T mag = damp::abs(lam);
            if (!(mag < T{1})) {
                return damp::nullopt;
            }
            denom = damp::sqrt((T{1} - mag) * (T{1} + mag));
        } else {
            if (!(lam.real() < T{0})) {
                return damp::nullopt;
            }
            denom = damp::sqrt(T{-2} * lam.real());
        }
        T bmax = T{0};
        for (size_t j = 0; j < M; ++j) {
            bmax = damp::max(bmax, damp::abs(Bw(kk, j)));
        }
        if (bmax == T{0}) {
            continue; // μ = 0, u = 0: the leading problem keeps B₁
        }
        T ssq = T{0};
        for (size_t j = 0; j < M; ++j) {
            const T r = damp::abs(Bw(kk, j)) / bmax;
            ssq += r * r;
        }
        const T bnorm = bmax * damp::sqrt(ssq);
        const T mu = bnorm / denom;
        R(kk, kk) = C{mu, T{0}};
        damp::array<C, M> brow{}; // βᴴ
        for (size_t j = 0; j < M; ++j) {
            brow[j] = Bw(kk, j) * (denom / bnorm);
        }
        damp::array<C, N> bb{}; // B₁β
        for (size_t i = 0; i < kk; ++i) {
            for (size_t j = 0; j < M; ++j) {
                bb[i] += Bw(i, j) * damp::conj(brow[j]);
            }
        }
        const C           lbar = damp::conj(lam);
        damp::array<C, N> u{};
        for (size_t ii = kk; ii-- > 0;) {
            C acc{};
            for (size_t l = ii + 1; l < kk; ++l) {
                acc += cs.S(ii, l) * u[l];
            }
            if (discrete) {
                const C rhs = -(cs.S(ii, kk) * lbar * mu) - bb[ii];
                u[ii] = (rhs - (lbar * acc)) / ((lbar * cs.S(ii, ii)) - C{T{1}, T{0}});
            } else {
                const C rhs = -(cs.S(ii, kk) * mu) - bb[ii];
                u[ii] = (rhs - acc) / (cs.S(ii, ii) + lbar);
            }
            R(ii, kk) = u[ii];
        }
        if (!discrete) {
            for (size_t i = 0; i < kk; ++i) {
                for (size_t j = 0; j < M; ++j) {
                    Bw(i, j) -= u[i] * brow[j];
                }
            }
            continue;
        }
        // Discrete: B₁ ← [s y − λ v, B₁ H(:, 2:m)].
        const T           s = denom;
        damp::array<C, N> wcol{};
        for (size_t i = 0; i < kk; ++i) {
            C y = cs.S(i, kk) * mu;
            for (size_t l = i; l < kk; ++l) {
                y += cs.S(i, l) * u[l];
            }
            wcol[i] = (y * s) - (lam * (bb[i] / s));
        }
        if constexpr (M > 1) {
            damp::array<C, M> h{}; // H = I − 2hhᴴ/(hᴴh), H·β̂ ∝ e₁, β̂ = β/s
            for (size_t j = 0; j < M; ++j) {
                h[j] = damp::conj(brow[j]) / s;
            }
            const T x0 = damp::abs(h[0]);
            const C alpha = (x0 > T{0}) ? (-(h[0] / x0)) : C{T{-1}, T{0}};
            h[0] -= alpha;
            T hh = T{0};
            for (size_t j = 0; j < M; ++j) {
                hh += damp::abs(h[j]) * damp::abs(h[j]);
            }
            for (size_t i = 0; i < kk; ++i) {
                C t{};
                for (size_t j = 0; j < M; ++j) {
                    t += Bw(i, j) * h[j];
                }
                const C f = t * (T{2} / hh);
                for (size_t j = 1; j < M; ++j) {
                    Bw(i, j) -= f * damp::conj(h[j]);
                }
            }
        }
        for (size_t i = 0; i < kk; ++i) {
            Bw(i, 0) = wcol[i];
        }
    }
    return R;
}

/** @brief The real upper triangular R with RᵀR = G Gᴴ, G = U·R̃, by QR of [Re Gᵀ; Im Gᵀ]. */
template<size_t N, typename T>
constexpr Matrix<N, N, T> real_cholesky_factor(const ComplexSchur<N, T>& cs, const Matrix<N, N, damp::complex<T>>& Rt) {
    using C = damp::complex<T>;
    Matrix<2 * N, N, T> Gt{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            C acc{};
            for (size_t k = 0; k <= j; ++k) {
                acc += cs.U(i, k) * Rt(k, j);
            }
            Gt(j, i) = acc.real(); // Gᵀ: row j of Gᵀ is column j of G
            Gt(N + j, i) = acc.imag();
        }
    }
    const auto      qr = mat::full_qr(Gt);
    Matrix<N, N, T> R{};
    for (size_t i = 0; i < N; ++i) {
        const T sign = (qr.R(i, i) < T{0}) ? T{-1} : T{1};
        for (size_t j = i; j < N; ++j) {
            R(i, j) = sign * qr.R(i, j);
        }
    }
    return R;
}

/**
 * @brief True when the factor @p R of X = RᵀR solves the balanced equation, as good as roundoff allows or to √ε.
 *
 * The factor is not refined: where the residual is not small, one more solve gives the error of X, and an
 * entry off by more than √ε of √(Xᵢᵢ·Xⱼⱼ) refuses the factor.
 */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr bool factor_certified(
    const ComplexSchur<N, T>& cs,
    const Matrix<N, N, T>&    Ab,
    const Matrix<N, N, T>&    R,
    const Matrix<N, M, T>&    B,
    TimeDomain                domain
) {
    const Matrix<N, N, T> X = R.transpose() * R;
    const auto            left = lyapunov_residual(Ab, X, Matrix<N, N, T>(B * B.transpose()), domain);
    if (left.small) {
        return true;
    }
    const auto dX = schur_solve(cs, left.R, domain);
    if (!dX) {
        return false;
    }
    const T tol = damp::sqrt(eps<T>());
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            if (!(damp::abs((*dX)(i, j)) <= tol * damp::sqrt(X(i, i)) * damp::sqrt(X(j, j)))) {
                return false;
            }
        }
    }
    return true;
}

template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> lyapunov_cholesky_impl(const Matrix<N, N, T>& A, const Matrix<N, M, T>& B, TimeDomain domain) {
    const auto cs = complex_schur(A);
    if (!cs.ok) {
        return damp::nullopt;
    }
    const auto rhs = balanced_rhs(cs.e, B, SchurSides::left);
    const auto Rt = hammarling(cs, to_schur_coordinates(cs, rhs.value, SchurSides::left), domain);
    if (!Rt) {
        return damp::nullopt;
    }
    Matrix<N, N, T> R = real_cholesky_factor(cs, *Rt);
    if (!factor_certified(cs, mat::detail::balanced(A, cs.e), R, rhs.value, domain)) {
        return damp::nullopt;
    }
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = i; j < N; ++j) {
            R(i, j) = mat::detail::scale_by_pow2(R(i, j), cs.e[j] - rhs.shift);
        }
    }
    if (!mat::all_of(R, [](T v) { return damp::isfinite(v); })) {
        return damp::nullopt; // an entry past the largest number
    }
    return R;
}

} // namespace detail

} // namespace damp
