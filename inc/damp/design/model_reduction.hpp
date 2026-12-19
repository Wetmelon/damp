// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file model_reduction.hpp
 * @brief Balanced realization and model-order reduction (Moore / Glover)
 *
 * Square-root balanced realization from the controllability and observability
 * Gramians, balanced reduction (`balanced_reduction`, by truncation or DC-matched
 * residualization), and elimination of chosen states in the model's own
 * coordinates (`eliminate_states`). All fixed-size and stack-only. The MATLAB®
 * spellings balreal / hankelsv / balred / modred are in matlab::.
 *
 * Example: balance a second-order lag and truncate the weak mode
 * @code
 * #include "damp/design/model_reduction.hpp"
 * using namespace damp;
 *
 * constexpr StateSpace sys{
 *     .A = {{-1.0, 0.0}, {0.0, -10.0}},
 *     .B = {{1.0}, {1.0}},
 *     .C = {{1.0, 0.1}},
 * };
 * constexpr auto bal = design::balanced_realization(sys);
 * static_assert(bal.success);
 * constexpr auto red = design::balanced_reduction<1>(sys);
 * static_assert(red.success);
 * // a-priori bound: ‖G − G_r‖_∞ ≤ red.error_bound = 2·Σ σ_discarded
 * @endcode
 *
 * @see Moore, "Principal Component Analysis in Linear Systems," IEEE TAC 26(1),
 *      1981, https://doi.org/10.1109/TAC.1981.1102568
 * @see Glover, "All optimal Hankel-norm approximations…," Int. J. Control 39(6),
 *      1984
 * @see Antoulas, Approximation of Large-Scale Dynamical Systems, SIAM, 2005
 */


#include "damp/backend.hpp"
#include "damp/design/lyapunov.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

/**
 * @brief Selects how a reduction eliminates states: drop them, or hold them at their steady state.
 *
 * Truncate drops the states outright. MatchDC residualizes them (singular perturbation), so the
 * reduced model keeps the full-order DC gain.
 */
enum class ModelReductionMethod {
    Truncate, ///< Drop the states with their rows and columns; D unchanged
    MatchDC   ///< Hold the states at steady state (ẋ₂ = 0, or x₂⁺ = x₂ when discrete); exact DC gain
};

/**
 * @brief Holds a balanced realization: the model, its Hankel singular values, and the transform.
 *
 * In balanced coordinates the Gramians equal @f$ W_c = W_o = \mathrm{diag}(\sigma) @f$
 * where @f$ \sigma @f$ are the Hankel singular values (descending). The original
 * state maps as @f$ x = T x_b @f$.
 *
 * @note Compare with MATLAB®'s `[sysb, g] = balreal(sys)`.
 * @see balanced_realization(), hankel_singular_values(), balanced_reduction(), eliminate_states()
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
struct [[nodiscard]] BalancedRealizationResult {
    StateSpace<NX, NU, NY, T, NW, NV> balanced{};                          ///< The model in balanced coordinates
    ColVec<NX, T>                     sigma{};                             ///< Hankel singular values σ, in descending order
    Matrix<NX, NX, T>                 transform{};                         ///< Balancing transform T: x = T·x_b, with x the original state and x_b the balanced one
    bool                              success{false};                      ///< status == DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< ok, or why the realization is refused

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same realization in the scalar @p U. */
    template<typename U>
    constexpr BalancedRealizationResult<NX, NU, NY, U, NW, NV> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds a reduced-order model from balanced truncation or residualization, and its error bound.
 *
 * @tparam NR Reduced state dimension
 *
 * @note Compare with MATLAB®'s `balred` output.
 * @see balanced_reduction(), BalancedRealizationResult
 */
template<size_t NR, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
struct [[nodiscard]] BalancedReductionResult {
    StateSpace<NR, NU, NY, T, NW, NV> reduced{};                           ///< Reduced-order model
    ColVec<NR, T>                     sigma_kept{};                        ///< Hankel singular values of the states kept, in descending order
    T                                 error_bound{T{0}};                   ///< Twice the sum of the discarded σ: with Truncate, a bound on the largest gain error over frequency, ‖G − G_r‖∞
    bool                              success{false};                      ///< status == DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< ok, or why the reduction is refused

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same reduced model in the scalar @p U. */
    template<typename U>
    constexpr BalancedReductionResult<NR, NU, NY, U, NW, NV> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief Copy a fixed-size block out of a parent matrix into an owning Matrix. */
template<size_t BR, size_t BC, size_t R, size_t C, typename T>
constexpr Matrix<BR, BC, T>
take_block(const Matrix<R, C, T>& M, size_t r0, size_t c0) {
    Matrix<BR, BC, T> out{};
    if constexpr (BR > 0 && BC > 0) {
        for (size_t i = 0; i < BR; ++i) {
            for (size_t j = 0; j < BC; ++j) {
                out(i, j) = M(r0 + i, c0 + j);
            }
        }
    }
    return out;
}

/**
 * @brief Truncate a partitioned state-space to the leading NR states.
 */
template<
    size_t NR,
    size_t NX,
    size_t NU,
    size_t NY,
    size_t NW,
    size_t NV,
    typename T>
[[nodiscard]] constexpr StateSpace<NR, NU, NY, T, NW, NV>
truncate_states(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    static_assert(NR > 0 && NR <= NX, "truncate_states: 0 < NR <= NX");
    if constexpr (NW > 0) {
        return StateSpace{
            .A = take_block<NR, NR>(sys.A, 0, 0),
            .B = take_block<NR, NU>(sys.B, 0, 0),
            .C = take_block<NY, NR>(sys.C, 0, 0),
            .D = sys.D,
            .G = take_block<NR, NW>(sys.G, 0, 0),
            .H = sys.H,
            .Ts = sys.Ts,
        };
    } else {
        return StateSpace<NR, NU, NY, T, NW, NV>{
            .A = take_block<NR, NR>(sys.A, 0, 0),
            .B = take_block<NR, NU>(sys.B, 0, 0),
            .C = take_block<NY, NR>(sys.C, 0, 0),
            .D = sys.D,
            .H = sys.H,
            .Ts = sys.Ts,
        };
    }
}

/**
 * @brief Singular-perturbation residualization of the trailing NX−NR states.
 *
 * Continuous: set @f$ \dot x_2 = 0 @f$ and eliminate @f$ x_2 @f$.
 * Discrete: set @f$ x_2^+ = x_2 @f$ (steady state) and eliminate @f$ x_2 @f$.
 * Returns nullopt if the eliminated dynamics block is singular.
 */
template<
    size_t NR,
    size_t NX,
    size_t NU,
    size_t NY,
    size_t NW,
    size_t NV,
    typename T>
[[nodiscard]] constexpr damp::optional<StateSpace<NR, NU, NY, T, NW, NV>>
residualize_states(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    static_assert(NR > 0 && NR <= NX, "residualize_states: 0 < NR <= NX");

    if constexpr (NR == NX) {
        return sys;
    } else {
        constexpr size_t NE = NX - NR; // eliminated

        const auto A11 = take_block<NR, NR>(sys.A, 0, 0);
        const auto A12 = take_block<NR, NE>(sys.A, 0, NR);
        const auto A21 = take_block<NE, NR>(sys.A, NR, 0);
        const auto A22 = take_block<NE, NE>(sys.A, NR, NR);
        const auto B2 = take_block<NE, NU>(sys.B, NR, 0);
        const auto C1 = take_block<NY, NR>(sys.C, 0, 0);
        const auto C2 = take_block<NY, NE>(sys.C, 0, NR);

        // M^{-1} [A21 B2 G2]  with M = A22 (cont., via −M^{-1}) or (I−A22) (disc.)
        if (!sys.is_discrete() && !sys.is_continuous()) {
            return damp::nullopt; // no time domain
        }
        Matrix<NE, NE, T> M{};
        T                 sign = T{1}; // discrete: +; continuous applied as − below
        if (sys.is_continuous()) {
            M = A22;
            sign = T{-1};
        } else {
            M = Matrix<NE, NE, T>::identity() - A22;
            sign = T{1};
        }

        const auto Minv_A21 = mat::solve(M, A21);
        if (!Minv_A21) {
            return damp::nullopt;
        }
        const auto Minv_B2 = mat::solve(M, B2);
        if (!Minv_B2) {
            return damp::nullopt;
        }

        const auto Ar = A11 + (sign * (A12 * (*Minv_A21)));
        const auto Br = take_block<NR, NU>(sys.B, 0, 0) + (sign * (A12 * (*Minv_B2)));
        const auto Cr = C1 + (sign * (C2 * (*Minv_A21)));
        const auto Dr = sys.D + (sign * (C2 * (*Minv_B2)));

        if constexpr (NW > 0) {
            const auto G1 = take_block<NR, NW>(sys.G, 0, 0);
            const auto G2 = take_block<NE, NW>(sys.G, NR, 0);
            const auto Minv_G2 = mat::solve(M, G2);
            if (!Minv_G2) {
                return damp::nullopt;
            }
            return StateSpace{
                .A = Ar,
                .B = Br,
                .C = Cr,
                .D = Dr,
                .G = G1 + (sign * (A12 * (*Minv_G2))),
                .H = sys.H,
                .Ts = sys.Ts,
            };
        } else {
            return StateSpace<NR, NU, NY, T, NW, NV>{
                .A = Ar,
                .B = Br,
                .C = Cr,
                .D = Dr,
                .H = sys.H,
                .Ts = sys.Ts,
            };
        }
    }
}

/** @brief True when Elim lists at least one and fewer than NX distinct state indices, each below NX. */
template<size_t NX, size_t... Elim>
[[nodiscard]] constexpr bool valid_elimination() {
    if constexpr (sizeof...(Elim) == 0 || sizeof...(Elim) >= NX) {
        return false;
    } else {
        constexpr damp::array<size_t, sizeof...(Elim)> elim{Elim...};
        for (size_t i = 0; i < elim.size(); ++i) {
            if (elim[i] >= NX) {
                return false;
            }
            for (size_t j = 0; j < i; ++j) {
                if (elim[j] == elim[i]) {
                    return false;
                }
            }
        }
        return true;
    }
}

/** @brief State order with the kept states first (ascending) and the eliminated ones last. */
template<size_t NX, size_t... Elim>
[[nodiscard]] constexpr damp::array<size_t, NX> kept_then_eliminated() {
    constexpr damp::array<size_t, sizeof...(Elim)> elim{Elim...};
    damp::array<size_t, NX>                        order{};
    size_t                                         n = 0;
    for (size_t i = 0; i < NX; ++i) {
        if (!((Elim == i) || ...)) {
            order[n] = i;
            ++n;
        }
    }
    for (const size_t e : elim) {
        order[n] = e;
        ++n;
    }
    return order;
}

/** @brief The same system with state i of the result being state order[i] of @p sys. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr StateSpace<NX, NU, NY, T, NW, NV>
permute_states(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const damp::array<size_t, NX>& order) {
    Matrix<NX, NX, T> P{}; // x = P x', exact in floating point
    for (size_t i = 0; i < NX; ++i) {
        P(order[i], i) = T{1};
    }
    auto out = sys;
    out.A = P.transpose() * sys.A * P;
    out.B = P.transpose() * sys.B;
    out.C = sys.C * P;
    if constexpr (NW > 0) {
        out.G = P.transpose() * sys.G;
    }
    return out;
}

/**
 * @brief Square-root factors and Hankel singular values shared by balanced_realization /
 *        hankel_singular_values / balanced_reduction.
 */
template<size_t NX, size_t NU, size_t NY, typename T>
struct SquareRootBalance {
    Matrix<NX, NX, T> Lc{};                                ///< Wc = Lc Lcᵀ (lower triangular, Hammarling)
    Matrix<NX, NX, T> Lo{};                                ///< Wo = Lo Loᵀ
    Matrix<NX, NX, T> U{};                                 ///< left singular vectors of Loᵀ Lc
    Matrix<NX, NX, T> V{};                                 ///< right singular vectors of Loᵀ Lc
    ColVec<NX, T>     sigma{};                             ///< Hankel singular values
    size_t            rank{0};                             ///< leading σᵢ above NX·64·ε·σ₁: the states Σ^{-1/2} can scale
    DesignStatus      status{DesignStatus::not_converged}; ///< ok when the factors and the SVD succeeded
};

template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr SquareRootBalance<NX, NU, NY, T>
square_root_balance_factors(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    SquareRootBalance<NX, NU, NY, T> out{};
    static_assert(NX > 0, "square_root_balance_factors requires NX > 0");
    const auto finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(sys.A, finite) || !mat::all_of(sys.B, finite) || !mat::all_of(sys.C, finite) || !mat::all_of(sys.D, finite)
        || !mat::all_of(sys.G, finite) || !mat::all_of(sys.H, finite)) {
        out.status = DesignStatus::non_finite_model;
        return out;
    }
    if (!sys.is_discrete() && !sys.is_continuous()) {
        out.status = DesignStatus::invalid_sample_time; // no time domain
        return out;
    }

    // Hammarling factors Wc = Rcᵀ Rc, Wo = Roᵀ Ro, computed without forming either Gramian:
    // a Cholesky factorization of a computed Gramian loses its small eigenvalues, which are
    // the Hankel singular values this method exists to resolve.
    const bool discrete = sys.is_discrete();
    const auto Rc = discrete ? discrete_lyapunov_cholesky(sys.A, sys.B) : lyapunov_cholesky(sys.A, sys.B);
    const auto At = sys.A.transpose();
    const auto Ct = sys.C.transpose();
    const auto Ro = discrete ? discrete_lyapunov_cholesky(At, Ct) : lyapunov_cholesky(At, Ct);
    if (!Rc || !Ro) {
        return out;
    }
    out.Lc = Rc->transpose();
    out.Lo = Ro->transpose();

    // Loᵀ Lc = U Σ Vᵀ  →  σ_i are the Hankel singular values
    const Matrix<NX, NX, T> product = out.Lo.transpose() * out.Lc;
    const auto              svd_r = mat::svd(product);
    if (!svd_r.success) {
        return out;
    }
    out.U = svd_r.singular_U;
    out.V = svd_r.singular_V;
    for (size_t i = 0; i < NX; ++i) {
        out.sigma(i) = static_cast<T>(svd_r.singular_values[i]);
    }

    // The σᵢ are accurate to roundoff of σ₁ even when small (Hammarling factors, Jacobi SVD), but
    // Σ^{-1/2} in a balancing transform amplifies the noise in the singular vectors of a σᵢ lost
    // to roundoff: rank counts the leading states a transform can scale.
    const T tol = static_cast<T>(NX) * T{64} * eps<T>();
    const T smax = out.sigma(0);
    while (out.rank < NX && smax > T{0} && out.sigma(out.rank) > tol * smax) {
        ++out.rank;
    }
    out.status = DesignStatus::ok;
    return out;
}

/**
 * @brief The leading NR columns of the balancing transform and rows of its inverse:
 *        T = Lc V₁ Σ₁^{-1/2}, Tinv = Σ₁^{-1/2} U₁ᵀ Loᵀ over the NR largest σ
 *
 * NR = NX is the full balancing transform; NR < NX is the square-root truncation, which needs
 * only σ_NR above roundoff.
 */
template<size_t NR, size_t NX, typename T>
struct BalancingTransforms {
    Matrix<NX, NR, T> Tmat{}; ///< x = Tmat x_b
    Matrix<NR, NX, T> Tinv{}; ///< x_b = Tinv x
};

/** @copybrief BalancingTransforms */
template<size_t NR, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr BalancingTransforms<NR, NX, T> make_balancing_transforms(const SquareRootBalance<NX, NU, NY, T>& f) {
    BalancingTransforms<NR, NX, T> out{};
    const Matrix<NX, NX, T>        LcV = f.Lc * f.V;
    const Matrix<NX, NX, T>        LoU = f.Lo * f.U;
    for (size_t j = 0; j < NR; ++j) {
        const T si = T{1} / damp::sqrt(f.sigma(j));
        for (size_t i = 0; i < NX; ++i) {
            out.Tmat(i, j) = LcV(i, j) * si;
            out.Tinv(j, i) = LoU(i, j) * si;
        }
    }
    return out;
}

/** @brief The model in the coordinates x = T x_b of the leading NR balanced states. */
template<size_t NR, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr StateSpace<NR, NU, NY, T, NW, NV>
project_balanced(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const BalancingTransforms<NR, NX, T>& tf) {
    StateSpace<NR, NU, NY, T, NW, NV> out{
        .A = tf.Tinv * sys.A * tf.Tmat,
        .B = tf.Tinv * sys.B,
        .C = sys.C * tf.Tmat,
        .D = sys.D,
        .H = sys.H,
        .Ts = sys.Ts,
    };
    if constexpr (NW > 0) {
        out.G = tf.Tinv * sys.G;
    }
    return out;
}

template<size_t NX, typename T>
[[nodiscard]] constexpr T discarded_error_bound(const ColVec<NX, T>& sigma, size_t keep) {
    T sum = T{0};
    for (size_t i = keep; i < NX; ++i) {
        sum += sigma(i);
    }
    return T{2} * sum;
}

} // namespace detail

/**
 * @brief Transforms a stable model to balanced coordinates, its states in order of their Hankel
 *        singular values.
 *
 * Transforms a stable model to balanced coordinates, where each state is as controllable as it is
 * observable. There both Gramians equal the same diagonal matrix @f$ \mathrm{diag}(\sigma) @f$ of the
 * Hankel singular values, in descending order. A state with a small σ carries little from input to
 * output, and `design::balanced_reduction` removes such states.
 *
 * The original state is @f$ x = T x_b @f$, with T in the result's `transform`. The model must be
 * stable and minimal, and is continuous or discrete by its `Ts`.
 *
 * @code
 * constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -10.0}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 0.1}}};
 * constexpr auto kBalanced = design::balanced_realization(sys);
 * static_assert(kBalanced.success); // kBalanced.sigma in descending order, kBalanced.balanced the model
 * @endcode
 *
 * @note Compare with MATLAB®'s `[sysb, g] = balreal(sys)`.
 *
 * @param sys Stable and minimal model, continuous or discrete.
 * @return Balanced realization (@ref BalancedRealizationResult) holding the balanced model, its Hankel
 *         singular values, and the transform.
 *
 * @par Errors
 * - `non_finite_model`: an entry of the model is not finite.
 * - `invalid_sample_time`: `sys.Ts` is negative or not finite.
 * - `not_converged`: the model is not stable, or its Schur reduction or the SVD did not converge.
 * - `singular`: the smallest Hankel singular value is lost to the roundoff of the largest,
 *   @f$ \sigma_i \le 64 N_X \varepsilon\, \sigma_1 @f$, so the model is not minimal. Make it minimal
 *   first with `design::minreal`, or reduce it as it is with `design::balanced_reduction` by
 *   truncation.
 *
 * @par Algorithm
 * The square-root method. Hammarling's method gives the Cholesky factors of the Gramians,
 * @f$ W_c = L_c L_c^\top @f$ and @f$ W_o = L_o L_o^\top @f$, directly. The Gramians are never formed,
 * because the factorization of a computed one loses its small eigenvalues. The SVD
 * @f$ L_o^\top L_c = U \Sigma V^\top @f$ then gives the Hankel singular values and the transform
 * @f$ T = L_c V \Sigma^{-1/2} @f$, whose inverse is @f$ \Sigma^{-1/2} U^\top L_o^\top @f$.
 *
 * @see design::hankel_singular_values(), design::balanced_reduction(), design::eliminate_states(),
 *      design::minreal()
 * @see "Principal Component Analysis in Linear Systems" (Moore, 1981), IEEE TAC 26(1),
 *      https://doi.org/10.1109/TAC.1981.1102568
 * @see "Computation of system balancing transformations" (Laub et al., 1987), IEEE TAC 32(2)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr BalancedRealizationResult<NX, NU, NY, T, NW, NV>
balanced_realization(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    using Result = BalancedRealizationResult<NX, NU, NY, T, NW, NV>;
    const auto factors = detail::square_root_balance_factors(sys);
    if (factors.status != DesignStatus::ok) {
        return detail::refused<Result>(factors.status);
    }
    if (factors.rank < NX) {
        return detail::refused<Result>(DesignStatus::singular);
    }
    const auto tf = detail::make_balancing_transforms<NX>(factors);
    Result     out{.balanced = detail::project_balanced(sys, tf), .sigma = factors.sigma, .transform = tf.Tmat};
    return detail::set_status(out, DesignStatus::ok);
}

/**
 * @brief Computes the Hankel singular values of a stable model.
 *
 * Computes the Hankel singular values of a stable model, which measure how much each balanced state
 * carries from input to output. Read them to pick the order `NR` of a `design::balanced_reduction`:
 * truncation to `NR` states changes the frequency response by at most twice the sum of the values left
 * out.
 *
 * They are in descending order and never negative. A model that is not minimal is accepted, and its
 * extra values come out at the roundoff of the largest one.
 *
 * @code
 * constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -10.0}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 0.1}}};
 * constexpr auto kSigma = design::hankel_singular_values(sys);
 * static_assert(kSigma.has_value()); // (*kSigma)(1) is small: one state is enough
 * @endcode
 *
 * @note Compare with MATLAB®'s `hsv = hankelsv(sys)` / `hsvd(sys)`.
 *
 * @param sys Stable model, continuous or discrete.
 * @return The values σ, or an empty optional when an entry of the model is not finite, its `Ts` is
 *         negative or not finite, the model is not stable, or its Schur reduction or the SVD did not
 *         converge. `design::balanced_realization` refuses the same models with a status that says
 *         which.
 *
 * @par Algorithm
 * The singular values of @f$ L_o^\top L_c @f$, the product of the Gramians' Cholesky factors, as in
 * `design::balanced_realization` but without forming the transform.
 *
 * @see design::balanced_realization(), design::balanced_reduction()
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
[[nodiscard]] constexpr damp::optional<ColVec<NX, T>>
hankel_singular_values(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    const auto factors = detail::square_root_balance_factors(sys);
    if (factors.status != DesignStatus::ok) {
        return damp::nullopt;
    }
    return factors.sigma;
}

/**
 * @brief Reduces a stable model to `NR` balanced states.
 *
 * Reduces a stable model to `NR` states, the ones that carry the most from input to output. The model
 * is balanced, which orders its states by descending Hankel singular value σ, and the states after the
 * first `NR` are eliminated.
 *
 * `method` says how:
 * - `ModelReductionMethod::Truncate`, the default, drops them. The frequency response then changes by
 *   at most @f$ \lVert G - G_r \rVert_\infty \le 2 \sum_{k > N_R} \sigma_k @f$, which the result gives
 *   as `error_bound`. The DC gain changes too.
 * - `ModelReductionMethod::MatchDC` holds them at their steady state (residualization), so the DC gain
 *   stays exact.
 *
 * `Truncate` also reduces a model that is not minimal. `MatchDC` needs the full balanced realization,
 * and so a minimal model.
 *
 * Balanced states mix the original ones. To eliminate chosen states and keep the others physical, use
 * `design::eliminate_states`. `design::hankel_singular_values` gives the σ to pick `NR` from.
 *
 * @code
 * constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -10.0}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 0.1}}};
 * constexpr auto kReduced = design::balanced_reduction<1>(sys);
 * static_assert(kReduced.success); // kReduced.reduced, off by at most kReduced.error_bound
 * @endcode
 *
 * @tparam NR Number of states kept, from 1 to the model's `NX`
 *
 * @note Compare with MATLAB®'s `balred(sys, NR, balredOptions('StateElimMethod', …))`,
 *       whose default is MatchDC.
 *
 * @param sys    Stable model, continuous or discrete.
 * @param method How the other states are eliminated: `Truncate` (default) or `MatchDC`.
 * @return Reduction (@ref BalancedReductionResult) holding the reduced model, the Hankel singular
 *         values kept, and the error bound. With `MatchDC` the bound is the same sum, given for
 *         information.
 *
 * @par Errors
 * - `non_finite_model`: an entry of the model is not finite.
 * - `invalid_sample_time`: `sys.Ts` is negative or not finite.
 * - `not_converged`: the model is not stable, or its Schur reduction or the SVD did not converge.
 * - `singular`: the Hankel singular value of a state the method needs is lost to the roundoff of the
 *   largest (one of the first `NR` for `Truncate`, any of them for `MatchDC`), or `MatchDC` finds no
 *   steady state for the eliminated states.
 *
 * @par Algorithm
 * With @f$ L_c, L_o, U, \Sigma, V @f$ as in `design::balanced_realization` and the subscript 1 for the
 * leading `NR` singular values and vectors, `Truncate` projects with
 * @f$ T_1 = L_c V_1 \Sigma_1^{-1/2} @f$ and @f$ \Sigma_1^{-1/2} U_1^\top L_o^\top @f$ (square-root
 * truncation), and so never divides by a small discarded σ. `MatchDC` forms the whole balanced
 * realization and eliminates its trailing states with the equations of `design::eliminate_states`.
 *
 * @see design::balanced_realization(), design::eliminate_states(), design::hankel_singular_values()
 * @see "Singular perturbation approximation of balanced systems" (Liu & Anderson, 1989)
 * @see "Truncated balanced realization of a stable non-minimal state-space system" (Tombs & Postlethwaite, 1987)
 * @see "All optimal Hankel-norm approximations…" (Glover, 1984), Int. J. Control 39(6)
 */
template<
    size_t NR,
    size_t NX,
    size_t NU,
    size_t NY,
    size_t NW = 0,
    size_t NV = 0,
    typename T = double>
constexpr BalancedReductionResult<NR, NU, NY, T, NW, NV> balanced_reduction(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    ModelReductionMethod                     method = ModelReductionMethod::Truncate
) {
    static_assert(NR > 0 && NR <= NX, "balanced_reduction: require 0 < NR <= NX");
    using Result = BalancedReductionResult<NR, NU, NY, T, NW, NV>;

    const auto factors = detail::square_root_balance_factors(sys);
    if (factors.status != DesignStatus::ok) {
        return detail::refused<Result>(factors.status);
    }
    const size_t needed = (method == ModelReductionMethod::Truncate) ? NR : NX;
    if (factors.rank < needed) {
        return detail::refused<Result>(DesignStatus::singular);
    }

    Result out{};
    for (size_t i = 0; i < NR; ++i) {
        out.sigma_kept(i) = factors.sigma(i);
    }
    out.error_bound = detail::discarded_error_bound(factors.sigma, NR);

    if (method == ModelReductionMethod::Truncate) {
        out.reduced = detail::project_balanced(sys, detail::make_balancing_transforms<NR>(factors));
        return detail::set_status(out, DesignStatus::ok);
    }
    const auto red = detail::residualize_states<NR>(detail::project_balanced(sys, detail::make_balancing_transforms<NX>(factors)));
    if (!red) {
        return detail::set_status(out, DesignStatus::singular);
    }
    out.reduced = *red;
    return detail::set_status(out, DesignStatus::ok);
}

/**
 * @brief Eliminates the listed states of a model and keeps the others as they are.
 *
 * Eliminates chosen states of a model, such as a motor's fast electrical pole, and keeps the others
 * physical. The kept states stay in the model's own coordinates and their original order, so the
 * reduced model still fits the sensors, weights, and observers written for them.
 *
 * List the states to eliminate as template arguments, by their indices from 0:
 * `design::eliminate_states<0, 2>(sys)`. An index past the model's states, one listed twice, or a list
 * that keeps no state does not compile.
 *
 * `method` says how:
 * - `ModelReductionMethod::MatchDC`, the default, holds them at their steady state, so the DC gain
 *   stays exact.
 * - `ModelReductionMethod::Truncate` drops them with their rows and columns.
 *
 * The approximation is good when the eliminated states are stable and much faster than the kept ones.
 * That is your judgment: it is not checked. `design::balanced_reduction` picks the states by Hankel
 * singular value instead.
 *
 * @code
 * // A DC motor, x = [current, speed], u = voltage, y = speed: eliminate the fast electrical pole
 * constexpr StateSpace motor{.A = {{-200.0, -2.0}, {50.0, -1.0}}, .B = {{100.0}, {0.0}}, .C = {{0.0, 1.0}}};
 * constexpr auto       kSpeed = design::eliminate_states<0>(motor); // one state, the speed, same DC gain
 * static_assert(kSpeed.has_value());
 * @endcode
 *
 * @tparam Elim Indices of the states to eliminate, counted from 0: each below `NX` and listed once,
 *              with at least one state kept. Any other list does not compile.
 *
 * @note Compare with MATLAB®'s `modred(sys, elim, 'MatchDC'|'Truncate')`; MATLAB® indices are 1-based.
 *
 * @param sys    Model to reduce, continuous or discrete.
 * @param method How the states are eliminated: `MatchDC` (default) or `Truncate`.
 * @return The reduced model as a `StateSpace`, or an empty optional when `MatchDC` finds no steady
 *         state for the eliminated states (an integrator is among them), or when `sys.Ts` is negative
 *         or not finite under `MatchDC`. `Truncate` always returns a model.
 *
 * @par Algorithm
 * With @f$ x_1 @f$ kept and @f$ x_2 @f$ eliminated, `MatchDC` sets @f$ \dot x_2 = 0 @f$ and
 * substitutes the solution for @f$ x_2 @f$ (singular perturbation):
 * @f[ A_r = A_{11} - A_{12} A_{22}^{-1} A_{21},\quad B_r = B_1 - A_{12} A_{22}^{-1} B_2, @f]
 * @f[ C_r = C_1 - C_2 A_{22}^{-1} A_{21},\quad D_r = D - C_2 A_{22}^{-1} B_2. @f]
 * A discrete model sets @f$ x_2^+ = x_2 @f$, which puts @f$ (I - A_{22})^{-1} @f$ in place of
 * @f$ -A_{22}^{-1} @f$. The noise input `G` is reduced as `B` is.
 *
 * @see design::balanced_reduction()
 * @see "Singular Perturbation Methods in Control: Analysis and Design" (Kokotović, Khalil & O'Reilly, 1986)
 */
template<size_t... Elim, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
    requires(detail::valid_elimination<NX, Elim...>())
[[nodiscard]] constexpr damp::optional<StateSpace<NX - sizeof...(Elim), NU, NY, T, NW, NV>> eliminate_states(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    ModelReductionMethod                     method = ModelReductionMethod::MatchDC
) {
    constexpr size_t NR = NX - sizeof...(Elim);
    const auto       reordered = detail::permute_states(sys, detail::kept_then_eliminated<NX, Elim...>());
    if (method == ModelReductionMethod::Truncate) {
        return detail::truncate_states<NR>(reordered);
    }
    return detail::residualize_states<NR>(reordered);
}

} // namespace design
} // namespace damp
