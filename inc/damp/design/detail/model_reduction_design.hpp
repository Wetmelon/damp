// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/model_reduction.hpp"

/**
 * @file model_reduction_design.hpp
 * @brief The kernels behind design::balanced_realization, design::balanced_reduction, and
 *        design::eliminate_states: a partitioned model truncated or held at its steady state, the order
 *        that puts the kept states first, and the square-root balance with its transforms and error bound
 */

#include "damp/backend.hpp"
#include "damp/design/lyapunov.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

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
template<size_t NR, StateSpaceModel Sys>
[[nodiscard]] constexpr detail::resized_model<Sys, NR>
truncate_states(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    constexpr size_t NW = Sys::process_noises;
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
        return detail::resized_model<Sys, NR>{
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
template<size_t NR, StateSpaceModel Sys>
[[nodiscard]] constexpr damp::optional<detail::resized_model<Sys, NR>>
residualize_states(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    constexpr size_t NW = Sys::process_noises;
    using T = Sys::scalar;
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
            return detail::resized_model<Sys, NR>{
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
template<StateSpaceModel Sys>
[[nodiscard]] constexpr Sys
permute_states(const Sys& sys, const damp::array<size_t, Sys::states>& order) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NW = Sys::process_noises;
    using T = Sys::scalar;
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

template<StateSpaceModel Sys>
[[nodiscard]] constexpr SquareRootBalance<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar>
square_root_balance_factors(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    SquareRootBalance<NX, NU, NY, T> out{};
    static_assert(NX > 0, "square_root_balance_factors requires NX > 0");
    if (!finite_model(sys)) {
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
template<size_t NR, StateSpaceModel Sys>
[[nodiscard]] constexpr detail::resized_model<Sys, NR>
project_balanced(const Sys& sys, const BalancingTransforms<NR, Sys::states, typename Sys::scalar>& tf) {
    constexpr size_t               NW = Sys::process_noises;
    detail::resized_model<Sys, NR> out{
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
} // namespace design
} // namespace damp
