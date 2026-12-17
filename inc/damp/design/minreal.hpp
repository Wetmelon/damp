// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file minreal.hpp
 * @brief Minimal realization: removes the uncontrollable and unobservable modes of a model
 *
 * Removes dynamics that do not appear in the input–output map by projecting
 * onto the controllable-and-observable (Kalman) subspace. Continuous and
 * discrete SISO/MIMO @c StateSpace models are supported. This is structural
 * pole–zero cancellation / Kalman reduction — not balanced truncation
 * (balanced_reduction / eliminate_states).
 *
 * Algorithm (fixed-size, stack-only):
 * 1. Controllable subspace of @f$ (A, B) @f$ by the block-Arnoldi staircase
 *    (stability::detail::controllable_subspace): each stair adds the new directions
 *    of @f$ A @f$ applied to the previous one, tested against the relative tolerance.
 * 2. Orthogonal change of basis that places that subspace first; form the
 *    controllable subsystem @f$ (A_c, B_c, C_c) @f$.
 * 3. Observable subspace of @f$ (A_c, C_c) @f$: the same staircase on the dual
 *    @f$ (A_c^\top, C_c^\top) @f$.
 * 4. Project @f$ (A,B,C,D) @f$ onto that CO subspace. The I/O map is preserved;
 *    eliminated modes do not contribute to @f$ C(sI-A)^{-1}B + D @f$.
 *
 * The rank of the Krylov matrices @f$ [B, AB, \dots] @f$ would answer 1 and 3 in exact
 * arithmetic, but their columns align with the dominant mode and the matrices lose
 * rank numerically from about ten states, or sooner for modes spread over decades,
 * which dropped genuine modes. The staircase tests each stair on its own.
 *
 * The reduced model is returned both as a typed extract (when the order is
 * known at compile time) and embedded in the original state dimension (leading
 * principal block = minimal realization; trailing states zero).
 *
 * Example: drop an uncontrollable mode
 * @code
 * #include "damp/design/minreal.hpp"
 * using namespace damp;
 *
 * // A = diag(-1, -2), only the first state is driven; both appear in C
 * constexpr StateSpace<2, 1, 1> sys{
 *     .A = Matrix{{-1.0, 0.0}, {0.0, -2.0}},
 *     .B = Matrix{{1.0}, {0.0}},
 *     .C = Matrix{{1.0, 1.0}},
 * };
 * constexpr auto mr = design::minreal(sys);
 * static_assert(mr.success);
 * static_assert(mr.order == 1);           // second mode cancelled
 * constexpr auto red = mr.extract<1>();   // StateSpace<1,1,1>
 * static_assert(red.has_value());
 * @endcode
 *
 * @note Compare with MATLAB®'s minreal(sys).
 * @see balanced_realization(), balanced_reduction() for Hankel-based order reduction; eliminate_states() to eliminate chosen states
 * @see stability::controllability_matrix(), stability::observability_matrix()
 * @see Kailath, "Linear Systems" (1980), §6.4 (Kalman decomposition)
 * @see Chen, "Linear System Theory and Design" (3rd ed.), §6.4–6.5
 */


#include "damp/backend.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/realization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

/**
 * @brief Holds a minimal realization: the reduced model, its order, and the number of states removed.
 *
 * `system` keeps the original state dimension. The leading `order` × `order` block of `A`, and the
 * matching rows of `B` and columns of `C`, are the minimal realization, and the states after them are
 * zero. @ref extract gives the model at its own size.
 *
 * @note Compare with MATLAB®'s minreal(sys) output (reduced @c ss).
 * @see minreal()
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
struct [[nodiscard]] MinimalRealizationResult {
    StateSpace<NX, NU, NY, T, NW, NV> system{};                            ///< The reduced model in its leading `order` states, zero in the others
    size_t                            order{0};                            ///< Number of states kept: the dimension of the controllable and observable subspace
    size_t                            eliminated{0};                       ///< Number of states removed, NX − order
    bool                              success{false};                      ///< status == DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< ok, or why the reduction is refused

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same reduced model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr MinimalRealizationResult<NX, NU, NY, U, NW, NV> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief Returns the reduced model at its own size, a `StateSpace` of @p NR states.
     *
     * @tparam NR Expected order, the same as `order`
     * @return The reduced model, or an empty optional when the reduction failed or `order` is not NR
     */
    template<size_t NR>
    [[nodiscard]] constexpr damp::optional<StateSpace<NR, NU, NY, T, NW, NV>> extract() const {
        static_assert(NR > 0 && NR <= NX, "minreal extract: require 0 < NR <= NX");
        if (!success || order != NR) {
            return damp::nullopt;
        }
        if constexpr (NR == NX) {
            return system;
        } else {
            StateSpace<NR, NU, NY, T, NW, NV> out{};
            for (size_t i = 0; i < NR; ++i) {
                for (size_t j = 0; j < NR; ++j) {
                    out.A(i, j) = system.A(i, j);
                }
                for (size_t j = 0; j < NU; ++j) {
                    out.B(i, j) = system.B(i, j);
                }
            }
            for (size_t i = 0; i < NY; ++i) {
                for (size_t j = 0; j < NR; ++j) {
                    out.C(i, j) = system.C(i, j);
                }
                for (size_t j = 0; j < NU; ++j) {
                    out.D(i, j) = system.D(i, j);
                }
            }
            if constexpr (NW > 0) {
                for (size_t i = 0; i < NR; ++i) {
                    for (size_t j = 0; j < NW; ++j) {
                        out.G(i, j) = system.G(i, j);
                    }
                }
            }
            out.H = system.H;
            out.Ts = system.Ts;
            return out;
        }
    }
};

namespace detail {

/** @brief Y = M(:, 0:ncols)' * X  (left-multiply by basis columns transpose). */
template<size_t N, size_t C, typename T>
[[nodiscard]] constexpr Matrix<N, C, T> mul_basis_cols_t(
    const Matrix<N, N, T>& basis,
    size_t                 ncols,
    const Matrix<N, C, T>& X
) {
    Matrix<N, C, T> Y{};
    const size_t    nc = (ncols < N) ? ncols : N;
    for (size_t j = 0; j < C; ++j) {
        for (size_t i = 0; i < nc; ++i) {
            T sum = T{0};
            for (size_t k = 0; k < N; ++k) {
                sum += basis(k, i) * X(k, j);
            }
            Y(i, j) = sum;
        }
    }
    return Y;
}

/** @brief S = T(:,0:n)' * A * T(:,0:n) stored in the leading n×n of an N×N matrix. */
template<size_t N, typename T>
[[nodiscard]] constexpr Matrix<N, N, T> restrict_A(
    const Matrix<N, N, T>& A,
    const Matrix<N, N, T>& Tbasis,
    size_t                 n
) {
    Matrix<N, N, T> out{};
    if (n == 0) {
        return out;
    }
    // W = A * T(:,0:n)
    Matrix<N, N, T> W{};
    for (size_t j = 0; j < n; ++j) {
        for (size_t i = 0; i < N; ++i) {
            T sum = T{0};
            for (size_t k = 0; k < N; ++k) {
                sum += A(i, k) * Tbasis(k, j);
            }
            W(i, j) = sum;
        }
    }
    // out(i,j) = Tcol_i · Wcol_j
    for (size_t j = 0; j < n; ++j) {
        for (size_t i = 0; i < n; ++i) {
            T sum = T{0};
            for (size_t k = 0; k < N; ++k) {
                sum += Tbasis(k, i) * W(k, j);
            }
            out(i, j) = sum;
        }
    }
    return out;
}

/**
 * @brief [B G], each block divided by its Frobenius norm (when nonzero): the inputs the
 *        controllable staircase runs on. Scaling a block leaves its range unchanged.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr Matrix<NX, NU + NW, T> input_blocks(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    if constexpr (NW == 0) {
        return sys.B;
    } else {
        const T                b_norm = sys.B.norm();
        const T                g_norm = sys.G.norm();
        const T                b_scale = (b_norm > T{0}) ? T{1} / b_norm : T{1};
        const T                g_scale = (g_norm > T{0}) ? T{1} / g_norm : T{1};
        Matrix<NX, NU + NW, T> out{};
        for (size_t r = 0; r < NX; ++r) {
            for (size_t c = 0; c < NU; ++c) {
                out(r, c) = sys.B(r, c) * b_scale;
            }
            for (size_t c = 0; c < NW; ++c) {
                out(r, NU + c) = sys.G(r, c) * g_scale;
            }
        }
        return out;
    }
}

/** @brief C_r = C * T(:,0:n) stored in the leading columns of NY×N. */
template<size_t NY, size_t N, typename T>
[[nodiscard]] constexpr Matrix<NY, N, T> restrict_C(
    const Matrix<NY, N, T>& C,
    const Matrix<N, N, T>&  Tbasis,
    size_t                  n
) {
    Matrix<NY, N, T> out{};
    for (size_t j = 0; j < n; ++j) {
        for (size_t i = 0; i < NY; ++i) {
            T sum = T{0};
            for (size_t k = 0; k < N; ++k) {
                sum += C(i, k) * Tbasis(k, j);
            }
            out(i, j) = sum;
        }
    }
    return out;
}

} // namespace detail

/**
 * @brief Removes the uncontrollable and unobservable modes of a model.
 *
 * Reduces a model to a minimal realization, without the modes that its inputs cannot move or its
 * outputs do not show. The transfer function @f$ C(sI-A)^{-1}B + D @f$ does not change, because a
 * removed mode contributes nothing to it. Continuous and discrete models, SISO and MIMO, reduce in the
 * same way.
 *
 * The order is known only once the design has run, so the result's `system` keeps the original state
 * dimension and holds the reduced model in its leading `order` states. `extract<NR>()` returns it as a
 * `StateSpace` of `NR` states, or an empty optional when `NR` is not the order. A model that is already
 * minimal comes back unchanged. Otherwise the new states are combinations of the original ones.
 *
 * @code
 * // Only the first state is driven, so the second one is removed
 * constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0}, {0.0}}, .C = {{1.0, 1.0}}};
 * constexpr auto kMinimal = design::minreal(sys);
 * static_assert(kMinimal.success && kMinimal.order == 1);
 * constexpr auto kReduced = kMinimal.extract<1>(); // an optional<StateSpace<1, 1, 1>>
 * @endcode
 *
 * The answer does not depend on the units of the states. A mode reached only through couplings at or
 * below `tol`, relative to the fastest rate @f$ \|A\|_\infty @f$ of the balanced model, counts as
 * uncontrollable or unobservable. When the model has noise inputs `G`, a state that only the process
 * noise drives is kept, such as the disturbance state of an offset-free design.
 *
 * This is not balanced truncation. `design::balanced_reduction` removes modes that are controllable and
 * observable but carry little, and `design::eliminate_states` removes the states you name.
 *
 * @note Compare with MATLAB®'s minreal(sys, tol).
 *
 * @param sys Model to reduce, continuous or discrete.
 * @param tol Relative tolerance below which a coupling counts as none, > 0 (default √ε of the scalar
 *            type, as in MATLAB®'s minreal).
 * @return Minimal realization (@ref MinimalRealizationResult) holding the reduced model, its order, and
 *         the number of states removed.
 *
 * @par Errors
 * - `bad_weights`: an entry of the model is not finite.
 * - `not_converged`: a singular value decomposition did not converge.
 *
 * @par Algorithm
 * The model is projected onto its controllable and observable subspace. The controllable part comes
 * from a block-Arnoldi staircase on @f$ (A, B) @f$. Stair 0 is the range of @f$ B @f$. Each later
 * stair is @f$ A / \|A\|_\infty @f$ applied to the directions the last one added, less what the basis
 * already holds (classical Gram–Schmidt, run twice). An SVD of the stair sets its rank: the left
 * singular vectors whose singular values exceed `tol` (for stair 0, `tol` times the largest) join the
 * orthonormal basis, and the staircase stops at a stair that adds none. The same staircase on the dual
 * @f$ (A_c^\top, C_c^\top) @f$ of the controllable part gives its observable subspace.
 *
 * The rank of the Krylov matrix @f$ [B, AB, \dots] @f$ answers the same question in exact arithmetic,
 * but its columns align with the dominant mode. It loses rank numerically from about ten states, or
 * sooner for modes spread over decades. The staircase tests each stair on its own.
 *
 * The states are balanced first by powers of two, @f$ D^{-1}AD,\; D^{-1}B,\; CD @f$, which is exact in
 * floating point. Without it, a pressure in Pa beside a position in m couples through entries a factor
 * of @f$ 10^{13} @f$ apart, and that coupling reads as a cancellation. With noise inputs the staircase
 * runs on @f$ [B\;\;G] @f$, each block scaled to unit norm, so that a large noise gain cannot hide a
 * small input.
 *
 * @see design::balanced_reduction(), design::eliminate_states(), design::minreal_zpk()
 * @see stability::is_controllable(), stability::is_observable()
 * @see "The Generalized Eigenstructure Problem in Linear System Theory" (Van Dooren, 1981), IEEE TAC 26(1)
 * @see "Linear Systems" (Kailath, 1980), §6.4: the Kalman decomposition
 * @see "Linear System Theory and Design" (Chen, 3rd ed.), §6.4–6.5
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
[[nodiscard]] constexpr MinimalRealizationResult<NX, NU, NY, T, NW, NV>
minreal(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T tol = damp::sqrt(eps<T>())) {
    using Result = MinimalRealizationResult<NX, NU, NY, T, NW, NV>;
    if constexpr (NX == 0) {
        Result out{.system = sys};
        return detail::set_status(out, DesignStatus::ok);
    }
    const auto finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(sys.A, finite) || !mat::all_of(sys.B, finite) || !mat::all_of(sys.C, finite) || !mat::all_of(sys.D, finite)
        || !mat::all_of(sys.G, finite) || !mat::all_of(sys.H, finite)) {
        return detail::refused<Result>(DesignStatus::bad_weights);
    }

    // --- Balance the states: the staircases and the projection run on D⁻¹AD, D⁻¹B, CD, D⁻¹G --
    const StateSpace<NX, NU, NY, T, NW, NV> bal = balance_states(sys).sys;

    // --- Controllable subspace (staircase) of (A, [B G]) ------------------------
    const auto cs = stability::detail::controllable_subspace(bal.A, detail::input_blocks(bal), tol);
    if (!cs.converged) {
        return detail::refused<Result>(DesignStatus::not_converged);
    }
    const size_t             nc = cs.dim;
    const Matrix<NX, NX, T>& Uc = cs.basis; // leading nc columns: orthonormal basis

    if (nc == 0) {
        // No controllable dynamics: I/O is pure feedthrough.
        Result out{.system = StateSpace<NX, NU, NY, T, NW, NV>{.D = sys.D, .H = sys.H, .Ts = sys.Ts}, .eliminated = NX};
        return detail::set_status(out, DesignStatus::ok);
    }

    // --- Observable subspace of the controllable subsystem ------------------
    // (Ac, Cc) = (Ucᵀ A Uc, C Uc) in the leading nc coordinates; the dual staircase on
    // (Acᵀ, Ccᵀ) stays inside them because the padding is zero.
    const Matrix<NX, NX, T> Ac_pad = detail::restrict_A(bal.A, Uc, nc);
    const Matrix<NY, NX, T> Cc_pad = detail::restrict_C(bal.C, Uc, nc);
    const auto              os = stability::detail::controllable_subspace(
        Matrix<NX, NX, T>(Ac_pad.transpose()), Matrix<NX, NY, T>(Cc_pad.transpose()), tol
    );
    if (!os.converged) {
        return detail::refused<Result>(DesignStatus::not_converged);
    }
    const size_t             no = os.dim;
    const Matrix<NX, NX, T>& Vo = os.basis;

    if (no == 0) {
        Result out{.system = StateSpace<NX, NU, NY, T, NW, NV>{.D = sys.D, .H = sys.H, .Ts = sys.Ts}, .eliminated = NX};
        return detail::set_status(out, DesignStatus::ok);
    }

    // Already minimal: return the original realization unchanged (identity basis).
    if (nc == NX && no == NX) {
        Result out{.system = sys, .order = NX};
        return detail::set_status(out, DesignStatus::ok);
    }

    // CO basis in original coordinates: T = Uc * Vo(:, 0:no)
    // (Vo's significant right vectors live in the controllable coordinates.)
    Matrix<NX, NX, T> Tbasis{};
    for (size_t j = 0; j < no; ++j) {
        for (size_t i = 0; i < NX; ++i) {
            T sum = T{0};
            for (size_t k = 0; k < NX; ++k) {
                sum += Uc(i, k) * Vo(k, j);
            }
            Tbasis(i, j) = sum;
        }
    }

    // Project the balanced model: Ar = T' A T, Br = T' B, Cr = C T (leading no block)
    Result out{
        .system = StateSpace<NX, NU, NY, T, NW, NV>{
            .A = detail::restrict_A(bal.A, Tbasis, no),
            .B = detail::mul_basis_cols_t(Tbasis, no, bal.B),
            .C = detail::restrict_C(bal.C, Tbasis, no),
            .D = sys.D,
            .H = sys.H,
            .Ts = sys.Ts,
        },
        .order = no,
        .eliminated = NX - no,
    };
    if constexpr (NW > 0) {
        out.system.G = detail::mul_basis_cols_t(Tbasis, no, bal.G);
    }
    return detail::set_status(out, DesignStatus::ok);
}

} // namespace design
} // namespace damp
