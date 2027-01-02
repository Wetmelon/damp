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
 * @see "Principal Component Analysis in Linear Systems" (Moore, 1981), IEEE Trans. Autom. Control 26(1),
 *      https://doi.org/10.1109/TAC.1981.1102568
 * @see "All optimal Hankel-norm approximations of linear multivariable systems and their L∞-error bounds" (Glover, 1984),
 *      Int. J. Control 39(6)
 * @see "Approximation of Large-Scale Dynamical Systems" (Antoulas, 2005)
 */

#include "damp/backend.hpp"
#include "damp/design/detail/model_reduction_design.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/matrix/matrix.hpp"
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
 * @tparam Sys The model's type, a `StateSpace`, as `BalancedRealizationResult<StateSpace<2, 1, 1>>` for two states, one input, and one output
 *
 * @note Compare with MATLAB®'s `[sysb, g] = balreal(sys)`.
 * @see balanced_realization(), hankel_singular_values(), balanced_reduction(), eliminate_states()
 */
template<StateSpaceModel Sys>
struct [[nodiscard]] BalancedRealizationResult {
    Sys                                                    balanced{};                          ///< The model in balanced coordinates
    ColVec<Sys::states, typename Sys::scalar>              sigma{};                             ///< Hankel singular values σ, in descending order
    Matrix<Sys::states, Sys::states, typename Sys::scalar> transform{};                         ///< Balancing transform T: x = T·x_b, with x the original state and x_b the balanced one
    bool                                                   success{false};                      ///< status == DesignStatus::ok
    DesignStatus                                           status{DesignStatus::not_converged}; ///< ok, or why the realization is refused

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same realization in the scalar @p U. */
    template<typename U>
    constexpr BalancedRealizationResult<detail::model_as<Sys, U>> as() const {
        return detail::convert<typename Sys::scalar, U>(*this);
    }
};

/**
 * @brief Holds a reduced-order model from balanced truncation or residualization, and its error bound.
 *
 * @code
 * struct Reduced {
 *     design::BalancedReductionResult<2, StateSpace<3, 1, 1>> plant{}; // a plant of three states, on two
 * };
 * @endcode
 *
 * @tparam NR  Number of states kept
 * @tparam Sys The type of the model that was reduced, a `StateSpace`
 *
 * @note Compare with MATLAB®'s `balred` output.
 * @see balanced_reduction(), BalancedRealizationResult
 */
template<size_t NR, StateSpaceModel Sys>
struct [[nodiscard]] BalancedReductionResult {
    detail::resized_model<Sys, NR>   reduced{};                           ///< Reduced-order model
    ColVec<NR, typename Sys::scalar> sigma_kept{};                        ///< Hankel singular values of the states kept, in descending order
    typename Sys::scalar             error_bound{};                       ///< Twice the sum of the discarded σ: with Truncate, a bound on the largest gain error over frequency, ‖G − G_r‖∞
    bool                             success{false};                      ///< status == DesignStatus::ok
    DesignStatus                     status{DesignStatus::not_converged}; ///< ok, or why the reduction is refused

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same reduced model in the scalar @p U. */
    template<typename U>
    constexpr BalancedReductionResult<NR, detail::model_as<Sys, U>> as() const {
        return detail::convert<typename Sys::scalar, U>(*this);
    }
};

/**
 * @brief Transforms a stable model to balanced coordinates, its states in order of their Hankel
 *        singular values.
 *
 * Transforms a stable model to balanced coordinates, where each state is as controllable as it is
 * observable. There both Gramians equal the same diagonal matrix @f$ \mathrm{diag}(\sigma) @f$ of the
 * Hankel singular values, in descending order. A state with a small @f$\sigma@f$ carries little from input to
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
template<StateSpaceModel Sys>
constexpr BalancedRealizationResult<Sys>
balanced_realization(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    using Result = BalancedRealizationResult<Sys>;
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
template<StateSpaceModel Sys>
[[nodiscard]] constexpr damp::optional<ColVec<Sys::states, typename Sys::scalar>>
hankel_singular_values(const Sys& sys) {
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
 * is balanced, which orders its states by descending Hankel singular value @f$\sigma@f$, and the states after the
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
 * @tparam NR Number of states kept, from 1 to the model's own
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
template<size_t NR, StateSpaceModel Sys>
constexpr BalancedReductionResult<NR, Sys> balanced_reduction(
    const Sys&           sys,
    ModelReductionMethod method = ModelReductionMethod::Truncate
) {
    constexpr size_t NX = Sys::states;
    static_assert(NR > 0 && NR <= NX, "balanced_reduction: require 0 < NR <= NX");
    using Result = BalancedReductionResult<NR, Sys>;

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
 * @tparam Elim Indices of the states to eliminate, counted from 0: each one the model has, listed once,
 *              with at least one state kept. Any other list does not compile.
 *
 * @note Compare with MATLAB®'s `modred(sys, elim, 'MatchDC'|'Truncate')`; MATLAB® indices are 1-based.
 *
 * @param sys    Model to reduce, continuous or discrete.
 * @param method How the states are eliminated: `MatchDC` (default) or `Truncate`.
 * @return The reduced model, a `StateSpace` in an optional. It is empty when `MatchDC` finds no steady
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
template<size_t... Elim, StateSpaceModel Sys>
    requires(detail::valid_elimination<Sys::states, Elim...>())
[[nodiscard]] constexpr damp::optional<detail::resized_model<Sys, Sys::states - sizeof...(Elim)>> eliminate_states(
    const Sys&           sys,
    ModelReductionMethod method = ModelReductionMethod::MatchDC
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NR = NX - sizeof...(Elim);
    const auto       reordered = detail::permute_states(sys, detail::kept_then_eliminated<NX, Elim...>());
    if (method == ModelReductionMethod::Truncate) {
        return detail::truncate_states<NR>(reordered);
    }
    return detail::residualize_states<NR>(reordered);
}

} // namespace design
} // namespace damp
