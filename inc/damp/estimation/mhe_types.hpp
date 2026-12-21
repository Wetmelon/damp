// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mhe_types.hpp
 * @brief The types of an MHE design: the window's factor, the limits (MHELimits), the arrival cost
 *        (RecursiveArrival), and what the design hands its runtime (MHEResult)
 *
 * The design is design::mhe and the runtime MHE (mhe.hpp), over detail/mhe_design.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/qp.hpp"           // IWYU pragma: export
#include "damp/design/state_limits.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/mhe_shape.hpp"       // IWYU pragma: export
#include "damp/estimation/sqrt_covariance.hpp" // IWYU pragma: export
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {

namespace detail {

/** @brief Which of the MHE's optional members an Off stands in for (Off, maybe). */
enum class MheSlot : uint8_t {
    mhe_point,          ///< MHEResult::operating_point and MHE's (a design about no point)
    mhe_start_absolute, ///< MHEResult::start_absolute (a design about no point, whose start nothing moves)
    mhe_hessian,        ///< MHE's Hessian (the default solver, which runs on the factor of its blocks)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::MheSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {

namespace detail {

/**
 * @brief The factor of the window's Hessian, what of it no tick changes: H = G Gᵀ, eliminated from
 *        the newest window state back to the first
 *
 * H is block tridiagonal: W, AᵀWA, and the readings' weight on the diagonal, −AᵀW beside it, W = 2Q⁻¹.
 * Eliminating the newest state first leaves on state k the weight W of its own prior and Πₖ, what the
 * readings from k on say of it:
 * @f[
 *   \Pi_{N_H} = V_{N_H}, \quad S_k = W + \Pi_k = L_k L_k^\top, \quad F_k = L_k^{-1} W A, \quad
 *   \Pi_{k-1} = V_{k-1} + (L_k^{-1} \Pi_k A)^\top F_k ,
 * @f]
 * Vₖ = 2CᵀR⁻¹C on the readings of state k that have arrived. G is block bidiagonal, Lₖ on its
 * diagonal and −Fₖᵀ above it. The first state's prior is the arrival's, so its block is the factor of
 * Mₐ + Π, the one block that an arrival weight or a window that grows changes (WindowSolve). Every
 * Πₖ is the same whichever state is the first, so they are formed once, in the design's scalar.
 *
 * What it guards against. AᵀWA − FᵀF, the elimination as it is usually written, leaves Π's digits in
 * the rounding of W where Q⁻¹ is far above R⁻¹, and a window of a few samples then did not factor in
 * float. With W − W S⁻¹W = ΠS⁻¹W it is the product above, which cancels nothing, and the block formed
 * at run time is a sum of two information matrices.
 *
 * @see "The optimum linear smoother as a combination of two optimum linear filters" (Fraser & Potter,
 *      1969), IEEE TAC 14(4): the backward filter in information form, whose matrix Πₖ is
 */
template<size_t N, size_t NH, typename T>
struct WindowFactor {
    damp::array<HessianFactor<N, T>, NH> later{};       ///< Lₖ of window states k = 1 … NH, at k − 1
    damp::array<Matrix<N, N, T>, NH>     step{};        ///< Fₖ of window states k = 1 … NH, at k − 1
    damp::array<Matrix<N, N, T>, NH + 1> information{}; ///< Πₖ, what the readings of states k … NH say of state k
    T                                    slack{1};      ///< The reciprocal of the slack's pivot, 1/√(2ρ_ε·scale_slack²) (unused without a StateLimits)

    /** @brief The factor in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr WindowFactor<N, NH, U> as() const {
        return convert<T, U>(*this);
    }
};

/**
 * @brief The substitutions of a window solve, what gi_iterate() asks of a factor of H: on the
 *        WindowFactor and the block of the first window state with a sample. The states before it are
 *        in no reading and on no limit, and come out 0.
 */
template<size_t N, size_t NH, size_t NZ1, typename T>
struct WindowSolve {
    const WindowFactor<N, NH, T>& window; ///< The blocks no tick changes
    const HessianFactor<N, T>&    start;  ///< The factor of Mₐ + Π, the first state's block
    size_t                        first;  ///< The first window state with a sample, ≤ NH

    static constexpr size_t NV = N * (NH + 1);
    static_assert(NZ1 >= NV && NZ1 <= NV + 1, "The window states, then at most one slack.");

    /** @brief G⁻¹·@p rhs: the states from the newest back to the first. */
    constexpr ColVec<NZ1, T> forward(const ColVec<NZ1, T>& rhs) const {
        ColVec<NZ1, T> out{};
        ColVec<N, T>   part = block(rhs, NH);
        for (size_t k = NH; k > first; --k) {
            const ColVec<N, T> y = window.later[k - 1].forward(part);
            put(out, k, y);
            part = block(rhs, k - 1);
            for (size_t r = 0; r < N; ++r) { // + Fₖᵀ·y
                for (size_t c = 0; c < N; ++c) {
                    part(c) += window.step[k - 1](r, c) * y(r);
                }
            }
        }
        put(out, first, start.forward(part));
        if constexpr (NZ1 > NV) {
            out(NV) = rhs(NV) * window.slack;
        }
        return out;
    }

    /** @brief G⁻ᵀ·@p rhs: the first state, then each from the one before it. */
    constexpr ColVec<NZ1, T> backward(const ColVec<NZ1, T>& rhs) const {
        ColVec<NZ1, T> out{};
        ColVec<N, T>   x = start.backward(block(rhs, first));
        put(out, first, x);
        for (size_t k = first + 1; k <= NH; ++k) {
            x = window.later[k - 1].backward(ColVec<N, T>(block(rhs, k) + (window.step[k - 1] * x)));
            put(out, k, x);
        }
        if constexpr (NZ1 > NV) {
            out(NV) = rhs(NV) * window.slack;
        }
        return out;
    }

private:
    /** @brief Window state @p k's entries of @p z. */
    static constexpr ColVec<N, T> block(const ColVec<NZ1, T>& z, size_t k) {
        ColVec<N, T> out{unfilled};
        for (size_t i = 0; i < N; ++i) {
            out(i) = z((k * N) + i);
        }
        return out;
    }

    /** @brief Window state @p k's entries of @p z, set to @p v. */
    static constexpr void put(ColVec<NZ1, T>& z, size_t k, const ColVec<N, T>& v) {
        for (size_t i = 0; i < N; ++i) {
            z((k * N) + i) = v(i);
        }
    }
};

/** @brief Vₖ = 2CᵀR⁻¹C on the readings of window state @p k that have arrived: all of them but on the last states, whose late readings are still on their way. */
template<typename Result, size_t N = Result::NXW, typename T = Result::scalar>
constexpr Matrix<N, N, T> mhe_readings_weight(const Result& art, size_t k) {
    auto arrived = art.C;
    for (size_t i = 0; i < Result::shape.ny; ++i) {
        for (size_t c = 0; c < N; ++c) {
            arrived(i, c) = (k + art.reading_lag[i] <= Result::shape.nh) ? arrived(i, c) : T{0}; // R couples no two readings of different lags
        }
    }
    return art.M_cy * arrived;
}

/**
 * @brief The Hessian of the window QP of design @p art (×2 for the ½zᵀHz convention) while its first
 *        sample is window state @p first (0: full), that state's prior weighted by @p Ma: block
 *        tridiagonal in the window states, then the slack's 2ρ_ε·scale_slack²
 *
 * The states before @p first couple to nothing and have no gradient, unknowns of their own that come
 * out 0. What a solver that factors H itself reads; WarmStartActiveSetSolver runs on the WindowFactor.
 */
template<typename Result, size_t N, typename T>
constexpr Matrix<Result::NZ1, Result::NZ1, T> mhe_hessian(const Result& art, const Matrix<N, N, T>& Ma, size_t first) {
    const Matrix<N, N, T>               WA = art.M_q * art.A;
    const Matrix<N, N, T>               AtWA = art.A.transpose() * WA;
    Matrix<Result::NZ1, Result::NZ1, T> H{};
    for (size_t k = 0; k <= Result::shape.nh; ++k) {
        Matrix<N, N, T> D = ((k == first) ? Ma : art.M_q) + mhe_readings_weight(art, k);
        if (k >= first && k < Result::shape.nh) {
            D += AtWA;
            mat::block<N, N>(H, k * N, (k + 1) * N) = -WA.transpose();
            mat::block<N, N>(H, (k + 1) * N, k * N) = -WA;
        }
        mat::block<N, N>(H, k * N, k * N) = D;
    }
    if constexpr (Result::NS > 0) {
        H(Result::NV, Result::NV) = T{1} / (art.window.slack * art.window.slack);
    }
    return H;
}

/**
 * @brief Whether the window factor of design @p art holds in the scalar @p U it is converted to,
 *        @p out: each block's pivots against U's precision, and the first state's block factored in U
 *
 * The runtime eliminates the window from the newest state back (WindowFactor). Its substitutions
 * carry each state's weight through Fₖ = Lₖ⁻¹WA into the state before it, so a pivot Lₖ(i,i)² far
 * below H's diagonal entry at that place, W + AᵀWA + Vₖ, is what is left of a weight the rounding of U
 * carries: U's error relative to that pivot is about ε_U·H(i,i)/Lₖ(i,i)². The test asks for
 * Lₖ(i,i)² ≥ √ε_U·H(i,i), at least half of U's digits on every block. It is measured on the
 * design's own factor, and holds the noise-free directions a G with fewer channels than states
 * leaves (weighted by 1/√ε_T, pivots near √ε_T of their diagonal) out of float, while a small Q/R
 * on every channel, whose blocks are W plus little, deploys. The first state's block, which the
 * runtime factors on each new arrival weight, must factor in U with the design's weight.
 *
 * H itself is not asked to factor in U: no tick of the default solver forms it, and its elimination
 * as written, AᵀWA − FᵀF, cancels what the runtime's product form keeps.
 */
template<typename U, typename Result, typename Deployed>
[[nodiscard]] constexpr bool mhe_factor_holds(const Result& art, const Deployed& out) {
    using T = Result::scalar;
    using Block = Matrix<Result::NXW, Result::NXW, T>;
    constexpr size_t N = Result::NXW;
    const T          tol = damp::sqrt(static_cast<T>(eps<U>()));
    const Block      AtWA = art.A.transpose() * Block(art.M_q * art.A);
    for (size_t k = 1; k <= Result::shape.nh; ++k) {
        const Block V = mhe_readings_weight(art, k);
        const auto& L = art.window.later[k - 1].L;
        const auto& inv = out.window.later[k - 1].inv_diag;
        for (size_t i = 0; i < N; ++i) {
            const T h = art.M_q(i, i) + V(i, i) + ((k < Result::shape.nh) ? AtWA(i, i) : T{0});
            if (L(i, i) * L(i, i) < tol * h || !damp::finite_positive(inv(i))) { // both finite: the design factored them
                return false;
            }
        }
    }
    using UBlock = Matrix<N, N, U>;
    return factor_hessian(UBlock(out.M_a + out.window.information[0])).has_value();
}

} // namespace detail

/** @brief The window's factor and its Hessian, under the designs' own detail: design::mhe forms them and its result holds them. */
namespace design::detail {

using ::damp::detail::factor_hessian;
using ::damp::detail::mhe_factor_holds;
using ::damp::detail::mhe_hessian;
using ::damp::detail::mhe_readings_weight;
using ::damp::detail::WindowFactor;

} // namespace design::detail

namespace design {

/**
 * @struct RecursiveArrival
 * @brief Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance
 *        step, in place of the steady-state P∞⁻¹.
 *
 * Without this option the arrival weight is P∞⁻¹, the inverse of the steady-state Kalman covariance,
 * and the QP's Hessian and its factor are constant. With it the runtime carries the arrival
 * covariance P as a lower-triangular factor S, P = S Sᵀ. P starts from the design's P∞, or from the
 * P₀ given to `MHE::reset(x0, P0)`, and takes one Kalman step each time a sample leaves the window:
 * @f[
 *   P^+ = P - P C^\top (C P C^\top + R)^{-1} C P, \qquad P \leftarrow A P^+ A^\top + Q .
 * @f]
 * The measurement update is Carlson's, on S, with the departing reading y₀. The time update is a
 * Householder triangularization of [A S, Q½], with the departing input u₀. The arrival mean moves by
 * the same gain, and the new weight is (S Sᵀ)⁻¹.
 *
 * The weight enters one block of the window Hessian's factor, n × n for the n states the window
 * estimates at each sample. A tick factors that one block, whatever the window's length, and spends
 * 2·n³ multiply-adds on the covariance step. A steady-state weight costs neither. Every loop is
 * bounded by the template sizes.
 *
 * On a linear model this is the Riccati recursion of the Kalman filter. It reads no data and
 * converges to P∞ from any P₀. Started at P∞, it gives the steady-state estimator, to rounding. The
 * option is for the time before it has converged:
 *
 * - After `reset(x0, P0)` with the uncertainty of a guess (at start-up, or after an event that moved
 *   the state by an unknown amount), the readings outweigh the guess at once. P∞⁻¹ would hold the
 *   guess as if it were known to P∞.
 * - After a reading it refuses (not finite), the covariance grows by the time update alone, and the
 *   weight loosens with it.
 *
 * A step the covariance cannot take is refused, and `MHE::last_arrival_status()` reports it:
 *
 * - A departing reading that is not finite, or that the update refuses: the prediction stands.
 * - A departing input that is not finite: the arrival stays as it was.
 * - A weight that is not finite, or whose Hessian does not factor: the previous weight stays.
 *
 * The default solver keeps its warm start through a change of the weight. Any other solver policy is
 * reset and factors the whole Hessian on its next call.
 *
 * Example: `design::mhe<8>(tank, noise, design::RecursiveArrival{})`.
 *
 * @see "Constrained State Estimation for Nonlinear Discrete-Time Systems: Stability and Moving
 *      Horizon Approximations" (Rao, Rawlings & Mayne, 2003), IEEE TAC 48(2): the arrival cost and
 *      its approximation by the filter's covariance update
 * @see "Model Predictive Control: Theory, Computation, and Design" (Rawlings, Mayne & Diehl, 2017),
 *      §4.3: the prior weighting of moving horizon estimation and its filtering update
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
 */
struct RecursiveArrival {
    using option_kind = kind::ArrivalCost; ///< Design option kind
};

/**
 * @brief Runtime limits of a moving-horizon estimator: bounds on the states its StateLimits lists, in
 *        physical units and in the order of StateLimits::states, and with a disturbance model bounds
 *        on the disturbance estimate d̂, in d's units.
 *
 * An end left out is unbounded, and a field the estimator does not have is empty. To move one limit,
 * read them all, change it, and set them, as on an MPC (`MPCLimits::state`):
 * `auto l = mhe.limits(); l.state.lower(0) = …; mhe.set_limits(l);`. The softness, the weights, and the
 * QP budget stay as designed. The limits the runtime starts with are in `MHEResult::limits`.
 *
 * The field `disturbance` bounds the load the estimate takes, as `StateFeedbackLimits::disturbance`
 * and `MPCLimits::disturbance` do, and is unbounded without a DisturbanceLimits. Those two clamp d̂
 * after the observer's update. The window instead holds the bounds as hard rows on d at every window
 * state, so the estimate of x is the one that fits the readings with d̂ inside its bounds.
 *
 * Its shape names the sizes of the limits alone, the rest of the estimator's shape left out: the
 * `limits()` of an MHE with one bounded state is an `MHELimits<MheShape{.nxc = 1}, float>` whatever
 * its horizon, so the `Law` and the `::Dense` of one design take the same limits.
 *
 * @tparam L The limits' sizes, an MheShape of which it reads `nxc` (the design's StateLimits; 0: state
 *           empty) and `nd` (its disturbance model's states; 0: disturbance empty)
 * @tparam T Scalar type
 */
template<MheShape L, typename T = double>
struct MHELimits {
    Bounds<L.nxc, T> state{};       ///< Bounds on the constrained states listed by StateLimits
    Bounds<L.nd, T>  disturbance{}; ///< Hard QP bounds on the disturbance estimate d̂ across the window (in d's units; L.nd > 0)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr MHELimits<L, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct MHEResult
 * @brief Moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE`
 *        runs on.
 *
 * The factor of the Hessian (`window`), the constraint rows, and the gradient maps are constant. Each
 * tick the runtime rebuilds only the gradient, from its measurement and input ring buffers.
 * `set_limits()` rewrites the bound vector, and `hessian()` forms the Hessian on the call. The QP's
 * variables are the NH + 1 window states and, with a StateLimits, the slack ε of its soft rows. Use
 * `.as<float>()` for embedded deployment: an unbounded end stays unbounded, and a window whose factor
 * keeps less than half of float's digits on some pivot is refused (`singular`). The default solver
 * runs on that factor and never forms H, so a design whose H does not factor in float can deploy; an
 * MHE on `ActiveSetSolver` or `InteriorPointSolver`, which factor H alone, checks H in its own scalar
 * where it is built, and is not `valid()` where H does not factor (a `constexpr` one does not compile).
 * `AdmmSolver` factors H + σI + ρAᵀA, which holds there, and takes no such check.
 *
 * The window is on the model the design is on. Each window sample has `NXW` states, which the window
 * estimates: the plant's, then with an OutputDelay one delay state per output, then a disturbance
 * model's d. A late reading's other delay states are the readings of earlier window states, so a
 * longer delay adds nothing to the QP. The delay states v of an InputDelay are the inputs applied over
 * the last NID periods, so they are known: the runtime holds them, the window reads them as inputs
 * after u and the measured d (`NUW` inputs in all), and they cost the QP nothing. The exception is an
 * InputDisturbance, which adds d to u on its way through the delay. The delay states are then not
 * known, and the window estimates them after the plant's states (InputDelayStates::estimated).
 * `MHE::state()` is the whole model's state, [x; v; late readings; d].
 *
 * About an operating point (a linearization as the plant, or an OperatingPoint option) the window is
 * the deviation model's: the QP works in deviations from the point, and its rows on the listed states
 * are the StateLimits less x_op. The runtime takes absolute readings and inputs and reports an
 * absolute estimate. `limits` and `initial_estimate` stay absolute, and `operating_point` holds the point.
 * Without an InitialEstimate the estimator starts from the point, wherever `set_operating_point` puts it.
 *
 * @tparam S The design's sizes and parts (MheShape): each window state holds `S.nxw()` of the model's
 *           `S.nxk()` states, the window reads `S.nuw()` inputs, and its rows bound `S.nxc` states and
 *           `S.ndc` disturbance states (`S.nd`, or 0 on the Law<kRes, T> of a `constexpr` design without a
 *           DisturbanceLimits)
 * @tparam T Scalar type
 */
template<MheShape S, typename T = double>
struct [[nodiscard]] MHEResult {
    /** @brief The design in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = MHEResult<S, U>;

    static_assert(S.nh >= S.nod, "The window must be longer than the readings' delay: NH at least OutputDelay<N>'s N.");
    static_assert(S.ndc == 0 || S.ndc == S.nd, "The rows on d̂ are every disturbance state's, or none.");
    static_assert(S.holds_input_delay() || (S.nd == S.nu && S.nid > 0), "Only an InputDisturbance on a delayed input puts the input delay states in the window.");

    // the design's sizes, which its runtime and its law_family read
    using scalar = T;                    ///< The scalar of its matrices
    static constexpr MheShape shape = S; ///< The design's sizes and parts

    // the QP's sizes
    static constexpr size_t NXW = S.nxw();            ///< States the window estimates at each sample
    static constexpr size_t NUW = S.nuw();            ///< Inputs the window reads: u, d, then the input delay states held
    static constexpr size_t NV = NXW * (S.nh + 1);    ///< Window states
    static constexpr size_t NS = (S.nxc > 0) ? 1 : 0; ///< Slack ε of the soft rows: one with a StateLimits, none without
    static constexpr size_t NZ1 = NV + NS;            ///< QP decision variables: the window states, then ε
    static constexpr size_t NIB = S.nxc * (S.nh + 1); ///< Box rows, two-sided: the listed states at every window state
    static constexpr size_t NDB = S.ndc * (S.nh + 1); ///< Rows on d̂, two-sided and hard, at every window state
    static constexpr size_t NI = NIB + NDB + NS;      ///< QP constraint rows: the box rows, the rows on d̂, then ε ≥ 0

    using HeldLimits = MHELimits<detail::mhe_held_limits_shape<S>, T>; ///< Its limits: the bounded states', and d̂'s where it has rows on it

    /** @brief The operating point, where the design took one. */
    using Point = detail::maybe<S.about_point(), OperatingPoint<S.nx, S.nu, S.ny, T>, detail::MheSlot::mhe_point>;

    /** @brief Whether the start is an InitialEstimate's, about a point. */
    using StartGiven = detail::maybe<S.about_point(), bool, detail::MheSlot::mhe_start_absolute>;

    // the QP's rows
    TwoSidedRows<NZ1, NI, T> A_con{};   ///< Constraint rows: the scaled listed states, with −V·scale_slack/scale_x on the scaled ε for each end, then d̂ (hard), then −ε ≤ 0
    Bounds<NI, T>            b_bound{}; ///< The rows' scaled bounds: the listed states', d̂'s, then 0 for the slack (an unbounded end is a sentinel)

    // the gradient maps
    Matrix<NXW, NXW, T>  M_a{};   ///< Arrival gradient map 2·P∞⁻¹
    Matrix<NXW, NXW, T>  M_q{};   ///< Process weight map 2·Q⁻¹ (used by hessian())
    Matrix<NXW, S.ny, T> M_cy{};  ///< Measurement gradient map 2·CᵀR⁻¹
    Matrix<NXW, NUW, T>  M_qu{};  ///< Process gradient map 2·Q⁻¹B (next window state)
    Matrix<NXW, NUW, T>  M_aqu{}; ///< Process gradient map 2·AᵀQ⁻¹B (current window state)

    // the arrival prior's step, and the window's model
    Matrix<NXW, NXW, T>  Ap_x{}; ///< Arrival-prior update, prior term: A(I − M·C), M the innovation gain
    Matrix<NXW, S.ny, T> Ap_y{}; ///< Arrival-prior update, measurement term: A·M, the Kalman predictor gain
    Matrix<NXW, NUW, T>  Ap_u{}; ///< Arrival-prior update, input term: B, the window's input map (also the prediction's)
    Matrix<NXW, NXW, T>  A{};    ///< Window state transition matrix A (used for prediction and RecursiveArrival time updates)
    Matrix<S.ny, NXW, T> C{};    ///< Window output matrix C: each reading from the window state it is of (used for RecursiveArrival measurement updates and late readings)

    // the factors
    detail::WindowFactor<NXW, S.nh, T> window{};         ///< The factor of the window's Hessian, by blocks: all but the first block, which the arrival weight sets
    Matrix<NXW, NXW, T>                arrival_factor{}; ///< Lower-triangular Cholesky factor of P∞ = S·Sᵀ (initial covariance for RecursiveArrival)
    Matrix<NXW, NXW, T>                process_factor{}; ///< Lower-triangular Cholesky factor of window process covariance Q (for RecursiveArrival)
    Matrix<S.ny, S.ny, T>              reading_factor{}; ///< Lower-triangular Cholesky factor of measurement covariance R (for RecursiveArrival)

    // the limits
    HeldLimits                 limits{};       ///< The limits in force: the design's, or the last set_limits
    damp::array<size_t, S.nxc> states{};       ///< Constrained plant state indices (from StateLimits::states)
    Softness<S.nxc, T>         softness{};     ///< Per-bound softness values for limits.state (0 = hard)
    ColVec<S.nxc, T>           scale_x{};      ///< Scaling factors for constrained states (bound range, or 1)
    T                          scale_slack{1}; ///< Slack variable scaling factor (physical ε = scale_slack × QP slack)

    // the solve, and the outcome
    size_t       max_qp_iterations{};                 ///< Per-tick QP iteration budget
    bool         recursive_arrival{false};            ///< True when arrival weight is propagated each tick (RecursiveArrival) instead of fixed at P∞⁻¹
    bool         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    // the late readings
    damp::array<size_t, S.ny> reading_lag{}; ///< Samples from the window state a reading is of to its arrival (0 for one on time)
    damp::array<size_t, S.ny> part_period{}; ///< 1 for a reading taken within a period (it is of the window's late-reading state), 0 for one taken at a sample

    // the point and the start
    [[no_unique_address]] Point operating_point{}; ///< The point the design runs about (Holds::point); the readings, the inputs, the estimate, and the limits are absolute

    /** @brief The state the estimator starts from and reset() returns to: the InitialEstimate, absolute on the model [x; v; late readings; d], else 0 (the point about one: start_absolute). */
    ColVec<S.nxk(), T> initial_estimate{};

    /** @brief About a point: true where initial_estimate is an InitialEstimate's, which set_operating_point leaves where it is; false where the estimator starts from the point, wherever it is. */
    [[no_unique_address]] StartGiven start_absolute{};

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The Hessian H of the window's QP, the window full and its arrival weighted by P∞⁻¹ (positive definite), 2ρ_ε·scale_slack² on the scaled ε: formed on the call, as the estimator holds its factor by blocks and never H. */
    constexpr Matrix<NZ1, NZ1, T> hessian() const { return detail::mhe_hessian(*this, M_a, 0); }

    /** @brief The design in another scalar; refused (singular) when its window factor loses more than half of that scalar's digits, and never in its own scalar, where the design certified it. The factors are converted, not refactored. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        static_assert(detail::member_count<MHEResult> == 30, "MHEResult: a member added here needs a line in as<U>()");
        as_t<U> out{
            .A_con = damp::as<U>(A_con),
            .b_bound = damp::as<U>(b_bound),
            .M_a = damp::as<U>(M_a),
            .M_q = damp::as<U>(M_q),
            .M_cy = damp::as<U>(M_cy),
            .M_qu = damp::as<U>(M_qu),
            .M_aqu = damp::as<U>(M_aqu),
            .Ap_x = damp::as<U>(Ap_x),
            .Ap_y = damp::as<U>(Ap_y),
            .Ap_u = damp::as<U>(Ap_u),
            .A = damp::as<U>(A),
            .C = damp::as<U>(C),
            .window = damp::as<U>(window),
            .arrival_factor = damp::as<U>(arrival_factor),
            .process_factor = damp::as<U>(process_factor),
            .reading_factor = damp::as<U>(reading_factor),
            .limits = damp::as<U>(limits),
            .states = states,
            .softness = damp::as<U>(softness),
            .scale_x = ColVec<S.nxc, U>{damp::as<U>(scale_x)},
            .scale_slack = static_cast<U>(scale_slack),
            .max_qp_iterations = max_qp_iterations,
            .recursive_arrival = recursive_arrival,
            .success = success,
            .status = status,
            .reading_lag = reading_lag,
            .part_period = part_period,
            .initial_estimate = damp::as<U>(initial_estimate),
        };
        if constexpr (S.about_point()) {
            out.operating_point = damp::as<U>(operating_point);
            out.start_absolute = start_absolute;
        }
        //! The design certified its factor in its own scalar. Noise on fewer channels than states
        //! weights the noise-free directions by 1/√ε_T: the rounding of U would then hide what the
        //! readings say, on a factor converted from the design's too (detail::mhe_factor_holds).
        //! In the design's own scalar the factor is copied, and the design's certificate stands: the
        //! test, at √ε of that scalar, would refuse the pivots of those directions it certified.
        if (out.success && !damp::is_same_v<U, T> && !detail::mhe_factor_holds<U>(*this, out)) {
            out.success = false;
            out.status = DesignStatus::singular;
        }
        return out;
    }
};

} // namespace design

namespace detail {

/**
 * @brief An MHE design without its rows on d̂, for the Law of a `constexpr` design that does not
 *        bound it (design_for). A design whose limits on d̂ bound anything is refused
 *        (DesignStatus::invalid_parameter): the rows would leave with the limit.
 */
template<MheShape S, typename T>
    requires(S.ndc == S.nd)
struct WithoutUnboundedRows<design::MHEResult<S, T>> {
    using Design = design::MHEResult<S, T>;                           ///< The design
    using Result = design::MHEResult<with_disturbance_rows(S, 0), T>; ///< The design without rows on d̂

    /** @brief The design @p res without its rows on d̂. */
    [[nodiscard]] static constexpr Result of(const Design& res) {
        static_assert(member_count<Design> == 30, "MHEResult: a member added here needs a line in WithoutUnboundedRows");
        const bool bounded = bounds_anything(res.limits.disturbance);
        Result     out{
            .M_a = res.M_a,
            .M_q = res.M_q,
            .M_cy = res.M_cy,
            .M_qu = res.M_qu,
            .M_aqu = res.M_aqu,
            .Ap_x = res.Ap_x,
            .Ap_y = res.Ap_y,
            .Ap_u = res.Ap_u,
            .A = res.A,
            .C = res.C,
            .window = res.window,
            .arrival_factor = res.arrival_factor,
            .process_factor = res.process_factor,
            .reading_factor = res.reading_factor,
            .limits = {.state = res.limits.state},
            .states = res.states,
            .softness = res.softness,
            .scale_x = res.scale_x,
            .scale_slack = res.scale_slack,
            .max_qp_iterations = res.max_qp_iterations,
            .recursive_arrival = res.recursive_arrival,
            .success = res.success && !bounded,
            .status = (res.success && bounded) ? design::DesignStatus::invalid_parameter : res.status,
            .reading_lag = res.reading_lag,
            .part_period = res.part_period,
            .operating_point = res.operating_point,
            .initial_estimate = res.initial_estimate,
            .start_absolute = res.start_absolute,
        };
        for (size_t row = 0; row < Result::NI; ++row) {
            const size_t from = (row < Design::NIB) ? row : (row + Design::NDB); // the listed states' rows, then the slack's
            for (size_t c = 0; c < Design::NZ1; ++c) {
                out.A_con.A(row, c) = res.A_con.A(from, c);
            }
            out.A_con.lower_offset(row) = res.A_con.lower_offset(from);
            out.b_bound.lower(row) = res.b_bound.lower(from);
            out.b_bound.upper(row) = res.b_bound.upper(from);
        }
        return out;
    }
};

/**
 * @brief Write the box rows of the window QP's bounds from @p lim with the design's scales:
 *        the listed states', then d̂'s (unscaled), at every window
 *        state. The design writes the first, set_limits each one after. The first @p empty window
 *        states, which a window still filling holds no sample at, are left unbounded.
 */
template<MheShape S, typename T>
constexpr void mhe_box_bounds(design::MHEResult<S, T>& art, const typename design::MHEResult<S, T>::HeldLimits& lim, size_t empty = 0) {
    using Limits = design::MHEResult<S, T>::HeldLimits;
    constexpr size_t NXC = S.nxc;
    constexpr size_t NDC = S.ndc;
    constexpr size_t d_rows = design::MHEResult<S, T>::NIB; // d̂'s
    constexpr Limits none{};
    Limits           scaled = lim;
    for (size_t j = 0; j < NXC; ++j) { // the divisions once, not per window state
        scaled.state.upper(j) = scaled_bound(lim.state.upper(j), art.scale_x(j));
        scaled.state.lower(j) = scaled_bound(lim.state.lower(j), art.scale_x(j));
    }
    for (size_t k = 0; k <= S.nh; ++k) {
        const auto& box = (k < empty) ? none : scaled;
        for (size_t j = 0; j < NXC; ++j) {
            art.b_bound.upper((k * NXC) + j) = box.state.upper(j);
            art.b_bound.lower((k * NXC) + j) = box.state.lower(j);
        }
        for (size_t i = 0; i < NDC; ++i) {
            art.b_bound.upper(d_rows + (k * NDC) + i) = box.disturbance.upper(i);
            art.b_bound.lower(d_rows + (k * NDC) + i) = box.disturbance.lower(i);
        }
    }
}

/**
 * @brief MHE limits @p lim about an operating point whose state is @p x_op (the plant's states
 *        first), in the window's deviations: the state box less x_op on the listed @p states
 *        (bounds_less), d̂'s as it is (d has no point). An index past @p x_op, which the design
 *        refuses, reads no point.
 */
template<MheShape L, typename T, size_t NXS>
[[nodiscard]] constexpr design::MHELimits<L, T> mhe_limits_about(const design::MHELimits<L, T>& lim, const damp::array<size_t, L.nxc>& states, const ColVec<NXS, T>& x_op) {
    ColVec<L.nxc, T> listed{};
    for (size_t j = 0; j < L.nxc; ++j) {
        listed(j) = (states[j] < NXS) ? x_op(states[j]) : T{0};
    }
    return {bounds_less(lim.state, listed), lim.disturbance};
}

/**
 * @brief The window's covariance W + δ I, δ = √ε·max diag(W): invertible when W is singular
 *        (noise on fewer channels than states, the input delay states an InputDisturbance rides, which
 *        hold no noise of their own). The design takes its noise so, and MHE::reset(x0, P0) its P₀.
 */
template<size_t N, typename T>
constexpr Matrix<N, N, T> window_covariance(const Matrix<N, N, T>& W) {
    T w_max{0};
    for (size_t i = 0; i < N; ++i) {
        w_max = damp::max(w_max, damp::abs(W(i, i)));
    }
    return W + (Matrix<N, N, T>::identity() * (damp::sqrt(eps<T>()) * w_max));
}

/**
 * @brief A window state's index on the model [x; v; late readings; d] of a design of the shape @p S:
 *        past the input delay states the runtime holds, and d past the late readings' states the window
 *        does not estimate.
 */
template<MheShape S>
[[nodiscard]] constexpr size_t mhe_model_index(size_t c) {
    constexpr size_t NXD = S.nxd();
    constexpr size_t unread = S.nxk() - NXD - S.nxw(); // the late readings' states past the first of each output: earlier window states' readings
    if (c < S.nx) {
        return c;
    }
    return (c < S.nxw() - S.nd) ? (c + NXD) : (c + NXD + unread);
}

} // namespace detail

} // namespace damp
