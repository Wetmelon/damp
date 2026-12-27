// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mhe_types.hpp
 * @brief Defines the types of an MHE design: the window's factor, the limits it holds, the arrival
 *        cost (RecursiveArrival), and what the design hands its runtime (MHEResult).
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
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/mhe_shape.hpp"       // IWYU pragma: export
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/decomposition.hpp"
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
    mhe_process,        ///< MHEResult::process_factor (a steady-state arrival)
    mhe_reading,        ///< MHEResult::reading_factor (the same)
    mhe_arrival,        ///< MHE's arrival covariance (the same)
    mhe_start,          ///< MHE's factor of the first state's block (the same, whose factors are the design's)
    mhe_gate,           ///< MHEResult::gate and MHE's (a design without an InnovationGate)
    mhe_gate_model,     ///< MheGate::late (a design without late readings, whose gate runs on the window's model)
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
 * @brief The limits of an MHE as it holds them, in physical units: on the states its StateLimits lists,
 *        in its order, and with a disturbance model on the disturbance estimate d̂. Unbounded by default,
 *        and empty where the estimator has none.
 *
 * Its shape names the sizes of the limits alone (mhe_limits_shape, mhe_held_limits_shape).
 *
 * @tparam L The limits' sizes, an MheShape of which it reads `nxc` and `nd`
 * @tparam T Scalar type
 */
template<MheShape L, typename T = double>
struct MHELimits {
    Bounds<L.nxc, T> state{};       ///< On the states the StateLimits lists
    Bounds<L.nd, T>  disturbance{}; ///< On the disturbance estimate d̂, in d's units: hard rows at every window state (DisturbanceLimits)

    /** @brief Whether each limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return state.valid() && disturbance.valid(); }

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr MHELimits<L, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief The kinds of limits an MHE takes at run time, its design's. */
using mhe_limit_kinds = option_set<design::kind::StateLimits, design::kind::DisturbanceLimits>;

/** @brief Who gives the weight of the window's first state: the design, P∞⁻¹'s, or each tick, a RecursiveArrival's. */
enum class ArrivalWeight : uint8_t {
    of_design, ///< The design's, so its factors are too
    of_tick,   ///< A RecursiveArrival's, which changes as samples leave the window
};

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
 * diagonal and −Fₖᵀ above it. The prior of the first state with a sample is the arrival's, so its block
 * is the factor of Mₐ + Πₖ, the one block that a window that grows, or an arrival weight that a
 * RecursiveArrival moves, changes (WindowSolve). Every Πₖ is the same whichever state is the first. With
 * the steady-state weight these blocks are the design's too, one for each state the window can start at, and
 * no tick factors anything. A RecursiveArrival's tick factors the block, from the factor of Πₖ held here.
 *
 * What it guards against. AᵀWA − FᵀF, the elimination as it is usually written, leaves Π's digits in
 * the rounding of W where Q⁻¹ is far above R⁻¹, and a window of a few samples then did not factor in
 * float. With W − W S⁻¹W = ΠS⁻¹W it is the product above, which cancels nothing, and the first state's
 * block is a sum of two information matrices.
 *
 * @see "The optimum linear smoother as a combination of two optimum linear filters" (Fraser & Potter,
 *      1969), IEEE TAC 14(4): the backward filter in information form, whose matrix Πₖ is
 *
 * @tparam Weight Who weights the first state: the design, or a RecursiveArrival's tick
 */
template<size_t N, size_t NH, typename T, ArrivalWeight Weight = ArrivalWeight::of_design>
struct WindowFactor {
    /** @brief What is held of the first state's block: its factor, or the lower-triangular factor of the Πₖ that a tick adds its weight to. */
    using First = damp::conditional_t<Weight == ArrivalWeight::of_design, HessianFactor<N, T>, Matrix<N, N, T>>;

    damp::array<HessianFactor<N, T>, NH> later{};  ///< Lₖ of window states k = 1 … NH, at k − 1
    damp::array<Matrix<N, N, T>, NH>     step{};   ///< Fₖ of window states k = 1 … NH, at k − 1
    damp::array<First, NH + 1>           first{};  ///< Of each state k = 0 … NH as the first with a sample: the factor of Mₐ + Πₖ, or with a RecursiveArrival that of Πₖ alone, what the readings of states k … NH say of it
    T                                    slack{1}; ///< The reciprocal of the slack's pivot, 1/√(2ρ_ε·scale_slack²) (unused without a StateLimits)

    /** @brief The factor in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr WindowFactor<N, NH, U, Weight> as() const {
        return convert<T, U>(*this);
    }
};

/**
 * @brief The blocks of a WindowFactor past the first state's, wherever they are held: the design's, or those a
 *        tick formed without the readings that its gate rejected (MHE::window_without_lost)
 *
 * An estimator with a gate solves on this one type, so that its solver is compiled once.
 */
template<size_t N, size_t NH, typename T>
struct WindowBlocks {
    const damp::array<HessianFactor<N, T>, NH>& later; ///< WindowFactor::later
    const damp::array<Matrix<N, N, T>, NH>&     step;  ///< WindowFactor::step
    T                                           slack; ///< WindowFactor::slack
};

/**
 * @brief The substitutions of a window solve, what gi_iterate() asks of a factor of H: on the
 *        WindowFactor and the block of the first window state with a sample. The states before it are
 *        in no reading and on no limit, and come out 0.
 */
template<size_t N, size_t NH, size_t NZ1, typename T, ArrivalWeight Weight = ArrivalWeight::of_design, typename Window = WindowFactor<N, NH, T, Weight>>
struct WindowSolve {
    const Window&              window; ///< The blocks past the first state's: the design's, or WindowBlocks
    const HessianFactor<N, T>& start;  ///< The factor of Mₐ + Πₖ, the first state's block
    size_t                     first;  ///< The first window state with a sample, ≤ NH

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

/** @brief The window's C on the readings of window state @p k that have arrived: all of them but on the last states, whose late readings are still on their way. */
template<typename Result, size_t N = Result::NXW, typename T = Result::scalar>
constexpr Matrix<Result::shape.ny, N, T> mhe_arrived_readings(const Result& art, size_t k) {
    auto arrived = art.C;
    for (size_t i = 0; i < Result::shape.ny; ++i) {
        for (size_t c = 0; c < N; ++c) {
            arrived(i, c) = (k + art.reading_lag[i] <= Result::shape.nh) ? arrived(i, c) : T{0}; // R couples no two readings of different lags
        }
    }
    return arrived;
}

/** @brief L⁻¹·@p B, by columns: @p L lower triangular. */
template<size_t N, size_t M, typename T>
constexpr Matrix<N, M, T> lower_solve(const Matrix<N, N, T>& L, const Matrix<N, M, T>& B) {
    Matrix<N, M, T> out{};
    for (size_t c = 0; c < M; ++c) {
        ColVec<N, T> b{};
        for (size_t r = 0; r < N; ++r) {
            b(r) = B(r, c);
        }
        const ColVec<N, T> x = mat::forward_substitute(L, b);
        for (size_t r = 0; r < N; ++r) {
            out(r, c) = x(r);
        }
    }
    return out;
}

/**
 * @brief @p G, a factor of what the readings after window state k say of it, into the factor of Πₖ, with the
 *        readings of state k itself: GGᵀ + 2CᵀR⁻¹C, @p C their rows and @p reading_factor the factor of R
 */
template<size_t N, size_t NY, typename T>
constexpr void add_readings(Matrix<N, N, T>& G, const Matrix<NY, N, T>& C, const Matrix<NY, NY, T>& reading_factor) {
    Matrix<N, NY, T> V = (damp::numbers::sqrt2_v<T> * lower_solve(reading_factor, C)).transpose();
    triangularize<FactorShape::dense>(G, V);
}

/**
 * @brief The factor K of what the readings from window state k on say of state k − 1, AᵀΠₖS⁻¹WA, from the
 *        factor @p G of Πₖ and the factor @p LW of the process weight W
 *
 * With ΠS⁻¹W = Π(W + Π)⁻¹W = G(I + GᵀW⁻¹G)⁻¹Gᵀ it is
 * @f[
 *   T T^\top = I + (L_W^{-1} G)^\top L_W^{-1} G , \qquad K = A^\top G\, T^{-\top} ,
 * @f]
 * T from orthogonal reflections, so that nothing singular is factored.
 */
template<size_t N, typename T>
constexpr Matrix<N, N, T> readings_before(const Matrix<N, N, T>& G, const Matrix<N, N, T>& LW, const Matrix<N, N, T>& A) {
    Matrix<N, N, T> S = Matrix<N, N, T>::identity(); // T, its pivots ≥ 1
    Matrix<N, N, T> X = lower_solve(LW, G).transpose();
    triangularize<FactorShape::dense>(S, X);
    return lower_solve(S, Matrix<N, N, T>(G.transpose() * A)).transpose();
}

/** @brief Vₖ = 2CᵀR⁻¹C on the readings of window state @p k that have arrived (mhe_arrived_readings). */
template<typename Result, size_t N = Result::NXW, typename T = Result::scalar>
constexpr Matrix<N, N, T> mhe_readings_weight(const Result& art, size_t k) {
    return art.M_cy * mhe_arrived_readings(art, k);
}

/**
 * @brief The Hessian of the window QP of design @p art (×2 for the ½zᵀHz convention) while its first
 *        sample is window state @p first (0: full), that state's prior weighted by @p Ma: block
 *        tridiagonal in the window states, then the slack's 2ρ_ε·scale_slack²
 *
 * The states before @p first couple to nothing and have no gradient, unknowns of their own that come
 * out 0. What a solver that factors H itself reads; WarmStartActiveSetSolver runs on the WindowFactor.
 *
 * @param readings readings(k): the rows of C on the readings that the window has of state k
 */
template<typename Result, size_t N, typename T, typename Readings>
constexpr Matrix<Result::NZ1, Result::NZ1, T> mhe_hessian(const Result& art, const Matrix<N, N, T>& Ma, size_t first, const Readings& readings) {
    const Matrix<N, N, T>               WA = art.M_q * art.A;
    const Matrix<N, N, T>               AtWA = art.A.transpose() * WA;
    Matrix<Result::NZ1, Result::NZ1, T> H{};
    for (size_t k = 0; k <= Result::shape.nh; ++k) {
        Matrix<N, N, T> D = ((k == first) ? Ma : art.M_q) + (art.M_cy * readings(k));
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

/** @brief The Hessian with every reading that has arrived (mhe_arrived_readings). */
template<typename Result, size_t N, typename T>
constexpr Matrix<Result::NZ1, Result::NZ1, T> mhe_hessian(const Result& art, const Matrix<N, N, T>& Ma, size_t first) {
    return mhe_hessian(art, Ma, first, [&art](size_t k) { return mhe_arrived_readings(art, k); });
}

/** @brief The block of the first state of a full window, Mₐ + Π₀, of the design @p art: from the parts a RecursiveArrival's tick adds, or from its factor. */
template<typename Result, size_t N = Result::NXW, typename T = Result::scalar>
constexpr Matrix<N, N, T> mhe_first_block(const Result& art) {
    if constexpr (Result::shape.recursive_arrival()) {
        return art.M_a + (art.window.first[0] * art.window.first[0].transpose());
    } else {
        Matrix<N, N, T> L = art.window.first[0].L;
        for (size_t i = 0; i < N; ++i) {
            L(i, i) = T{1} / L(i, i);
        }
        return L * L.transpose();
    }
}

/**
 * @brief The factor √2·S⁻ᵀ of the arrival weight 2(S Sᵀ)⁻¹, upper triangular: @p S the covariance's
 *        factor, each S(i, i) finite and positive
 */
template<size_t N, typename T>
constexpr Matrix<N, N, T> arrival_weight_factor(const Matrix<N, N, T>& S) {
    Matrix<N, N, T> W{};
    for (size_t j = 0; j < N; ++j) { // row j of √2·S⁻¹, from the rows above it
        const T inv = T{1} / S(j, j);
        for (size_t i = 0; i <= j; ++i) {
            T s = (i == j) ? damp::numbers::sqrt2_v<T> : T{0};
            for (size_t k = i; k < j; ++k) {
                s -= S(j, k) * W(i, k);
            }
            W(i, j) = s * inv;
        }
    }
    return W;
}

/** @brief The weight of an arrival covariance of factor @p S (arrival_weight_factor): none where a direction has no variance, or an entry of the weight is not finite. */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> arrival_weight(const Matrix<N, N, T>& S) {
    for (size_t i = 0; i < N; ++i) {
        if (!damp::finite_positive(S(i, i))) {
            return damp::nullopt;
        }
    }
    const Matrix<N, N, T> weight = arrival_weight_factor(S);
    if (!mat::all_of(weight, [](T v) { return damp::isfinite(v); })) {
        return damp::nullopt;
    }
    return weight;
}

/**
 * @brief The factor of the block of the window's first state, Mₐ + Πₖ: from the factor @p weight of its
 *        arrival weight Mₐ (arrival_weight) and the factor @p readings of what the readings say of it, Πₖ
 *        (WindowFactor::first)
 *
 * It is [@p weight, @p readings] triangularized. The sum Mₐ + Πₖ is never formed: in float it lost a pivot
 * where the states are close to dependent, and the window then refused its first readings (#778). An error of
 * rounding is relative to a row of [@p weight, @p readings], so the weight keeps the digits that P has.
 *
 * The gradient is another matter. It holds what the readings say as a sum, rounded at ε of it, and a
 * pivot below that lets the rounding through as an estimate: a P₀ far above what one reading leaves
 * gave estimates out by orders of magnitude. So a pivot has to stand above √ε of the state's row of
 * @p readings.
 *
 * @return None where one does not
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<HessianFactor<N, T>> first_state_factor(const Matrix<N, N, T>& weight, const Matrix<N, N, T>& readings) {
    HessianFactor<N, T> start{.L = weight};
    sqrt_add_noise(start.L, readings);
    for (size_t i = 0; i < N; ++i) {
        T said{0}; // Πₖ(i, i)
        for (size_t j = 0; j <= i; ++j) {
            said += readings(i, j) * readings(i, j);
        }
        const T pivot = start.L(i, i);
        if (!damp::finite_positive(pivot) || pivot * pivot <= eps<T>() * said) {
            return damp::nullopt;
        }
        start.L(i, i) = T{1} / pivot;
    }
    return start;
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

/**
 * @brief The lower-triangular factor of the covariance @p P0, one row per state of the model of a design of the
 *        shape @p S, on the states of its gate's late-reading model (MheLateModel): the input delay states'
 *        rows, which the runtime knows, left out
 * @return None for a P₀ that is not a covariance (factor_covariance)
 */
template<MheShape S, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<S.nxg(), S.nxg(), T>> mhe_gate_start(const Matrix<S.nxk(), S.nxk(), T>& P0) {
    constexpr size_t N = S.nxg();
    const auto       at = [](size_t c) { return (c < S.nx) ? c : (c + S.nxd()); };
    Matrix<N, N, T>  P{};
    for (size_t r = 0; r < N; ++r) {
        for (size_t c = 0; c < N; ++c) {
            P(r, c) = P0(at(r), at(c));
        }
    }
    Matrix<N, N, T> factor{};
    if (!factor_covariance(P, factor)) {
        return damp::nullopt;
    }
    return factor;
}

/**
 * @brief The model of a gate's covariance on a design with late readings, in the plant's units: [x; late
 *        readings; d], every delay state of a late reading among them
 *
 * The window holds none of those past the first of an output: it reads each late reading at the state it was
 * taken at. The covariance of a reading about to arrive is that of a state some samples back, given all that has
 * arrived since, which this model carries in its delay states as a KalmanFilter's does.
 */
template<size_t NXG, size_t NY, typename T>
struct MheLateModel {
    Matrix<NXG, NXG, T> A{};              ///< State update
    Matrix<NY, NXG, T>  C{};              ///< Reading, of the last delay state of each output
    Matrix<NXG, NXG, T> process_factor{}; ///< Lower-triangular factor of the process covariance (singular: a shift has no noise)
    Matrix<NXG, NXG, T> start_factor{};   ///< Lower-triangular factor of the covariance it starts from: P∞, or an InitialCovariance's P₀

    /** @brief The model in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MheLateModel<NXG, NY, U> as() const {
        return convert<T, U>(*this);
    }
};

/**
 * @brief What an InnovationGate adds to an MHE's design: its threshold, the weight's factor that a tick forms
 *        the window's blocks from when a reading is missing, and with late readings the model of its covariance
 *
 * @tparam NXW The window's states
 * @tparam NXL The states of the model with late readings (MheShape::nxg()), or 0 on a design without: the
 *             covariance is then on the window's own model
 */
template<size_t NXW, size_t NXL, size_t NY, typename T>
struct MheGate {
    using Late = maybe<(NXL > 0), MheLateModel<NXL, NY, T>, MheSlot::mhe_gate_model>; ///< The late readings' model, where the design has some

    T                          max_nis{0};       ///< The largest NIS of a reading taken
    Matrix<NXW, NXW, T>        process_weight{}; ///< Lower-triangular factor of the process weight, M_q
    [[no_unique_address]] Late late{};           ///< With an OutputDelay

    /** @brief The gate in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MheGate<NXW, NXL, NY, U> as() const {
        return convert<T, U>(*this);
    }
};

/**
 * @brief Whether the covariance the design @p art starts from, of factor `arrival_factor`, weighs the first
 *        sample of a window: the test of MHE::reset(x0, P0), in the scalar of @p art
 */
template<typename Result>
[[nodiscard]] constexpr bool mhe_start_holds(const Result& art) {
    const auto weight = arrival_weight(art.arrival_factor);
    return weight && first_state_factor(*weight, art.window.first[Result::shape.nh]);
}

/**
 * @brief Whether the window factor of a design holds in the scalar it was converted to, @p out: the blocks
 *        converted from the design's factor have finite pivots, and the first state's of a full window still
 *        factors in that scalar
 *
 * A state without noise weighs up to 1/√ε times the others, and the runtime's sums never put that weight
 * beside what a reading says: the information Πₖ is formed as a product (WindowFactor), and the gradient on
 * the moves from the noise-free states (MHE::noise_free). So a wide spread of weights costs no digits, and
 * neither does an H that does not factor in that scalar, which no tick of the default solver forms.
 *
 * With the steady-state weight the estimator never factors that block, but one that does not factor has
 * lost what tells its states apart: of random designs out of scale, 9 in 10 of those it refuses in float gave
 * an estimate more than 10 % off the window's exact answer, and 1 in 10 with a late reading (#487). The blocks
 * of a window still filling are the design's, converted, and are not asked to factor again.
 */
template<typename Deployed>
[[nodiscard]] constexpr bool mhe_factor_holds(const Deployed& out) {
    const auto pivots = [](const auto& blocks) {
        for (const auto& block : blocks) {
            for (size_t i = 0; i < Deployed::NXW; ++i) {
                if (!damp::finite_positive(block.L(i, i))) {
                    return false;
                }
            }
        }
        return true;
    };
    if (!pivots(out.window.later)) {
        return false;
    }
    if constexpr (!Deployed::shape.recursive_arrival()) {
        if (!pivots(out.window.first)) {
            return false;
        }
    }
    return factor_hessian(mhe_first_block(out)).has_value();
}

} // namespace detail

/** @brief The window's factor and its Hessian, under the designs' own detail: design::mhe forms them and its result holds them. */
namespace design::detail {

using ::damp::detail::add_readings;
using ::damp::detail::ArrivalWeight;
using ::damp::detail::lower_solve;
using ::damp::detail::mhe_arrived_readings;
using ::damp::detail::mhe_factor_holds;
using ::damp::detail::mhe_gate_start;
using ::damp::detail::mhe_hessian;
using ::damp::detail::mhe_readings_weight;
using ::damp::detail::mhe_start_holds;
using ::damp::detail::MheGate;
using ::damp::detail::MHELimits;
using ::damp::detail::readings_before;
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
 * P₀ of an InitialCovariance beside it or of `MHE::reset(x0, P0)`, and takes one Kalman step each time a
 * sample leaves the window:
 * @f[
 *   P^+ = P - P C^\top (C P C^\top + R)^{-1} C P, \qquad P \leftarrow A P^+ A^\top + Q .
 * @f]
 * The measurement update is Carlson's, on S, with the departing reading y₀. The time update is a
 * Householder triangularization of [A S, Q½], with the departing input u₀. The arrival mean moves by
 * the same gain, and the new weight is (S Sᵀ)⁻¹.
 *
 * The weight enters one block of the window Hessian's factor, n × n for the n states the window
 * estimates at each sample. A tick factors that one block, whatever the window's length, in about n³
 * multiply-adds: a triangularization of the weight's factor beside the readings', so that no sum of the
 * two is formed and states close to dependent keep their digits in `float`. It spends 2·n³ more on the
 * covariance step. A steady-state weight costs neither. Every loop is
 * bounded by the template sizes.
 *
 * On a linear model this is the Riccati recursion of the Kalman filter. It reads no data and
 * converges to P∞ from any P₀. Started at P∞, it gives the steady-state estimator, to rounding. The
 * option is for the time before it has converged:
 *
 * - From an InitialCovariance at start-up, or after `reset(x0, P0)` where an event moved the state by an
 *   unknown amount, with the uncertainty of the guess, the readings outweigh the guess at once. P∞⁻¹ would
 *   hold the guess as if it were known to P∞.
 * - After a reading it refuses (not finite), the covariance grows by the time update alone, and the
 *   weight loosens with it.
 *
 * A step the covariance cannot take is refused, and `MHE::last_arrival_status()` reports it:
 *
 * - A departing reading that is not finite, or that the update refuses: the prediction stands.
 * - A departing input that is not finite: the arrival stays as it was.
 * - A weight that is not finite, or so far below what the readings say that their rounding would pass for
 *   an estimate (below ε of it, for a mix of states that they leave open): the previous weight stays.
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
 * @struct MHEResult
 * @brief Holds a moving-horizon estimator design: the window QP's data, which `design::mhe` forms
 *        and `damp::MHE` runs on.
 *
 * The factor of the Hessian (`window`) and the constraint rows are constant. Each tick the runtime
 * forms only the gradient and the bounds, from its measurement and input ring buffers.
 * `set_limits()` rewrites the bound vector, and `hessian()` forms the Hessian on the call. The QP's
 * variables are the NH + 1 window states and, with a StateLimits, the slack ε of its soft rows. Use
 * `.as<float>()` for embedded deployment: an unbounded end stays unbounded, and a full window whose first
 * block, the arrival's weight with what the readings say, does not factor in float is refused
 * (`singular`). The default solver
 * runs on the design's factor and never forms H, so a design whose H does not factor in float can deploy; an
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
 * The window holds each of its states in a unit of its own, `scale_state`, the power of two at or below
 * its standard deviation in P∞, and every matrix here is on those units: `A` is D⁻¹AD, `C` is CD, and
 * `arrival_factor` the factor of D⁻¹P∞D⁻¹, D = diag(scale_state). The estimate then has the same digits
 * whatever units the plant's states are in. Inputs, readings, `limits`, `softness`, and
 * `initial_estimate` are in the plant's units, and so is all that the runtime takes and reports.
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
    /** @brief Names the design in another scalar: as<U>()'s type. */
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

    static constexpr detail::ArrivalWeight kWeight = S.recursive_arrival() ? detail::ArrivalWeight::of_tick : detail::ArrivalWeight::of_design; ///< Who weights the window's first state

    using HeldLimits = detail::MHELimits<detail::mhe_held_limits_shape<S>, T>; ///< Its limits: the bounded states', and d̂'s where it has rows on it

    /** @brief The operating point, where the design took one. */
    using Point = detail::maybe<S.about_point(), OperatingPoint<S.nx, S.nu, S.ny, T>, detail::MheSlot::mhe_point>;

    /** @brief Whether the start is an InitialEstimate's, about a point. */
    using StartGiven = detail::maybe<S.about_point(), bool, detail::MheSlot::mhe_start_absolute>;

    /** @brief The factor of the noise of N states or readings that a RecursiveArrival's steps read. */
    template<size_t N, detail::MheSlot Slot>
    using ArrivalNoise = detail::maybe<S.recursive_arrival(), Matrix<N, N, T>, Slot>;

    /** @brief What the gate reads, where the design took an InnovationGate. */
    using Gate = detail::maybe<S.gated(), detail::MheGate<NXW, (S.nod > 0) ? S.nxg() : 0, S.ny, T>, detail::MheSlot::mhe_gate>;

    // the QP's rows
    TwoSidedRows<NZ1, NI, T> A_con{};   ///< Constraint rows: the listed states, with −V·scale_slack/scale_state on the scaled ε for each end, then d̂ (hard), then −ε ≤ 0
    Bounds<NI, T>            b_bound{}; ///< The rows' scaled bounds: the listed states', d̂'s, then 0 for the slack (an unbounded end is a sentinel)

    // the weights and the gradient map
    Matrix<NXW, NXW, T>  M_a{};  ///< Arrival weight 2·P∞⁻¹
    Matrix<NXW, NXW, T>  M_q{};  ///< Process weight 2·Q⁻¹ (used by hessian())
    Matrix<NXW, S.ny, T> M_cy{}; ///< Measurement gradient map 2·CᵀR⁻¹

    // the arrival prior's step, and the window's model
    Matrix<NXW, NXW, T>  Ap_x{}; ///< Arrival-prior update, prior term: A(I − M·C), M the innovation gain
    Matrix<NXW, S.ny, T> Ap_y{}; ///< Arrival-prior update, measurement term: A·M, the Kalman predictor gain
    Matrix<NXW, NUW, T>  Ap_u{}; ///< Arrival-prior update, input term: B, the window's input map (also the prediction's)
    Matrix<NXW, NXW, T>  A{};    ///< Window state transition matrix A (used for prediction and RecursiveArrival time updates)
    Matrix<S.ny, NXW, T> C{};    ///< Window output matrix C: each reading from the window state it is of (used for RecursiveArrival measurement updates and late readings)

    // the factors
    detail::WindowFactor<NXW, S.nh, T, kWeight> window{};         ///< The factor of the window's Hessian, by blocks: whole, or with a RecursiveArrival all but the first block, which its weight sets
    Matrix<NXW, NXW, T>                         arrival_factor{}; ///< Lower-triangular Cholesky factor S of the arrival's covariance S·Sᵀ, which a RecursiveArrival starts from: P∞, or an InitialCovariance's P₀

    [[no_unique_address]] ArrivalNoise<NXW, detail::MheSlot::mhe_process>  process_factor{}; ///< Lower-triangular Cholesky factor of the window's process covariance Q (with a RecursiveArrival)
    [[no_unique_address]] ArrivalNoise<S.ny, detail::MheSlot::mhe_reading> reading_factor{}; ///< Lower-triangular Cholesky factor of the measurement covariance R (with a RecursiveArrival)

    [[no_unique_address]] Gate gate{}; ///< The gate every reading passes, and what it takes (Holds::innovation_gate)

    // the limits
    HeldLimits                 limits{};       ///< The limits in force: the design's, or the last set_limits
    damp::array<size_t, S.nxc> states{};       ///< Constrained plant state indices (from StateLimits::states)
    Softness<S.nxc, T>         softness{};     ///< Per-bound softness values for limits.state (0 = hard)
    ColVec<NXW, T>             scale_state{};  ///< Unit the window holds each of its states in, a power of two: physical x = scale_state × window x
    T                          scale_slack{1}; ///< Slack variable scaling factor (physical ε = scale_slack × QP slack)

    // the solve, and the outcome
    size_t       max_iterations{};                    ///< Per-tick QP iteration budget
    bool         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    // the late readings
    damp::array<size_t, S.ny> reading_lag{}; ///< Samples from the window state a reading is of to its arrival (0 for one on time)
    damp::array<size_t, S.ny> part_period{}; ///< 1 for a reading taken within a period (it is of the window's late-reading state), 0 for one taken at a sample

    // the point and the start
    [[no_unique_address]] Point operating_point{}; ///< The point the design runs about (Holds::point); the readings, the inputs, the estimate, and the limits are absolute

    /**
     * @brief Holds the state the estimator starts from and reset() returns to: the InitialEstimate,
     *        absolute on the model [x; v; late readings; d], else 0 (the point about one:
     *        start_absolute).
     */
    ColVec<S.nxk(), T> initial_estimate{};

    /**
     * @brief Says where the estimator starts about a point: true where initial_estimate is an
     *        InitialEstimate's, which set_operating_point leaves where it is; false where it starts
     *        from the point, wherever it is.
     */
    [[no_unique_address]] StartGiven start_absolute{};

    T Ts{0}; ///< Sample time of the design [s]: one reading, and one input held, per period

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the Hessian H of the window's QP, the window full and its arrival weighted by
     *        P∞⁻¹ (positive definite), 2ρ_ε·scale_slack² on the scaled ε: formed on the call, as
     *        the estimator holds its factor by blocks and never H.
     */
    constexpr Matrix<NZ1, NZ1, T> hessian() const { return detail::mhe_hessian(*this, M_a, 0); }

    /** @brief The design in another scalar; refused (singular) when its window factor, or the weight of an InitialCovariance's P₀, does not hold in that scalar (detail::mhe_factor_holds, detail::mhe_start_holds), and never in its own scalar, where the design certified it. The factors are converted, not refactored. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        static_assert(detail::member_count<MHEResult> == 29, "MHEResult: a member added here needs a line in as<U>()");
        as_t<U> out{
            .A_con = damp::as<U>(A_con),
            .b_bound = damp::as<U>(b_bound),
            .M_a = damp::as<U>(M_a),
            .M_q = damp::as<U>(M_q),
            .M_cy = damp::as<U>(M_cy),
            .Ap_x = damp::as<U>(Ap_x),
            .Ap_y = damp::as<U>(Ap_y),
            .Ap_u = damp::as<U>(Ap_u),
            .A = damp::as<U>(A),
            .C = damp::as<U>(C),
            .window = damp::as<U>(window),
            .arrival_factor = damp::as<U>(arrival_factor),
            .limits = damp::as<U>(limits),
            .states = states,
            .softness = damp::as<U>(softness),
            .scale_state = ColVec<NXW, U>{damp::as<U>(scale_state)},
            .scale_slack = static_cast<U>(scale_slack),
            .max_iterations = max_iterations,
            .success = success,
            .status = status,
            .reading_lag = reading_lag,
            .part_period = part_period,
            .initial_estimate = damp::as<U>(initial_estimate),
            .Ts = static_cast<U>(Ts),
        };
        if constexpr (S.about_point()) {
            out.operating_point = damp::as<U>(operating_point);
            out.start_absolute = start_absolute;
        }
        if constexpr (S.recursive_arrival()) {
            out.process_factor = damp::as<U>(process_factor);
            out.reading_factor = damp::as<U>(reading_factor);
        }
        if constexpr (S.gated()) {
            out.gate = damp::as<U>(gate);
        }
        //! In the design's own scalar the factor is copied, and the design's certificate stands.
        if (out.success && !damp::is_same_v<U, T>) {
            bool holds = detail::mhe_factor_holds(out);
            if constexpr (S.start_covariance()) {
                holds = holds && detail::mhe_start_holds(out);
            }
            if (!holds) {
                out.success = false;
                out.status = DesignStatus::singular;
            }
            if constexpr (S.gated()) {
                if (holds && !damp::finite_positive(out.gate.max_nis)) {
                    out.success = false;
                    out.status = DesignStatus::invalid_parameter;
                }
            }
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
        static_assert(member_count<Design> == 29, "MHEResult: a member added here needs a line in WithoutUnboundedRows");
        const bool bounded = bounds_anything(res.limits.disturbance);
        Result     out{
            .M_a = res.M_a,
            .M_q = res.M_q,
            .M_cy = res.M_cy,
            .Ap_x = res.Ap_x,
            .Ap_y = res.Ap_y,
            .Ap_u = res.Ap_u,
            .A = res.A,
            .C = res.C,
            .window = res.window,
            .arrival_factor = res.arrival_factor,
            .process_factor = res.process_factor,
            .reading_factor = res.reading_factor,
            .gate = res.gate,
            .limits = {.state = res.limits.state},
            .states = res.states,
            .softness = res.softness,
            .scale_state = res.scale_state,
            .scale_slack = res.scale_slack,
            .max_iterations = res.max_iterations,
            .success = res.success && !bounded,
            .status = (res.success && bounded) ? design::DesignStatus::invalid_parameter : res.status,
            .reading_lag = res.reading_lag,
            .part_period = res.part_period,
            .operating_point = res.operating_point,
            .initial_estimate = res.initial_estimate,
            .start_absolute = res.start_absolute,
            .Ts = res.Ts,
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
 * @brief Write the box rows of the window QP's bounds @p b from the limits @p lim, each over the unit of its
 *        state in @p scale: the listed @p states', then d̂'s, at every window state. The design writes the
 *        first, set_limits each one after. The first @p empty window states, which a window still filling
 *        holds no sample at, are left unbounded.
 */
template<MheShape S, typename T>
constexpr void mhe_box_bounds(
    Bounds<design::MHEResult<S, T>::NI, T>&                              b,
    const damp::type_identity_t<MHELimits<mhe_held_limits_shape<S>, T>>& lim,
    const damp::array<size_t, S.nxc>&                                    states,
    const ColVec<S.nxw(), T>&                                            scale,
    size_t                                                               empty = 0
) {
    using Limits = MHELimits<mhe_held_limits_shape<S>, T>;
    constexpr size_t NXC = S.nxc;
    constexpr size_t NDC = S.ndc;
    constexpr size_t d_rows = design::MHEResult<S, T>::NIB; // d̂'s
    constexpr Limits none{};
    Limits           scaled = lim;
    for (size_t j = 0; j < NXC; ++j) { // the divisions once, not per window state
        const T unit = scale(states[j]);
        scaled.state.upper(j) = scaled_bound(lim.state.upper(j), unit);
        scaled.state.lower(j) = scaled_bound(lim.state.lower(j), unit);
    }
    for (size_t i = 0; i < NDC; ++i) {
        const T unit = scale(S.nxw() - S.nd + i);
        scaled.disturbance.upper(i) = scaled_bound(lim.disturbance.upper(i), unit);
        scaled.disturbance.lower(i) = scaled_bound(lim.disturbance.lower(i), unit);
    }
    for (size_t k = 0; k <= S.nh; ++k) {
        const auto& box = (k < empty) ? none : scaled;
        for (size_t j = 0; j < NXC; ++j) {
            b.upper((k * NXC) + j) = box.state.upper(j);
            b.lower((k * NXC) + j) = box.state.lower(j);
        }
        for (size_t i = 0; i < NDC; ++i) {
            b.upper(d_rows + (k * NDC) + i) = box.disturbance.upper(i);
            b.lower(d_rows + (k * NDC) + i) = box.disturbance.lower(i);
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
[[nodiscard]] constexpr MHELimits<L, T> mhe_limits_about(const MHELimits<L, T>& lim, const damp::array<size_t, L.nxc>& states, const ColVec<NXS, T>& x_op) {
    ColVec<L.nxc, T> listed{};
    for (size_t j = 0; j < L.nxc; ++j) {
        listed(j) = (states[j] < NXS) ? x_op(states[j]) : T{0};
    }
    return {bounds_less(lim.state, listed), lim.disturbance};
}

/**
 * @brief The covariance @p W with √ε of a variance @p v of each state added to its diagonal: invertible when
 *        W is singular (noise on fewer channels than states, the input delay states an InputDisturbance
 *        rides, which hold no noise of their own), and the same in any units when each v is in its state's.
 *        The design takes its noise so, and MHE::reset(x0, P0) its P₀.
 */
template<size_t N, typename T>
constexpr Matrix<N, N, T> with_variance_floor(Matrix<N, N, T> W, const ColVec<N, T>& v) {
    for (size_t i = 0; i < N; ++i) {
        W(i, i) += damp::sqrt(eps<T>()) * v(i);
    }
    return W;
}

/**
 * @brief The lower-triangular factor of the covariance @p P0 that an MHE of the shape @p S starts from, one
 *        row per state of its model: of the window's states, in their units @p scale, with √ε of each
 *        variance added to it, or √ε of the largest against P∞ where the variance is 0 (with_variance_floor).
 *        MHE::reset(x0, P0) and the design's InitialCovariance both take it.
 * @return None for a P₀ that is not finite, is not symmetric, or does not factor
 */
template<MheShape S, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<S.nxw(), S.nxw(), T>> mhe_start_factor(const Matrix<S.nxk(), S.nxk(), T>& P0, const ColVec<S.nxw(), T>& scale) {
    constexpr size_t N = S.nxw();
    Matrix<N, N, T>  P{};
    for (size_t r = 0; r < N; ++r) { // a covariance: the same about any point
        for (size_t c = 0; c < N; ++c) {
            P(r, c) = P0(mhe_model_index<S>(r), mhe_model_index<S>(c)) / (scale(r) * scale(c));
        }
    }
    if (!symmetric_finite(P)) {
        return damp::nullopt; // the factor reads the lower triangle alone
    }
    T            largest{0};
    ColVec<N, T> size{};
    for (size_t i = 0; i < N; ++i) {
        largest = damp::max(largest, P(i, i));
    }
    for (size_t i = 0; i < N; ++i) {
        size(i) = (P(i, i) > T{0}) ? P(i, i) : largest; // a state P₀ holds as known: the largest, in the window's units
    }
    return mat::cholesky(with_variance_floor(P, size));
}

} // namespace detail

} // namespace damp
