// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/estimation/mhe.hpp"

/**
 * @file mhe_design.hpp
 * @brief The design behind design::mhe: the state set and the window it reads from the options, the
 *        window QP's rows and factor, the model the filter runs on, then the start the options ask for
 */

#include "damp/backend.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe_types.hpp"
#include "damp/holds.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/delay_split.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

namespace detail {

using ::damp::detail::mhe_box_bounds;
using ::damp::detail::mhe_limits_about;
using ::damp::detail::mhe_model_index;
using ::damp::detail::mhe_start_factor;
using ::damp::detail::with_variance_floor;

/** @brief The options design::mhe takes after the noise: limits on states and on d̂, a QP budget, the delays, a disturbance model, a measured disturbance, the arrival's recursion, with it a gate on the readings, an operating point, and a start: the estimate, and with the recursion its covariance. */
using mhe_options = option_set<
    kind::StateLimits, needs<kind::DisturbanceLimits, kind::Disturbance>, kind::QPIterations, kind::InputDelay, kind::OutputDelay, kind::Disturbance,
    kind::MeasuredDisturbance, kind::ArrivalCost, kind::OperatingPoint, kind::InitialEstimate, needs<kind::InitialCovariance, kind::ArrivalCost>,
    needs<kind::InnovationGate, kind::ArrivalCost>>;

/** @brief The slack penalty ρ_ε of an MHE's soft rows, on ε in the states' units: 10⁵, SlackWeight's default. */
template<typename T>
inline constexpr T mhe_slack_weight = static_cast<T>(1.0e5);

/** @brief The listed states of a design::mhe call, their limits, and the softness of their rows: none without a StateLimits. */
template<size_t NXC, typename T>
struct MHEStateSet {
    MHELimits<MheShape{.nxc = NXC}, T> limits{};   ///< Their bounds (StateLimits::lower, upper)
    damp::array<size_t, NXC>           states{};   ///< The bounded states (StateLimits::states)
    Softness<NXC, T>                   softness{}; ///< Of the rows
};

/** @brief The StateLimits among @p opts in the scalar @p T, as the design holds it: none without one. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr MHEStateSet<listed_by<kind::StateLimits, Opts...>, T> mhe_state_set(const Opts&... opts) {
    constexpr size_t    NXC = listed_by<kind::StateLimits, Opts...>;
    MHEStateSet<NXC, T> out{};
    if constexpr (NXC > 0) {
        const auto limits = the<kind::StateLimits>(opts...);
        copy_states(out.states, limits);
        out.limits.state = box_of<T>(limits.lower, limits.upper);
        out.softness = damp::as<T>(limits.softness);
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/** @brief The QP budget among `opts`: QPIterations::budget, else ten times the window QP's variables and the sides of its rows. */
template<typename Result, typename... Opts>
[[nodiscard]] constexpr size_t mhe_budget_of(const Opts&... opts) {
    return option<kind::QPIterations>(QPIterations{10 * (Result::NZ1 + (2 * (Result::NIB + Result::NDB)) + Result::NS)}, opts...).max_iterations;
}

/** @brief The listed states are the plant's, each once (bad_index_lists), inside a box (invalid_parameter), and their softness finite and ≥ 0 (bad_weights); else ok. */
template<size_t NX, size_t NXC, typename T>
constexpr DesignStatus mhe_limits_status(const MHEStateSet<NXC, T>& set) {
    if (!indices_valid<NX>(set.states)) {
        return DesignStatus::bad_index_lists; // an index past the plant's states (a delay state's too) or listed twice
    }
    if (!set.limits.state.valid()) {
        return DesignStatus::invalid_parameter; // a NaN, infinite, or inverted end
    }
    if (!set.softness.valid()) {
        return DesignStatus::bad_weights; // as design::mpc's
    }
    return DesignStatus::ok;
}

/**
 * @brief The window's model: the states it estimates (the plant's, then the late readings', then a
 *        disturbance model's), its inputs (u, the measured d, then the input delay states it
 *        reads), its reading, and the noise on them as covariances, before the design regularizes
 *        them (with_variance_floor).
 */
template<size_t NXW, size_t NUW, size_t NY, typename T>
struct MHEWindow {
    Matrix<NXW, NXW, T> A{};           ///< State update
    Matrix<NXW, NUW, T> B{};           ///< Input map, [B, B_d, A on the input delay states]
    Matrix<NY, NXW, T>  C{};           ///< Reading
    Matrix<NXW, NXW, T> process{};     ///< G Q Gᵀ on the window's states
    Matrix<NY, NY, T>   measurement{}; ///< H R Hᵀ
    T                   Ts{};          ///< Sample time

    damp::array<size_t, NY> reading_lag{}; ///< Samples from the state each reading is of to its arrival
    damp::array<size_t, NY> part_period{}; ///< 1 for a reading taken within a period (its state is the window's), 0 for one taken at a sample
};

/**
 * @brief The window of a model of the shape @p S, the filter's NXK states: the input delay states the
 *        runtime holds, which start after the plant's, become inputs after u and the measured channel
 *        @p Bm, and the rest, the plant, the first delay state of each late reading, then a disturbance
 *        model's d, are the window's (`S.nxw()` states).
 *
 * An input delay state holds a command already sent, with no noise and nothing that moves it but
 * the next command, so the window reads it rather than estimating it; its rows of A, B, and the noise
 * are dropped, and the reading has none on it (C's columns there are the plant's D, zero for MHE).
 * Where the window estimates them (an InputDisturbance adds d to u on its way through them) the
 * runtime holds none, `S.nxd()` is 0, and the window is the model.
 */
template<MheShape S, size_t NXK, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr auto mhe_window_of(const StateSpace<NXK, S.nu, S.ny, T, NW, NV>& model, const KalmanNoise<NW, NV, T>& noise, const Matrix<NXK, S.nm, T>& Bm) {
    constexpr size_t NXW = S.nxw();
    constexpr size_t NXD = S.nxd();
    constexpr size_t NU = S.nu;
    constexpr size_t NM = S.nm;
    constexpr size_t NY = S.ny;
    static_assert(NXK == S.nxk(), "The model is the design's: the plant, its delay states, then d.");
    const Matrix<NXK, NXK, T>            Wq = model.G * noise.Q * model.G.t();
    MHEWindow<NXW, NU + NM + NXD, NY, T> out{.measurement = model.H * noise.R * model.H.t(), .Ts = model.Ts};
    const auto                           at = [](size_t c) { return mhe_model_index<S>(c); };
    for (size_t r = 0; r < NXW; ++r) {
        for (size_t c = 0; c < NXW; ++c) {
            out.A(r, c) = model.A(at(r), at(c));
            out.process(r, c) = Wq(at(r), at(c));
        }
        for (size_t j = 0; j < NU; ++j) {
            out.B(r, j) = model.B(at(r), j);
        }
        for (size_t j = 0; j < NM; ++j) {
            out.B(r, NU + j) = Bm(at(r), j);
        }
        for (size_t j = 0; j < NXD; ++j) {
            out.B(r, NU + NM + j) = model.A(at(r), S.nx + j);
        }
    }
    for (size_t i = 0; i < NY; ++i) {
        for (size_t c = 0; c < NXW; ++c) {
            out.C(i, c) = model.C(i, at(c));
        }
    }
    return out;
}

/**
 * @brief The window @p w of a model whose readings arrive late, each read at the window state it is of
 *
 * The model carries each reading on its way in delay states: the first loads the reading taken
 * during the period before, the others shift it on. A shift holds no noise, and neither does the
 * first state of a reading taken at a sample, C·x of an earlier state. As unknowns they would
 * cost the QP and say nothing more. So the window has none of them: a
 * reading taken at a sample reads C at the state it was taken at, d samples before it arrives, and
 * one taken within a period reads the delay state it loaded, which holds the noise of the part of
 * the period before it, one sample less before it arrives. The slot of that state on an output with
 * no part of a period is an unknown nothing reads.
 *
 * Readings that arrive together with correlated noise but are of different states are weighed as
 * independent.
 *
 * @param out_delays Each output's delay, d·Ts + τ
 */
template<size_t ND, size_t NXW, size_t NUW, size_t NY, typename T>
[[nodiscard]] constexpr MHEWindow<NXW, NUW, NY, T> read_where_taken(MHEWindow<NXW, NUW, NY, T> w, const damp::array<DelaySplit<T>, NY>& out_delays) {
    constexpr size_t slot = NXW - ND - NY; // the first late-reading state of each output
    for (size_t i = 0; i < NY; ++i) {
        const bool part = out_delays[i].fraction > T{0};
        w.reading_lag[i] = out_delays[i].whole;
        w.part_period[i] = part ? 1 : 0;
        for (size_t c = 0; c < NXW; ++c) {
            w.C(i, c) = part ? ((c == slot + i) ? T{1} : T{0}) : w.A(slot + i, c); // what the delay state loads, C·x at the sample
        }
        if (!part) {
            for (size_t c = 0; c < NXW; ++c) {
                w.A(slot + i, c) = T{0};
                w.process(slot + i, c) = T{0};
                w.process(c, slot + i) = T{0};
            }
            for (size_t c = 0; c < NUW; ++c) {
                w.B(slot + i, c) = T{0};
            }
            w.process(slot + i, slot + i) = T{1}; // any variance: nothing reads it, and the window holds it in its own unit
        }
    }
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NY; ++j) {
            w.measurement(i, j) = (w.reading_lag[i] == w.reading_lag[j]) ? w.measurement(i, j) : T{0};
        }
    }
    return w;
}

/**
 * @brief A variance of each state of the window @p w, in the state's own units: what its noise
 *        gives it in a sample, or for a state with no noise of its own what the states that drive it give
 *        it. One that no noise reaches takes the size that would show, beside the noise, in the states it
 *        drives and the readings of it. 1 for a state nothing reads.
 *
 * It sizes the noise the design adds to a noise-free state. A size read from the other states' noise
 * alone would depend on the units.
 */
template<size_t NXW, size_t NUW, size_t NY, typename T>
constexpr ColVec<NXW, T> window_noise_size(const MHEWindow<NXW, NUW, NY, T>& w) {
    ColVec<NXW, T> size{}; // the standard deviations
    for (size_t i = 0; i < NXW; ++i) {
        size(i) = damp::sqrt(w.process(i, i));
    }
    for (size_t pass = 1; pass < NXW; ++pass) { // from the states that drive it
        const ColVec<NXW, T> from = size;
        for (size_t i = 0; i < NXW; ++i) {
            for (size_t j = 0; from(i) == T{0} && j < NXW; ++j) {
                size(i) += damp::abs(w.A(i, j)) * from(j);
            }
        }
    }
    for (size_t pass = 0; pass < NXW; ++pass) { // from the states it drives, and the readings
        const ColVec<NXW, T> from = size;
        for (size_t i = 0; i < NXW; ++i) {
            if (from(i) > T{0}) {
                continue;
            }
            T shows{0}; // in standard deviations per unit of the state
            for (size_t j = 0; j < NXW; ++j) {
                shows += (from(j) > T{0}) ? (damp::abs(w.A(j, i)) / from(j)) : T{0};
            }
            for (size_t k = 0; k < NY; ++k) {
                shows += (w.measurement(k, k) > T{0}) ? (damp::abs(w.C(k, i)) / damp::sqrt(w.measurement(k, k))) : T{0};
            }
            size(i) = (shows > T{0}) ? (T{1} / shows) : T{0};
        }
    }
    for (size_t i = 0; i < NXW; ++i) {
        size(i) = (size(i) > T{0}) ? (size(i) * size(i)) : T{1};
    }
    return size;
}

/**
 * @brief A variance of each reading of the window @p w, in the reading's own units: its noise, or for a
 *        reading taken as exact (R of 0) what the sizes @p x_size of the states it sees
 *        (window_noise_size) make of it, (Σ_c |C(i, c)|·√x_size(c))². 1 for one that sees no state, whose
 *        weight reaches nothing.
 */
template<size_t NXW, size_t NUW, size_t NY, typename T>
constexpr ColVec<NY, T> reading_noise_size(const MHEWindow<NXW, NUW, NY, T>& w, const ColVec<NXW, T>& x_size) {
    ColVec<NY, T> size{};
    for (size_t i = 0; i < NY; ++i) {
        T seen{0}; // a standard deviation
        for (size_t c = 0; c < NXW; ++c) {
            seen += damp::abs(w.C(i, c)) * damp::sqrt(x_size(c));
        }
        const T of_states = (seen > T{0}) ? (seen * seen) : T{1};
        size(i) = (w.measurement(i, i) > T{0}) ? w.measurement(i, i) : of_states;
    }
    return size;
}

/** @brief D⁻¹·@p M·D′, D = diag(2^@p row) and D′ = diag(2^@p col): exact. */
template<size_t N, size_t M, typename T>
constexpr Matrix<N, M, T> in_units(Matrix<N, M, T> m, const damp::array<int, N>& row, const damp::array<int, M>& col) {
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < M; ++j) {
            m(i, j) = mat::detail::scale_by_pow2(m(i, j), col[j] - row[i]);
        }
    }
    return m;
}

/**
 * @brief The factors of what the readings say of each window state as the first with a sample, Πₖ = GₖGₖᵀ
 *        (WindowFactor::first with a RecursiveArrival): one backward pass, on factors alone
 *
 * The recursion of Πₖ is @f$ G_{k-1} G_{k-1}^\top = K K^\top + V_{k-1} @f$, K what the readings after state
 * k − 1 say of it (readings_before), each factor from orthogonal reflections (triangularize). Πₖ of a window with few samples is
 * singular, and it does not always factor once it is formed.
 *
 * @see "Factorization Methods for Discrete Sequential Estimation" (Bierman, 1977): the square-root information
 *      filter, which carries G
 * @return false if the weight W does not factor
 */
template<typename Result>
[[nodiscard]] constexpr bool form_reading_factors(Result& art) {
    using T = Result::scalar;
    constexpr size_t N = Result::NXW;
    const auto       LW = mat::cholesky(art.M_q);
    if (!LW) {
        return false;
    }
    Matrix<N, N, T> G{};
    for (size_t k = Result::shape.nh + 1; k-- > 0;) {
        add_readings(G, mhe_arrived_readings(art, k), art.reading_factor); // G comes in as K, from the readings after state k
        art.window.first[k] = G;
        if (k > 0) {
            G = readings_before(G, *LW, art.A);
        }
    }
    if constexpr (Result::shape.gated()) {
        art.gate.process_weight = *LW; // what a tick forms the blocks from when a reading is missing
    }
    return true;
}

/**
 * @brief The window's factor (WindowFactor), from the weights and the maps @p art holds: one backward
 *        pass over its states.
 * @return false if a block does not factor (Q⁻¹ not positive definite to its rounding, or not finite), the
 *         first state's of a window still filling among them
 */
template<typename Result>
[[nodiscard]] constexpr bool form_window_factor(Result& art) {
    using T = Result::scalar;
    using Block = Matrix<Result::NXW, Result::NXW, T>;
    const Block WA = art.M_q * art.A;
    Block       info = mhe_readings_weight(art, Result::shape.nh);
    if constexpr (Result::shape.recursive_arrival()) {
        if (!form_reading_factors(art)) {
            return false;
        }
    }
    const auto hold_first = [&art](size_t k, const Block& information) { // the block of state k as the window's first
        if constexpr (Result::shape.recursive_arrival()) {
            return k > 0 || factor_hessian(Block(art.M_a + information)).has_value(); // its tick factors with the weight in force, a full window's first with the design's
        } else {
            const auto first = factor_hessian(Block(art.M_a + information));
            if (!first) {
                return false;
            }
            art.window.first[k] = *first;
            return true;
        }
    };
    for (size_t k = Result::shape.nh; k > 0; --k) {
        info = static_cast<T>(0.5) * Block(info + info.transpose());
        if (!hold_first(k, info)) {
            return false;
        }
        const auto S = factor_hessian(Block(art.M_q + info));
        if (!S) {
            return false;
        }
        art.window.later[k - 1] = *S;
        const auto forward = [&S](const Block& M) { // L⁻¹·M, by columns
            Block out{};
            for (size_t c = 0; c < Result::NXW; ++c) {
                ColVec<Result::NXW, T> v{};
                for (size_t r = 0; r < Result::NXW; ++r) {
                    v(r) = M(r, c);
                }
                v = S->forward(v);
                for (size_t r = 0; r < Result::NXW; ++r) {
                    out(r, c) = v(r);
                }
            }
            return out;
        };
        art.window.step[k - 1] = forward(WA);
        info = mhe_readings_weight(art, k - 1) + Block(forward(info * art.A).transpose() * art.window.step[k - 1]);
    }
    if (!hold_first(0, static_cast<T>(0.5) * Block(info + info.transpose()))) {
        return false;
    }
    if constexpr (Result::NS > 0) {
        art.window.slack = T{1} / (damp::sqrt(T{2} * mhe_slack_weight<T>) * art.scale_slack);
    }
    return true;
}

/**
 * @brief The rows of the window QP, at every window state, each on one window state x_i/s_i, s_i its
 *        unit (scale_state): on the listed states, with the slack ε = s_ε·ε′,
 *        lower/s_i − (V⁻s_ε/s_i)ε′ ≤ x_i/s_i ≤ upper/s_i + (V⁺s_ε/s_i)ε′, which is
 *        lower − V⁻ε ≤ x_i ≤ upper + V⁺ε; on a disturbance model's d, hard,
 *        lower/s_i ≤ d_i/s_i ≤ upper/s_i; then −ε′ ≤ 0. None without a StateLimits or a disturbance
 *        model, and the rows on d̂ unbounded (skipped) without a DisturbanceLimits, until set_limits
 *        bounds them. The slack's s_ε comes first, which its cost reads too (form_window_factor).
 */
template<typename Result>
constexpr void mhe_rows(Result& art) {
    using T = Result::scalar;
    constexpr size_t NXC = Result::shape.nxc;
    constexpr size_t ND = Result::shape.nd;
    constexpr size_t NDC = Result::shape.ndc;
    constexpr size_t NH = Result::shape.nh;
    ColVec<NXC, T>   units{};
    for (size_t j = 0; j < NXC; ++j) {
        units(j) = art.scale_state(art.states[j]);
    }
    art.scale_slack = slack_scale(softest_row(art.softness, units)); // the slack's cost and its rows both read it
    if constexpr (NXC > 0) {
        for (size_t k = 0; k <= NH; ++k) {
            for (size_t j = 0; j < NXC; ++j) {
                const size_t col = (k * Result::NXW) + art.states[j];
                const size_t row = (k * NXC) + j;
                art.A_con.A(row, col) = T{1};
                const T unit = art.scale_slack / units(j); // x ≤ upper + V·ε, scaled
                art.A_con.A(row, Result::NV) = -art.softness.upper(j) * unit;
                art.A_con.lower_offset(row) = -(art.softness.upper(j) + art.softness.lower(j)) * unit;
            }
        }
        art.A_con.A(Result::NIB + Result::NDB, Result::NV) = T{-1}; // −ε′ ≤ 0
        art.b_bound.upper(Result::NIB + Result::NDB) = T{0};
    }
    for (size_t k = 0; k <= NH; ++k) {
        for (size_t i = 0; i < NDC; ++i) {
            const size_t col = (k * Result::NXW) + (Result::NXW - ND) + i; // d, last in the window state
            const size_t row = Result::NIB + (k * NDC) + i;
            art.A_con.A(row, col) = T{1};
        }
    }
    mhe_box_bounds<Result::shape>(art.b_bound, art.limits, art.states, art.scale_state);
}

/**
 * @brief The window QP of @p art on the window's model `w`: the arrival filter, the units the window
 *        holds its states in, then on those the weights, the gradient map, the factors a
 *        RecursiveArrival runs on, the rows on the listed states and on d̂ (mhe_rows), and the window's
 *        factor (form_window_factor).
 *
 * The unit of a state is the power of two at or below its standard deviation in P∞, so the QP's
 * unknowns and the blocks of its Hessian do not depend on the plant's units, nor does the floor
 * that regularizes a state without noise (with_variance_floor): √ε of its own size (window_noise_size) in
 * the filter, and on the window's weight also √ε of the largest noise, each in the state's unit. A reading
 * taken as exact gets √ε of what the states it sees are worth in its own units (reading_noise_size).
 */
template<typename Result, size_t NXW, size_t NUW, size_t NY, typename T>
[[nodiscard]] constexpr Result mhe_window(Result art, MHEWindow<NXW, NUW, NY, T> w) {
    T    w_max{0};
    T    r_max{0};
    bool variances = true;
    for (size_t i = 0; i < NXW; ++i) {
        variances &= damp::finite_non_negative(w.process(i, i));
        w_max = damp::max(w_max, w.process(i, i));
    }
    for (size_t i = 0; i < NY; ++i) {
        variances &= damp::finite_non_negative(w.measurement(i, i));
        r_max = damp::max(r_max, w.measurement(i, i));
    }
    if (!variances || !damp::finite_positive(w_max) || !damp::finite_positive(r_max)) {
        return set_status(art, DesignStatus::bad_weights); // a zero covariance, or one with a negative variance
    }
    const ColVec<NXW, T> x_size = window_noise_size(w);
    w.measurement = with_variance_floor(w.measurement, reading_noise_size(w, x_size));
    w.process = with_variance_floor(w.process, x_size);

    // The arrival filter, on the plant's units, and from its P∞ the window's units.
    const StateSpace<NXW, NUW, NY, T, NXW, NY> sys_noise{.A = w.A, .B = w.B, .C = w.C, .Ts = w.Ts};
    auto                                       kf = kalman(sys_noise, KalmanNoise{.Q = w.process, .R = w.measurement});
    if (!kf.success) {
        return set_status(art, kf.status);
    }
    damp::array<int, NXW>           unit{};
    constexpr damp::array<int, NUW> input{}; // the inputs and the readings stay in the plant's units
    constexpr damp::array<int, NY>  reading{};
    for (size_t i = 0; i < NXW; ++i) {
        unit[i] = mat::detail::binary_exponent(damp::sqrt(damp::max(kf.P(i, i), T{0})));
        art.scale_state(i) = mat::detail::scale_by_pow2(T{1}, unit[i]);
    }
    damp::array<int, NXW> inverse{};
    for (size_t i = 0; i < NXW; ++i) {
        inverse[i] = -unit[i];
    }
    w.A = in_units(w.A, unit, unit);
    w.B = in_units(w.B, unit, input);
    w.C = in_units(w.C, reading, unit);
    w.process = in_units(w.process, unit, inverse);
    kf.P = in_units(kf.P, unit, inverse);
    kf.M = in_units(kf.M, unit, reading);

    // Weights: W_q = Q⁻¹, W_r = R⁻¹, W_a = P∞⁻¹ (steady-state Kalman covariance), on the noise
    // as it reaches the window's states and the outputs.
    T w_top{0};
    for (size_t i = 0; i < NXW; ++i) {
        w_top = damp::max(w_top, w.process(i, i));
    }
    const auto Wq = mat::solve(with_variance_floor(w.process, filled_vector<NXW>(w_top)), Matrix<NXW, NXW, T>::identity());
    const auto Wr = mat::solve(w.measurement, Matrix<NY, NY, T>::identity());
    if (!Wq || !Wr) {
        return set_status(art, DesignStatus::bad_weights); // an indefinite covariance
    }
    const auto Wa = mat::solve(kf.P, Matrix<NXW, NXW, T>::identity());
    const auto S_inf = mat::cholesky(kf.P);
    const auto Gamma = mat::cholesky(w.process);
    const auto Lr = mat::cholesky(w.measurement);
    if (!Wa || !S_inf || !Gamma || !Lr) {
        return set_status(art, DesignStatus::singular);
    }

    art.reading_lag = w.reading_lag;
    art.part_period = w.part_period;

    // The weights, and the gradient map for the runtime.
    art.M_a = T{2} * *Wa;
    art.M_q = T{2} * *Wq;
    art.M_cy = T{2} * (w.C.transpose() * *Wr);

    // Arrival prior: one steady-state Kalman step over the sample leaving the window.
    art.Ap_x = w.A * (Matrix<NXW, NXW, T>::identity() - (kf.M * w.C));
    art.Ap_y = w.A * kf.M;
    art.Ap_u = w.B;
    art.A = w.A;
    art.C = w.C;
    art.arrival_factor = *S_inf;
    if constexpr (Result::shape.recursive_arrival()) {
        art.process_factor = *Gamma;
        art.reading_factor = *Lr;
    }

    mhe_rows(art);

    // The window's factor holds the first state's blocks too, M_a + Πₖ, of the full window and of each shorter one while
    // it fills: the last pivot of one can be lost to rounding where every other block and H keep theirs, and that window
    // would not solve. And chol(H), which the window's own factor implies in exact arithmetic but not to its rounding: of random
    // float windows far out of scale, a quarter of those that its factor takes and chol(H) refuses gave an estimate
    // more than 1 % off the window's exact answer, against 3 % of those that both take (#660).
    if (!form_window_factor(art) || !mat::cholesky(art.hessian())) {
        return set_status(art, DesignStatus::singular);
    }
    return set_status(art, DesignStatus::ok);
}

/**
 * @brief @p art with the model that its gate weighs a late reading on (MheLateModel): that of the design's filter,
 *        @p model, less the input delay states the runtime holds, with P∞ of that filter as its start
 *
 * Its reading noise is the window's, so that the gate and the window weigh a reading alike.
 */
template<typename Result, size_t NXK, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr Result mhe_with_late_model(Result art, const StateSpace<NXK, NU, NY, T, NW, NV>& model, const KalmanNoise<NW, NV, T>& noise) {
    constexpr MheShape S = Result::shape;
    constexpr size_t   N = S.nxg();
    constexpr size_t   NX = S.nx;
    constexpr size_t   NXD = S.nxd();
    const auto         at = [](size_t c) { return (c < NX) ? c : (c + NXD); };
    if (!art.success) {
        return art;
    }
    const Matrix<NXK, NXK, T>       Wq = model.G * noise.Q * model.G.t();
    Matrix<N, N, T>                 process{};
    StateSpace<N, NU, NY, T, N, NY> sys{.A = Matrix<N, N, T>{}, .B = Matrix<N, NU, T>{}, .C = Matrix<NY, N, T>{}, .Ts = model.Ts};
    for (size_t c = 0; c < N; ++c) {
        for (size_t r = 0; r < N; ++r) {
            sys.A(r, c) = model.A(at(r), at(c));
            process(r, c) = Wq(at(r), at(c));
        }
        for (size_t i = 0; i < NY; ++i) {
            sys.C(i, c) = model.C(i, at(c));
        }
    }
    const auto kf = kalman(sys, KalmanNoise{.Q = process, .R = Matrix<NY, NY, T>(art.reading_factor * art.reading_factor.transpose())});
    if (!kf.success) {
        return set_status(art, kf.status);
    }
    auto& late = art.gate.late;
    late.A = sys.A;
    late.C = sys.C;
    if (!factor_covariance(process, late.process_factor) || !factor_covariance(kf.P, late.start_factor)) {
        return set_status(art, DesignStatus::singular);
    }
    return art;
}

/** @brief The window spans a period: at least 1 step, 0 where the call left it out. */
template<size_t NH>
inline constexpr bool mhe_horizon = NH >= 1;

/**
 * @brief design::mhe on the discrete @p model a filter design is on (mhe_filter_model(): the plant's
 *        own, or sampled_filter_model()'s, its delay states after the plant's, then a disturbance
 *        model's d), its noise inputs G and H given (noise_model), a measured disturbance's channel
 *        @p Bm on it: the checks, then the window (mhe_window_of, mhe_window).
 *
 * @param out_delays Each output's delay as discretize split it, d·Ts + τ (none: zeros)
 * @param feedthrough_free The plant has no feedthrough, D = 0 (a delayed model holds the plant's D
 *                         in its C on the input delay states)
 */
template<MheShape S, size_t NXK, typename T, size_t NW, size_t NV>
constexpr MHEResult<S, T> mhe_on_model(
    const StateSpace<NXK, S.nu, S.ny, T, NW, NV>& model,
    const KalmanNoise<NW, NV, T>&                 noise,
    const damp::optional<Matrix<NXK, S.nm, T>>&   Bm,
    bool                                          feedthrough_free,
    const MHEStateSet<S.nxc, T>&                  set,
    const Bounds<S.nd, T>&                        disturbance,
    const damp::array<DelaySplit<T>, S.ny>&       out_delays,
    size_t                                        budget
) {
    using Result = MHEResult<S, T>;
    static_assert(mhe_horizon<S.nh>, "The estimation window must cover at least two states.");
    static_assert(NXK == S.nxk(), "The model is the design's: the plant, its delay states, then d.");
    Result art{};
    art.limits.state = set.limits.state;
    art.limits.disturbance = disturbance;
    art.states = set.states;
    art.softness = set.softness;
    art.max_iterations = budget;

    if (!damp::finite_positive(model.Ts)) {
        return set_status(art, DesignStatus::invalid_sample_time); // a discrete plant here; a continuous one takes mhe(plant, Ts, …)
    }
    art.Ts = model.Ts;
    if (const DesignStatus st = filter_model_status(model, noise.Q, noise.R); st != DesignStatus::ok) {
        return set_status(art, st);
    }
    if (const auto st = mhe_limits_status<S.nx>(set); st != DesignStatus::ok) {
        return set_status(art, st);
    }
    if (!disturbance.valid()) {
        return set_status(art, DesignStatus::invalid_parameter); // an end NaN or ±Inf, or a lower end above its upper one
    }
    if (art.max_iterations == 0) {
        return set_status(art, DesignStatus::invalid_parameter); // QPIterations{0}: not one active-set step, as design::mpc
    }
    if (!feedthrough_free || !mat::all_of(model.D, [](T v) { return v == T{0}; })) {
        return set_status(art, DesignStatus::bad_weights); // feedthrough unsupported
    }
    if (!Bm) {
        return set_status(art, DesignStatus::non_finite_model); // a non-finite B_d
    }
    const auto w = mhe_window_of<S>(model, noise, *Bm);
    if constexpr (S.nod > 0) {
        const Result out = mhe_window(art, read_where_taken<S.nd>(w, out_delays));
        if constexpr (S.gated()) {
            return mhe_with_late_model(out, model, noise);
        } else {
            return out;
        }
    } else {
        static_cast<void>(out_delays);
        return mhe_window(art, w);
    }
}

/**
 * @brief Who holds the input delay states of design::mhe with @p Opts: the runtime always, but where
 *        an InputDisturbance adds d to u on its way through them, which the window then estimates.
 */
template<typename... Opts>
inline constexpr InputDelayStates mhe_input_delay_states = (instance_of<option_t<kind::Disturbance, detail::Absent, Opts...>, InputDisturbance>
                                                            && (input_delay_states<option_t<kind::InputDelay, NoDelay, Opts...>> > 0))
                                                             ? InputDelayStates::estimated
                                                             : InputDelayStates::held;

/** @brief The shape of design::mhe<NH> on the plant @p Sys with @p Opts, holding @p Parts (Holds::point about an operating point) and what a RecursiveArrival among them holds. */
template<StateSpaceModel Sys, size_t NH, Holds Parts, typename... Opts>
inline constexpr MheShape mhe_shape_of = MheShape{
    .nx = Sys::states,
    .nu = Sys::inputs,
    .ny = Sys::outputs,
    .nh = NH,
    .nd = disturbance_states_in<Sys, Opts...>,
    .nm = option_t<kind::MeasuredDisturbance, MeasuredDisturbance<Sys::states, 0>, Opts...>::inputs,
    .nid = input_delay_states<option_t<kind::InputDelay, NoDelay, Opts...>>,
    .nod = output_delay_states<PlantDelays<NoDelay, option_t<kind::OutputDelay, NoDelay, Opts...>>>,
    .nxc = listed_by<kind::StateLimits, Opts...>,
    .delay = mhe_input_delay_states<Opts...>,
    .parts = Parts | part_if(option_count<kind::ArrivalCost, Opts...> > 0, Holds::recursive_arrival) | part_if(option_count<kind::InitialCovariance, Opts...> > 0, Holds::start_covariance)
           | part_if(option_count<kind::InnovationGate, Opts...> > 0, Holds::innovation_gate),
};

/** @brief An InitialCovariance of an MHE of the shape @p S has one row per state of its model, as MHE::reset(x0, P0) takes it. */
template<MheShape S, typename Covariance>
inline constexpr bool mhe_covariance_fits = Covariance::states == S.nxk();

/**
 * @brief @p out with the covariance of the InitialCovariance among @p opts as what its arrival starts from
 *        (arrival_factor), P∞ without one
 *
 * A size other than the model's states does not compile. One that is no covariance (mhe_start_factor) is
 * refused with invalid_parameter, as design::kalman refuses it, and one whose weight the design's scalar loses
 * on the first sample (mhe_start_holds) with singular, as `.as<U>()` refuses one that U loses. Both are the
 * tests of MHE::reset(x0, P0).
 */
template<typename Result, typename... Opts>
[[nodiscard]] constexpr Result mhe_with_covariance(Result out, const Opts&... opts) {
    if constexpr (Result::shape.start_covariance()) {
        using T = Result::scalar;
        constexpr MheShape S = Result::shape;
        constexpr bool     kSized = mhe_covariance_fits<S, option_t<kind::InitialCovariance, detail::Absent, Opts...>>;
        static_assert(
            kSized,
            "An MHE's InitialCovariance has one row per state of its model, as reset(x0, P0) takes it: "
            "the plant's states, then the input delay states, the late readings', and d, as state() reports them."
        );
        if constexpr (kSized) {
            if (!out.success) {
                return out; // its reason stands, and it has no units to hold P0 in
            }
            const auto start = mhe_start_factor<S>(damp::as<T>(the<kind::InitialCovariance>(opts...).P0), out.scale_state);
            if (!start) {
                return refused<Result>(DesignStatus::invalid_parameter);
            }
            out.arrival_factor = *start;
            if (!mhe_start_holds(out)) {
                return refused<Result>(DesignStatus::singular);
            }
            if constexpr (S.gated() && S.nod > 0) {
                const auto on_late = mhe_gate_start<S>(damp::as<T>(the<kind::InitialCovariance>(opts...).P0));
                if (!on_late) {
                    return refused<Result>(DesignStatus::invalid_parameter);
                }
                out.gate.late.start_factor = *on_late;
            }
        }
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/** @brief @p out with the threshold of the InnovationGate among @p opts: refused (invalid_parameter) where it is not finite and positive in the design's scalar, and as it is without one. */
template<typename Result, typename... Opts>
[[nodiscard]] constexpr Result mhe_with_gate(Result out, const Opts&... opts) {
    if constexpr (Result::shape.gated()) {
        out.gate.max_nis = static_cast<typename Result::scalar>(the<kind::InnovationGate>(opts...).max_nis);
        if (out.success && !damp::finite_positive(out.gate.max_nis)) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/**
 * @brief @p out with the start of the InitialEstimate among @p opts, as given: absolute, on the model
 *        [x; v; late readings; d], as MHE::reset(x0) takes it, and about a point marked as one that
 *        stays where it is (start_absolute), and with that of the InitialCovariance (mhe_with_covariance).
 *        Without an InitialEstimate its start is 0, or the point about one. A count other than the model's
 *        states does not compile, and an entry that is not finite in the design's scalar is refused
 *        (invalid_parameter).
 */
template<typename Result, typename... Opts>
[[nodiscard]] constexpr Result mhe_started(Result out, const Opts&... opts) {
    if constexpr (option_count<kind::InitialEstimate, Opts...> > 0) {
        using T = typename Result::scalar;
        using Given = option_t<kind::InitialEstimate, InitialEstimate<Result::shape.nxk(), T>, Opts...>;
        static_assert(
            Given::parameters == Result::shape.nxk(),
            "An MHE's InitialEstimate gives each state of its model a start, as reset(x0) takes it: "
            "the plant's states, then the input delay states, the late readings', and d, as state() reports them."
        );
        if constexpr (Given::parameters == Result::shape.nxk()) {
            const auto given = the<kind::InitialEstimate>(opts...);
            for (size_t i = 0; i < Result::shape.nxk(); ++i) {
                out.initial_estimate(i) = static_cast<T>(given.values[i]);
            }
            if (out.success && !mat::all_of(out.initial_estimate, [](T v) { return damp::isfinite(v); })) {
                return refused<Result>(DesignStatus::invalid_parameter);
            }
            if constexpr (Result::shape.about_point()) {
                out.start_absolute = true; // set_operating_point leaves it where it is
            }
        }
    } else {
        (static_cast<void>(opts), ...);
    }
    return mhe_with_gate(mhe_with_covariance(out, opts...), opts...);
}

/**
 * @brief The discrete model design::mhe's window is on and its noise, those design::kalman's filter
 *        is on with the same options: the plant's own (@p D plant, which mhe_on_model checks),
 *        sampled_filter_model()'s at @p Ts, and with a disturbance model @p spec
 *        disturbance_filter_model()'s on [x; d].
 */
template<Domain D, StateSpaceModel Sys, typename Spec, typename Delay>
[[nodiscard]] constexpr auto mhe_filter_model(
    const Sys&                                                                             sys,
    typename Sys::scalar                                                                   Ts,
    const KalmanNoise<Sys::process_noises, Sys::measurement_noises, typename Sys::scalar>& noise,
    const Spec&                                                                            spec,
    const Delay&                                                                           delay
) {
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    constexpr size_t NW = Sys::process_noises;
    using T = Sys::scalar;
    if constexpr (disturbance_states<Spec, NU, NY, NW> > 0) {
        return disturbance_filter_model<D>(sys, Ts, noise, spec, delay);
    } else if constexpr (D == Domain::plant) {
        static_cast<void>(Ts);
        static_cast<void>(spec);
        static_cast<void>(delay);
        return FilterModel<Sys::states, NU, NY, T, NW, Sys::measurement_noises>{.sys = sys, .noise = noise};
    } else {
        static_cast<void>(spec);
        return sampled_filter_model(sys, Ts, noise, delay);
    }
}

/** @brief Each output's delay among `opts` as discretize splits it, d·Ts + τ: none without an OutputDelay, or for one the model was refused for. */
template<size_t NY, typename T, typename... Opts>
[[nodiscard]] constexpr damp::array<DelaySplit<T>, NY> output_delays_of(T Ts, const Opts&... opts) {
    if constexpr (option_count<kind::OutputDelay, Opts...> > 0) {
        using Late = option_t<kind::OutputDelay, NoDelay, Opts...>;
        const auto split = channel_delay_splits<NY>(the<kind::OutputDelay>(opts...).seconds, Ts, output_delay_states<PlantDelays<NoDelay, Late>>);
        return split ? *split : damp::array<DelaySplit<T>, NY>{};
    } else {
        static_cast<void>(Ts);
        (static_cast<void>(opts), ...);
        return {};
    }
}

/** @brief A measured disturbance's channel on the model before d (measured_channel), on the model with @p ND disturbance states after: none on d's rows, which it does not move. */
template<size_t ND, size_t NXE, size_t NM, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NXE + ND, NM, T>> on_disturbance_model(const damp::optional<Matrix<NXE, NM, T>>& Bm) {
    if (!Bm) {
        return damp::nullopt;
    }
    Matrix<NXE + ND, NM, T> out{};
    for (size_t r = 0; r < NXE; ++r) {
        for (size_t c = 0; c < NM; ++c) {
            out(r, c) = (*Bm)(r, c);
        }
    }
    return out;
}

/**
 * @brief design::mhe with its @p noise and its trailing options, in the plant's own domain (@p D
 *        plant) or at @p Ts, about the operating point @p point (point_of's: an OperatingPoint, or
 *        NoPoint). The window is the deviation model's: about a point its rows are the StateLimits
 *        less x_op, as a design on deviations by hand would take them, and the result's limits stay
 *        absolute.
 */
template<Domain D, size_t NH, StateSpaceModel Sys, typename Point, typename... Opts>
[[nodiscard]] constexpr auto mhe_with(
    const Sys&              sys,
    typename Sys::scalar    Ts,
    const plant_noise<Sys>& noise,
    const Point&            point,
    const Opts&... opts
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    static_assert(
        option_count<kind::KalmanNoise, Opts...> == 0,
        "mhe takes its noise once, as the argument after the plant (and Ts): mhe<NH>(plant, kTs, KalmanNoise{.Q = ..., .R = ...}, opts...)."
    );
    if constexpr (option_count<kind::KalmanNoise, Opts...> == 0) {
        check_planned_states<Opts...>();
        mhe_options::check<Opts...>();
    }
    constexpr MheShape S = mhe_shape_of<Sys, NH, part_if(has_point<Point>, Holds::point), Opts...>;
    using Result = MHEResult<S, T>;
    using Measured = option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>;
    constexpr bool kModelFits = check_delays<D, Opts...>() && mhe_options::met<Opts...> && check_disturbance<Sys, Walk::read, Opts...>()
                             && damp::is_same_v<Measured, MeasuredDisturbance<NX, Measured::inputs, T>>; // measured_of says why not
    const auto     set = mhe_state_set<T>(opts...);
    const auto     budget = mhe_budget_of<Result>(opts...);
    const auto     measured = measured_of<NX, T>(opts...);
    const auto     delay = delays_of(opts...);
    const auto     no_feedthrough = mat::all_of(sys.D, [](T v) { return v == T{0}; });
    if constexpr (!kModelFits) {
        static_cast<void>(Ts);
        static_cast<void>(noise);
        static_cast<void>(set);
        static_cast<void>(budget);
        static_cast<void>(measured);
        static_cast<void>(delay);
        static_cast<void>(no_feedthrough);
        static_cast<void>(point);
        return Result{}; // the message says why: nothing further
    } else {
        const auto m = mhe_filter_model<D>(noise_model(sys), Ts, noise, option<kind::Disturbance>(detail::Absent{}, opts...), delay);
        if (m.status != DesignStatus::ok) {
            return refused<Result>(m.status); // a bad plant or Ts, a non-finite entry, a delay discretize refuses, an overflow, or an augment not detectable
        }
        const auto Bm = on_disturbance_model<S.nd>(measured_channel<D>(sys, Ts, measured, delay));
        const auto out_delays = output_delays_of<NY>(Ts, opts...);
        const auto d_limits = disturbance_limits_of<S.nd, T>(option<kind::DisturbanceLimits>(Absent{}, opts...));
        if constexpr (has_point<Point>) {
            MHEStateSet<S.nxc, T> about = set;
            about.limits = mhe_limits_about(set.limits, set.states, point.x); // the window's rows on deviations, as a design by hand on them
            Result out = mhe_on_model<S>(m.sys, m.noise, Bm, no_feedthrough, about, d_limits, out_delays, budget);
            out.limits.state = set.limits.state; // absolute, as the runtime reads and sets them
            out.operating_point = point;
            return (out.success && !point_finite(point)) ? refused<Result>(DesignStatus::invalid_parameter) : mhe_started(out, opts...);
        } else {
            static_cast<void>(point);
            return mhe_started(mhe_on_model<S>(m.sys, m.noise, Bm, no_feedthrough, set, d_limits, out_delays, budget), opts...);
        }
    }
}

/**
 * @brief design::mhe once the noise in its slot is read: a KalmanNoise sized to the plant, in its
 *        scalar, designed by mhe_with; anything else, bare braces included, refused as
 *        design::kalman refuses it (noise_spec_fits).
 */
template<Domain D, size_t NH, PlantModel P, typename Noise, typename... Opts>
[[nodiscard]] constexpr auto mhe_spec_of(const P& plant, plant_scalar_t<P> Ts, const Noise& noise, const Opts&... opts) {
    using Sys = plant_t<P>;
    using T = Sys::scalar;
    if constexpr (!noise_spec_fits<Sys, Noise>() || !check_point<P, Opts...>()) {
        static_cast<void>(plant);
        static_cast<void>(Ts);
        static_cast<void>(noise);
        (static_cast<void>(opts), ...);
        return MHEResult<MheShape{.nx = Sys::states, .nu = Sys::inputs, .ny = Sys::outputs, .nh = NH}, T>{}; // the message says why: nothing further
    } else {
        auto out = mhe_with<D, NH>(plant_of(plant), Ts, damp::as<T>(noise), point_of(plant, opts...), opts...);
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            out = refused<decltype(out)>(model); // a linearization that failed: refused as any failed design
        }
        return out;
    }
}

} // namespace detail

} // namespace design

} // namespace damp
