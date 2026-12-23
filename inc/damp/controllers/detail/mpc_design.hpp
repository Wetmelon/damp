// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/mpc.hpp"

/**
 * @file mpc_design.hpp
 * @brief The design behind design::mpc: the cost and the constraints as it reads them, the
 *        condensed QP with its terminal ingredient and the certificate of its unconstrained loop,
 *        then the filter and the target the options ask for
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/integer_values.hpp"
#include "damp/controllers/mpc_shape.hpp"
#include "damp/controllers/mpc_types.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/bryson_weights.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/invariant_set.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/delay_split.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace design {
namespace detail {

/** @brief An MPCCost as the design reads it, sized to the plant and in its scalar (stage_cost_of). */
template<size_t NU, size_t NY, typename T>
struct MPCStageCost {
    Matrix<NY, NY, T> Qy = Matrix<NY, NY, T>::identity();  ///< Output tracking weight
    Matrix<NU, NU, T> Rdu = Matrix<NU, NU, T>::identity(); ///< Move weight on Δu
    Matrix<NU, NU, T> Ru{};                                ///< Input-deviation weight on u − u_t
    T                 slack_weight{static_cast<T>(1.0e5)}; ///< Soft-constraint slack penalty ρ_ε
};

/** @brief Whether @p C is an MPCCost whose weights fit a plant of @p NU inputs and @p NY outputs: each NY × NY or NU × NU, a scalar for one, or left out. */
template<typename C, size_t NU, size_t NY>
inline constexpr bool mpc_cost_fits = false;

/** @brief An MPCCost: its weights' types, checked. */
template<typename TQy, typename TRdu, typename TRu, size_t NU, size_t NY>
inline constexpr bool mpc_cost_fits<MPCCost<TQy, TRdu, TRu>, NU, NY> = (is_unset<TQy> || SquareWeight<TQy, NY>) && (is_unset<TRdu> || SquareWeight<TRdu, NU>)
                                                                    && (is_unset<TRu> || SquareWeight<TRu, NU>);

/** @brief An MPCCost's weights sized to the plant, in its scalar @p T: Qy and RΔu the identity and Ru zero where left out. */
template<size_t NU, size_t NY, typename T, typename TQy, typename TRdu, typename TRu>
[[nodiscard]] constexpr MPCStageCost<NU, NY, T> stage_cost_of(const MPCCost<TQy, TRdu, TRu>& cost) {
    return MPCStageCost<NU, NY, T>{
        .Qy = square_matrix<NY, T>(cost.Qy, Matrix<NY, NY, T>::identity()),
        .Rdu = square_matrix<NU, T>(cost.Rdu, Matrix<NU, NU, T>::identity()),
        .Ru = square_matrix<NU, T>(cost.Ru, Matrix<NU, NU, T>{}),
    };
}

/** @brief Whether @p C is an MPCBrysonWeights. */
template<typename C>
inline constexpr bool is_mpc_bryson = false;

/** @brief An MPCBrysonWeights is. */
template<size_t NY, size_t NU, typename T>
inline constexpr bool is_mpc_bryson<MPCBrysonWeights<NY, NU, T>> = true;

/** @brief The cost an MPCBrysonWeights stands for, in the plant's scalar `T`, and whether every tolerance is valid. */
template<size_t NU, size_t NY, typename T>
struct MPCToleranceCost {
    MPCStageCost<NU, NY, T> cost{};       ///< The stage cost: an invalid tolerance's weight is 0
    bool                    valid{false}; ///< Every tolerance is finite and positive, or +∞
};

/**
 * @brief The stage cost of the MPCCost{.Qy, .Rdu, .Ru} that the tolerances @p spec stand for: the
 *        weights in the spec's scalar (tolerance_weights), converted as an MPCCost's are. A list
 *        left out weighs nothing.
 */
template<typename T, size_t NY, size_t NU, typename U>
[[nodiscard]] constexpr MPCToleranceCost<NU, NY, T> mpc_tolerance_cost(const MPCBrysonWeights<NY, NU, U>& spec) {
    Matrix<NY, NY, U> Qy{};
    Matrix<NU, NU, U> Rdu{};
    Matrix<NU, NU, U> Ru{};
    bool              valid = tolerance_weights(spec.y_max, Qy);
    if (!end_left_out(spec.du_max[0], kNoTolerance<U>)) {
        valid = tolerance_weights(spec.du_max, Rdu) && valid;
    }
    if (!end_left_out(spec.u_max[0], kNoTolerance<U>)) {
        valid = tolerance_weights(spec.u_max, Ru) && valid;
    }
    return {.cost = stage_cost_of<NU, NY, T>(MPCCost{.Qy = Qy, .Rdu = Rdu, .Ru = Ru}), .valid = valid};
}

/** @brief The terminal ingredient a design::mpc call gives: the DARE cost (none given, or DareCost), InvariantSet or TerminalCost, an InvariantSet's target margin and a TerminalCost's weight. */
template<size_t NY, typename T>
struct MPCTerminalChoice {
    MPCTerminal       kind{MPCTerminal::dare_cost};     ///< The terminal option given (none: the DARE cost)
    T                 target_margin{static_cast<T>(0)}; ///< InvariantSet::target_margin (an InvariantSet's)
    Matrix<NY, NY, T> Qy{};                             ///< The last step's output weight (a TerminalCost's; zero otherwise)
};

/** @brief The rows the terminal ingredient among @p Opts keeps in the QP: an InvariantSet's room, none for the DARE cost or a TerminalCost. */
template<typename... Opts>
inline constexpr size_t terminal_rows = [] {
    if constexpr (option_count<kind::Terminal, Opts...> == 0) {
        return size_t{0};
    } else {
        return option_t<kind::Terminal, void, Opts...>::rows;
    }
}();

/** @brief The inputs an IntegerInputs among @p opts lists, none without one. */
template<typename... Opts>
[[nodiscard]] constexpr auto integer_inputs_of(const Opts&... opts) {
    damp::array<size_t, listed_by<kind::IntegerInputs, Opts...>> out{};
    if constexpr (option_count<kind::IntegerInputs, Opts...> > 0) {
        copy_listed(out, the<kind::IntegerInputs>(opts...).inputs);
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/** @brief A HoldSteps among @p Opts gives a hold for each of the NC moves: true without one. */
template<size_t NC, typename... Opts>
inline constexpr bool hold_steps_per_move = option_count<kind::HoldSteps, Opts...> == 0 || listed_by<kind::HoldSteps, Opts...> == NC;

/** @brief A DisturbancePreview among @p Opts has a MeasuredDisturbance beside it, whose d it covers: true without one. */
template<typename... Opts>
inline constexpr bool disturbance_preview_measured = option_count<kind::DisturbancePreview, Opts...> == 0 || option_count<kind::MeasuredDisturbance, Opts...> > 0;

/** @brief The periods a HoldSteps among @p opts holds each of the NC moves, none without one (or with one of another count, which check_mpc_options refuses). */
template<size_t NC, typename... Opts>
[[nodiscard]] constexpr auto hold_steps_of(const Opts&... opts) {
    constexpr bool                       kGiven = option_count<kind::HoldSteps, Opts...> > 0 && hold_steps_per_move<NC, Opts...>;
    damp::array<size_t, kGiven ? NC : 0> out{};
    if constexpr (kGiven) {
        copy_listed(out, the<kind::HoldSteps>(opts...).steps);
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/** @brief Whether the holds @p steps, one for each planned move, are each at least one period and @p NP together: true for none. */
template<size_t NP, size_t NH>
[[nodiscard]] constexpr bool holds_cover_horizon(const damp::array<size_t, NH>& steps) {
    size_t left = NP;
    for (size_t i = 0; i < NH; ++i) {
        if (steps[i] == 0 || steps[i] > left) {
            return false;
        }
        left -= steps[i];
    }
    return NH == 0 || left == 0;
}

/** @brief A matrix a CoupledLimits gives as a value of type @p V fits NCL rows of NS signals: left out, a Matrix of that size, or a floating-point number for one of each. */
template<typename V, size_t NCL, size_t NS>
inline constexpr bool coupled_matrix_fits = is_unset<V> || MatrixLikeOf<V, NCL, NS> || (NCL == 1 && NS == 1 && damp::is_floating_point_v<V>);

/**
 * @brief A CoupledLimits among @p Opts has a row in each matrix it gives for each entry of its ends, and a
 *        column for each of the plant's NU inputs or NY outputs: true without one
 */
template<size_t NU, size_t NY, typename... Opts>
inline constexpr bool coupled_limits_sized = [] {
    if constexpr (option_count<kind::CoupledLimits, Opts...> == 0) {
        return true;
    } else {
        using Given = option_t<kind::CoupledLimits, void, Opts...>;
        return coupled_matrix_fits<decltype(Given::Eu), Given::listed, NU> && coupled_matrix_fits<decltype(Given::Edu), Given::listed, NU>
            && coupled_matrix_fits<decltype(Given::Ey), Given::listed, NY>;
    }
}();

/**
 * @brief The points of the horizon the limits of a CoupledLimits among @p Opts hold at (MpcShape::nclp;
 *        0 without one): the NP + 1 samples from now to the horizon's end where it reads an output, each
 *        of the NC planned moves where it reads the inputs or the moves alone, and each of the NP periods
 *        where it reads both, since the period after a move has the input without the move
 */
template<size_t NP, size_t NC, typename... Opts>
inline constexpr size_t coupled_points = [] {
    if constexpr (option_count<kind::CoupledLimits, Opts...> == 0) {
        return size_t{0};
    } else {
        using Given = option_t<kind::CoupledLimits, void, Opts...>;
        const bool both = !is_unset<decltype(Given::Eu)> && !is_unset<decltype(Given::Edu)>;
        return !is_unset<decltype(Given::Ey)> ? NP + 1 : (both ? NP : NC);
    }
}();

/** @brief A CoupledLimits among @p Opts reads some signal, one of its three matrices given: true without one. */
template<typename... Opts>
inline constexpr bool coupled_limits_read = [] {
    if constexpr (option_count<kind::CoupledLimits, Opts...> == 0) {
        return true;
    } else {
        using Given = option_t<kind::CoupledLimits, void, Opts...>;
        return !is_unset<decltype(Given::Eu)> || !is_unset<decltype(Given::Edu)> || !is_unset<decltype(Given::Ey)>;
    }
}();

/** @brief A CoupledLimits' matrix @p value as NCL × NS in T: zero where left out, or of another size (which check_mpc_options refuses). */
template<size_t NCL, size_t NS, typename T, typename V>
[[nodiscard]] constexpr Matrix<NCL, NS, T> coupled_matrix(const V& value) {
    if constexpr (MatrixLikeOf<V, NCL, NS>) {
        return damp::as<T>(value);
    } else if constexpr (NCL == 1 && NS == 1 && damp::is_floating_point_v<V>) {
        return Matrix<NCL, NS, T>{static_cast<T>(value)};
    } else {
        static_cast<void>(value);
        return Matrix<NCL, NS, T>{};
    }
}

/** @brief Whether row @p g of @p E reads any signal, an entry that is not 0. */
template<size_t NCL, size_t NS, typename T>
[[nodiscard]] constexpr bool row_reads(const Matrix<NCL, NS, T>& E, size_t g) {
    bool any = false;
    for (size_t c = 0; c < NS; ++c) {
        any = any || E(g, c) != T{0};
    }
    return any;
}

/**
 * @brief What the CoupledLimits among @p opts reads, on the plant's inputs and outputs in its scalar, no
 *        rows without one. A softness left out is 1 on a row that reads an output and 0, hard, on one
 *        of inputs and moves alone.
 */
template<size_t NP, size_t NC, size_t NU, size_t NY, typename T, typename... Opts>
[[nodiscard]] constexpr auto coupling_of(const Opts&... opts) {
    constexpr size_t                                             NCL = listed_by<kind::CoupledLimits, Opts...>;
    MPCCoupling<NCL, coupled_points<NP, NC, Opts...>, NU, NY, T> out{};
    if constexpr (NCL > 0) {
        const auto given = the<kind::CoupledLimits>(opts...);
        out.Eu = coupled_matrix<NCL, NU, T>(given.Eu);
        out.Edu = coupled_matrix<NCL, NU, T>(given.Edu);
        out.Ey = coupled_matrix<NCL, NY, T>(given.Ey);
        using U = damp::remove_cvref_t<decltype(given.softness.lower(0))>;
        constexpr U left_out = -damp::numeric_limits<U>::max();
        if (end_left_out(given.softness.lower(0), left_out) && end_left_out(given.softness.upper(0), left_out)) {
            for (size_t g = 0; g < NCL; ++g) {
                out.softness.lower(g) = row_reads(out.Ey, g) ? T{1} : T{0};
                out.softness.upper(g) = out.softness.lower(g);
            }
        } else {
            out.softness = damp::as<T>(given.softness);
        }
    } else {
        (static_cast<void>(opts), ...);
    }
    return out;
}

/**
 * @brief The status of what a CoupledLimits reads: invalid_parameter for an entry that is not finite or a
 *        row of zeros, bad_weights for a softness that is not finite and ≥ 0, else ok
 */
template<size_t NCL, size_t NCLP, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr DesignStatus coupling_status(const MPCCoupling<NCL, NCLP, NU, NY, T>& c) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(c.Eu, finite) || !mat::all_of(c.Edu, finite) || !mat::all_of(c.Ey, finite)) {
        return DesignStatus::invalid_parameter;
    }
    for (size_t g = 0; g < NCL; ++g) {
        if (!row_reads(c.Eu, g) && !row_reads(c.Edu, g) && !row_reads(c.Ey, g)) {
            return DesignStatus::invalid_parameter;
        }
    }
    return c.softness.valid() ? DesignStatus::ok : DesignStatus::bad_weights;
}

/**
 * @brief The limits among @p opts that the QP reads, as the design's set on the plant's NU inputs
 *        in its scalar `T`: the ActuatorLimits (none: unbounded; on an IntegerInputs' input the
 *        integers inside it), the ActuatorRateLimits (none: no move
 *        rows), the OutputLimits (none: no bounded output), the StateLimits (none: no bounded
 *        state), and the ends of the CoupledLimits (none: no coupled limit; coupling_of has the rest).
 */
template<size_t NU, typename T, typename... Opts>
[[nodiscard]] constexpr auto constraint_set(const Opts&... opts) {
    constexpr size_t                            NXC = listed_by<kind::StateLimits, Opts...>;
    constexpr size_t                            NYC = listed_by<kind::OutputLimits, Opts...>;
    constexpr size_t                            NDU = rate_limited_inputs<NU, Opts...>;
    constexpr size_t                            NCL = listed_by<kind::CoupledLimits, Opts...>;
    MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL> out{};
    out.limits.actuator = integers_inside(actuator_limits_of<NU, T>(opts...), integer_inputs_of(opts...));
    if constexpr (NDU > 0) {
        out.limits.actuator_rate = actuator_rate_limits_of<NU, T>(opts...);
    }
    if constexpr (NYC > 0) {
        const auto limits = the<kind::OutputLimits>(opts...);
        copy_listed(out.y_outputs, limits.outputs);
        out.limits.output = box_of<T>(limits.lower, limits.upper);
        out.y_softness = damp::as<T>(limits.softness);
    }
    if constexpr (NXC > 0) {
        const auto limits = the<kind::StateLimits>(opts...);
        copy_listed(out.x_states, limits.states);
        out.limits.state = box_of<T>(limits.lower, limits.upper);
        out.x_softness = damp::as<T>(limits.softness);
    }
    if constexpr (NCL > 0) {
        const auto limits = the<kind::CoupledLimits>(opts...);
        out.limits.coupled = limit_box<damp::remove_cvref_t<decltype(limits)>::listed, T>(limits.lower, limits.upper);
    }
    return out;
}

/** @brief Whether @p O is a TerminalCost. */
template<typename O>
inline constexpr bool is_terminal_cost = false;

/** @brief A TerminalCost, its weight of any type. */
template<typename TQ>
inline constexpr bool is_terminal_cost<TerminalCost<TQ>> = true;

/** @brief Whether a terminal option fits a plant with @p NY outputs: a TerminalCost's weight left out, a floating-point scalar on one output or an NY × NY Matrix; the others always. */
template<size_t NY, typename Terminal>
inline constexpr bool terminal_cost_fits = true;

/** @brief A TerminalCost: its weight left out, or NY × NY. */
template<size_t NY, typename TQ>
inline constexpr bool terminal_cost_fits<NY, TerminalCost<TQ>> = is_unset<TQ> || SquareWeight<TQ, NY>;

/**
 * @brief The terminal ingredient among @p opts in the scalar `T`: the DARE cost (DareCost, or
 *        none given), an InvariantSet and its margin, or a TerminalCost and its weight on the
 *        NY outputs (@p Qy, the stage's, when it names none).
 */
template<size_t NY, typename T, typename... Opts>
[[nodiscard]] constexpr MPCTerminalChoice<NY, T> terminal_choice(const Matrix<NY, NY, T>& Qy, const Opts&... opts) {
    using Terminal = option_t<kind::Terminal, DareCost, Opts...>;
    if constexpr (is_terminal_cost<Terminal> && terminal_cost_fits<NY, Terminal>) {
        return {.kind = MPCTerminal::weight, .Qy = square_matrix<NY, T>(the<kind::Terminal>(opts...).Qy, Qy)};
    } else if constexpr (is_terminal_cost<Terminal>) {
        (static_cast<void>(opts), ...);
        return {.kind = MPCTerminal::weight, .Qy = Qy}; // the size check_mpc_options refuses: no second error here
    } else if constexpr (Terminal::rows > 0) {
        static_cast<void>(Qy);
        return {.kind = MPCTerminal::invariant_set, .target_margin = static_cast<T>(the<kind::Terminal>(opts...).target_margin)};
    } else {
        static_cast<void>(Qy);
        (static_cast<void>(opts), ...);
        return {};
    }
}

/** @brief The stage cost @p cost at the price of the soft limits that a SlackWeight among @p opts gives. */
template<size_t NU, size_t NY, typename T, typename... Opts>
[[nodiscard]] constexpr MPCStageCost<NU, NY, T> with_slack_weight(MPCStageCost<NU, NY, T> cost, const Opts&... opts) {
    if constexpr (option_count<kind::SlackWeight, Opts...> > 0) {
        cost.slack_weight = static_cast<T>(the<kind::SlackWeight>(opts...).weight);
    } else {
        (static_cast<void>(opts), ...);
    }
    return cost;
}

/** @brief The QP budget among `opts`: QPIterations::budget, or none for the design's default. */
template<typename... Opts>
[[nodiscard]] constexpr damp::optional<size_t> qp_budget_of(const Opts&... opts) {
    if constexpr (option_count<kind::QPIterations, Opts...> > 0) {
        return the<kind::QPIterations>(opts...).budget;
    } else {
        (static_cast<void>(opts), ...);
        return damp::nullopt;
    }
}

/** @brief A weight matrix design::mpc accepts: finite, symmetric and positive semidefinite (as design::state_feedback's). */
template<size_t N, typename T>
[[nodiscard]] constexpr bool mpc_weight_valid(const Matrix<N, N, T>& W) {
    return mat::is_symmetric_or_hermitian(W) && is_psd(W);
}

/** @brief A weight on a physical signal as the QP reads it on the scaled one, s′ = s/@p scale: S·W·S, so s′ᵀ·(S·W·S)·s′ = sᵀ·W·s. */
template<size_t N, typename T>
constexpr Matrix<N, N, T> on_scaled_signal(const Matrix<N, N, T>& W, const ColVec<N, T>& scale) {
    Matrix<N, N, T> out{};
    for (size_t r = 0; r < N; ++r) {
        for (size_t c = 0; c < N; ++c) {
            out(r, c) = W(r, c) * (scale(r) * scale(c)); // symmetric as W is
        }
    }
    return out;
}

/** @brief The weights and softness design::mpc accepts: PSD weights (a TerminalCost's @p Qy_last too), a finite positive slack weight, every softness finite and ≥ 0. */
template<size_t NU, size_t NY, typename T, size_t NYC, size_t NXC, size_t NDU, size_t NCL>
[[nodiscard]] constexpr bool mpc_weights_valid(const MPCStageCost<NU, NY, T>& w, const Matrix<NY, NY, T>& Qy_last, const MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL>& c) {
    return mpc_weight_valid(w.Qy) && mpc_weight_valid(Qy_last) && mpc_weight_valid(w.Rdu) && mpc_weight_valid(w.Ru)
        && damp::isfinite(w.slack_weight) && w.slack_weight > T{0} && c.y_softness.valid() && c.x_softness.valid();
}

/**
 * @brief Whether the QP weighs output @p r (a nonzero row of Qy or of a TerminalCost's
 *        @p Qy_last) or bounds it (OutputLimits lists it). A NaN or ±Inf entry is nonzero, tested
 *        by its bits.
 */
template<size_t NU, size_t NY, typename T, size_t NYC, size_t NXC, size_t NDU, size_t NCL>
[[nodiscard]] constexpr bool mpc_output_used(const MPCStageCost<NU, NY, T>& w, const Matrix<NY, NY, T>& Qy_last, const MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL>& c, size_t r) {
    const auto nonzero = [](T v) { return !damp::isfinite(v) || v != T{0}; };
    bool       used = false;
    for (size_t j = 0; j < NY; ++j) {
        used = used || nonzero(w.Qy(r, j)) || nonzero(Qy_last(r, j));
    }
    for (size_t k = 0; k < NYC; ++k) {
        used = used || c.y_outputs[k] == r;
    }
    return used;
}

/**
 * @brief The status of a design's StateLimits and OutputLimits: bad_index_lists for a state past the
 *        model's or an output past the plant's, or one listed twice, invalid_parameter for a box that
 *        is not one, else ok.
 */
template<size_t NX, size_t NY, size_t NU, size_t NYC, typename T, size_t NXC, size_t NDU, size_t NCL>
[[nodiscard]] constexpr DesignStatus mpc_signal_bounds_status(const MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL>& c) {
    if (!indices_valid<NX>(c.x_states) || !indices_valid<NY>(c.y_outputs)) {
        return DesignStatus::bad_index_lists;
    }
    return (c.limits.state.valid() && c.limits.output.valid()) ? DesignStatus::ok : DesignStatus::invalid_parameter;
}

template<size_t NP, size_t NC, size_t NXA, size_t NX, size_t NU, size_t NY, typename T>
struct MpcPred {
    static constexpr size_t NYS = NP * NY;
    static constexpr size_t NMOVES = NC * NU;
    Matrix<NYS, NXA, T>     Phi{};
    Matrix<NYS, NMOVES, T>  Gamma{};
    Matrix<NX, NXA, T>      Phi_x{};
    Matrix<NX, NMOVES, T>   Gamma_x{};
};

/** @brief The predictions over the horizon of the model (@p Aa, @p Ba, @p Ca), move j made at the period @p starts[j]. */
template<size_t NP, size_t NC, size_t NXA, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr MpcPred<NP, NC, NXA, NX, NU, NY, T> mpc_predictions(
    const Matrix<NXA, NXA, T>&     Aa,
    const Matrix<NXA, NU, T>&      Ba,
    const Matrix<NY, NXA, T>&      Ca,
    const damp::array<size_t, NC>& starts
) {
    MpcPred<NP, NC, NXA, NX, NU, NY, T> pred{};
    damp::array<Matrix<NY, NU, T>, NP>  CAB{};
    damp::array<Matrix<NX, NU, T>, NP>  EAB{};
    Matrix<NXA, NXA, T>                 Apow = Matrix<NXA, NXA, T>::identity();
    for (size_t m = 0; m < NP; ++m) {
        const auto ABa = Apow * Ba;
        CAB[m] = Ca * ABa;
        EAB[m] = mat::block<NX, NU>(ABa, 0, 0);
        Apow = Apow * Aa;
        mat::block<NY, NXA>(pred.Phi, m * NY, 0) = Ca * Apow;
    }
    pred.Phi_x = mat::block<NX, NXA>(Apow, 0, 0);
    for (size_t k = 1; k <= NP; ++k) {
        for (size_t j = 0; j < NC && starts[j] < k; ++j) {
            mat::block<NY, NU>(pred.Gamma, (k - 1) * NY, j * NU) = CAB[k - 1 - starts[j]];
        }
    }
    for (size_t j = 0; j < NC; ++j) {
        mat::block<NX, NU>(pred.Gamma_x, 0, j * NU) = EAB[NP - 1 - starts[j]];
    }
    return pred;
}

/** @brief Terminal dynamics on z = [e; v], e = x − x_t, v = u′_prev − u′_t, with the move Δu′ as input. */
template<size_t NX, size_t NU, typename T>
struct MpcTerminalModel {
    Matrix<NX + NU, NX + NU, T> A{}; ///< [A B′; 0 I]
    Matrix<NX + NU, NU, T>      B{}; ///< [B′; I]
};

template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr MpcTerminalModel<NX, NU, T> mpc_terminal_model(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& Bs) {
    MpcTerminalModel<NX, NU, T> m{};
    mat::block<NX, NX>(m.A, 0, 0) = A;
    mat::block<NX, NU>(m.A, 0, NX) = Bs;
    mat::block<NU, NU>(m.A, NX, NX) = Matrix<NU, NU, T>::identity();
    mat::block<NX, NU>(m.B, 0, 0) = Bs;
    mat::block<NU, NU>(m.B, NX, 0) = Matrix<NU, NU, T>::identity();
    return m;
}

/**
 * @brief The output part of one stage's cost in the deviation from the target: a quadratic form
 *        eᵀ·Q_x·e + 2·eᵀ·N_xu·u′ + u′ᵀ·R_uu·u′ on the state e and the input u′ applied over it.
 */
template<size_t NX, size_t NU, typename T>
struct MpcStageCost {
    Matrix<NX, NX, T> Q_x{};  ///< On the state
    Matrix<NX, NU, T> N_xu{}; ///< State–input cross term
    Matrix<NU, NU, T> R_uu{}; ///< On the input
};

/**
 * @brief The stage cost on z = [e; v] with the move Δu′ as input, an LQ cost: Q on z, the cross
 *        term N and R on the move
 *
 * The stage cost is ℓ(e, u′) + Δᵀ·R_Δu·Δ + (v + Δ)ᵀ·R_u·(v + Δ), the applied input being
 * u′ = v + Δ, with ℓ the output cost of `stage`: (C′e)ᵀQ_y(C′e) on a discrete plant, the integral
 * over the period on a continuous one. So Q = [Q_x N_xu; N_xuᵀ R_uu + R_u], N = [N_xu; R_uu + R_u],
 * R = R_uu + R_Δu + R_u.
 */
template<size_t NX, size_t NU, typename T>
struct MpcMoveCost {
    Matrix<NX + NU, NX + NU, T> Q{}; ///< On z
    Matrix<NX + NU, NU, T>      N{}; ///< z–move cross term
    Matrix<NU, NU, T>           R{}; ///< On the move
};

/** @brief The stage cost of @p stage, R_Δu and R_u on z with the move as input (MpcMoveCost). */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr MpcMoveCost<NX, NU, T> mpc_move_cost(const MpcStageCost<NX, NU, T>& stage, const Matrix<NU, NU, T>& Rdu, const Matrix<NU, NU, T>& Ru) {
    const Matrix<NU, NU, T> Rv = stage.R_uu + Ru;
    MpcMoveCost<NX, NU, T>  out{.R = Rv + Rdu};
    mat::block<NX, NX>(out.Q, 0, 0) = stage.Q_x;
    mat::block<NX, NU>(out.Q, 0, NX) = stage.N_xu;
    mat::block<NU, NX>(out.Q, NX, 0) = stage.N_xu.transpose();
    mat::block<NU, NU>(out.Q, NX, NX) = Rv;
    mat::block<NX, NU>(out.N, 0, 0) = stage.N_xu;
    mat::block<NU, NU>(out.N, NX, 0) = Rv;
    return out;
}

/**
 * @brief The terminal cost-to-go of the MPC's own stage cost: an LQR on z = [e; v] with input Δu′,
 *        on @p cost (mpc_move_cost)
 *
 * P is the exact infinite-horizon cost-to-go, so V_f = zᵀPz is a control Lyapunov function for the
 * stage cost, and K the terminal move law Δu′ = −K·z. Needs R_Δu + R_u positive definite.
 */
template<size_t NX, size_t NU, typename T>
constexpr DesignStatus mpc_dare_lqr(
    const Matrix<NX, NX, T>&      A,
    const Matrix<NX, NU, T>&      Bs,
    const MpcMoveCost<NX, NU, T>& cost,
    const Matrix<NU, NU, T>&      Rdu,
    const Matrix<NU, NU, T>&      Ru,
    Matrix<NX + NU, NX + NU, T>&  P,
    Matrix<NU, NX + NU, T>&       K
) {
    if (!mat::cholesky(Matrix<NU, NU, T>(Rdu + Ru))) {
        return DesignStatus::bad_weights; // R_Δu + R_u must be positive definite
    }
    const auto m = mpc_terminal_model(A, Bs);
    const auto lqr = discrete_lqr(m.A, m.B, cost.Q, cost.R, cost.N);
    if (lqr.status != DesignStatus::ok) {
        return lqr.status;
    }
    if (!lqr.is_stable()) {
        return DesignStatus::not_stabilizable;
    }
    P = lqr.S;
    K = lqr.K;
    return DesignStatus::ok;
}

template<size_t NG, size_t NX, typename T>
constexpr void mpc_push_box_row(
    Matrix<NG, NX, T>&   G0,
    ColVec<NG, T>&       h0,
    size_t&              n,
    const ColVec<NX, T>& a,
    T                    beta
) {
    if (bound_is_unbounded(beta) || n >= NG) {
        return;
    }
    for (size_t j = 0; j < NX; ++j) {
        G0(n, j) = a(j);
    }
    h0(n) = beta;
    ++n;
}

/**
 * @brief Rows of the target-augmented terminal set on w = [z; q], z = [e; v], q = [y_t; u_t]:
 * y = y_t + C·e, u = u_t + S_u·(v − K·z), Δu = −S_u·K·z (with an ActuatorRateLimits, its rate times
 * @p Ts) inside their boxes, and the target q inside the boxes tightened by @p margin of each half-range (the
 * Gilbert–Tan condition that makes the set finitely determined with the constant target's unit
 * eigenvalue). The output rows are those of the bounded outputs (OutputLimits), in the order it
 * lists them.
 */
template<MpcShape S, size_t NX, typename T, size_t NA, size_t NG>
constexpr void mpc_terminal_rows(
    const Matrix<S.ny, NX, T>&                                   C,
    const Matrix<S.nu, NX + S.nu, T>&                            K,
    const ColVec<S.nu, T>&                                       scale_u,
    const ColVec<S.ny, T>&                                       scale_y,
    const MPCConstraintSet<S.nu, S.nxc, S.nyc, T, S.ndu, S.ncl>& c,
    T                                                            target_margin,
    T                                                            Ts,
    Matrix<NG, NA, T>&                                           G0,
    ColVec<NG, T>&                                               h0
) {
    constexpr size_t NU = S.nu;
    constexpr size_t NY = S.ny;
    constexpr size_t NYC = S.nyc;
    constexpr size_t NDU = S.ndu;
    constexpr size_t NZD = NX + NU;
    static_assert(NA == NZD + NY + NU && NG == (4 * NYC) + (4 * NU) + (2 * NDU), "w = [z; y_t; u_t], and two rows on each side of every box");
    const auto& lim = c.limits;
    h0 = filled_vector<NG>(unbounded_bound<T>());
    size_t     n = 0;
    const T    half = static_cast<T>(0.5) * target_margin;
    const auto push_pair = [&](const ColVec<NA, T>& a, T hi, T lo) {
        mpc_push_box_row(G0, h0, n, a, hi);
        mpc_push_box_row(G0, h0, n, ColVec<NA, T>(a * T{-1}), -lo);
    };
    for (size_t k = 0; k < NYC; ++k) {
        const size_t  i = c.y_outputs[k];
        ColVec<NA, T> a{};
        for (size_t j = 0; j < NX; ++j) {
            a(j) = C(i, j);
        }
        a(NZD + i) = T{1};
        push_pair(a, lim.output.upper(k), lim.output.lower(k));
        ColVec<NA, T> t{};
        t(NZD + i) = T{1};
        const T m = half * scale_y(i);
        push_pair(t, lim.output.upper(k) - m, lim.output.lower(k) + m);
    }
    for (size_t i = 0; i < NU; ++i) {
        ColVec<NA, T> a{};
        ColVec<NA, T> da{};
        for (size_t j = 0; j < NZD; ++j) {
            a(j) = -scale_u(i) * K(i, j);
            da(j) = -scale_u(i) * K(i, j);
        }
        a(NX + i) += scale_u(i);
        a(NZD + NY + i) = T{1};
        push_pair(a, lim.actuator.upper(i), lim.actuator.lower(i));
        if constexpr (NDU > 0) {
            push_pair(da, move_bound(lim.actuator_rate.upper(i), Ts), move_bound(lim.actuator_rate.lower(i), Ts));
        }
        ColVec<NA, T> t{};
        t(NZD + NY + i) = T{1};
        const T m = half * scale_u(i);
        push_pair(t, lim.actuator.upper(i) - m, lim.actuator.lower(i) + m);
    }
}

template<MpcShape S, typename T, size_t NZD, size_t NXA, size_t NMOVES>
constexpr void mpc_stack_terminal_rows(MPCArtifacts<S, T>& art, const Matrix<NZD, NXA, T>& Phi_z, const Matrix<NZD, NMOVES, T>& Gamma_z) {
    constexpr size_t NT_max = S.nt_max;
    using R = MpcRows<S>;
    if constexpr (NT_max > 0) {
        mat::block<NT_max, NMOVES>(art.A_con.A, R::terminal, 0) = art.G_terminal * Gamma_z;
        mat::block<NT_max, NXA>(art.B_map, R::terminal - R::y, 0) = -(art.G_terminal * Phi_z);
        for (size_t i = 0; i < NT_max; ++i) {
            art.b_bound.upper(R::terminal + i) = (i < art.n_terminal) ? art.h_terminal(i) : unbounded_bound<T>();
        }
    }
}

/**
 * @brief The continuous plant a design from it integrates its stage cost over: the dynamics, the
 *        outputs, the disturbance channel and the period. Off on a discrete plant.
 */
template<size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
struct MpcContinuousCost {
    Matrix<NXP, NXP, T> A{};       ///< Continuous state matrix
    Matrix<NXP, NU, T>  B{};       ///< Continuous input matrix
    Matrix<NXP, ND, T>  Bd{};      ///< Continuous disturbance channel
    Matrix<NY, NXP, T>  C{};       ///< The outputs the cost is on
    Matrix<NY, NU, T>   D{};       ///< Their feedthrough
    T                   Ts{0};     ///< Period [s]
    bool                on{false}; ///< Whether the design is from the continuous plant

    damp::array<DelaySplit<T>, NU> inputs{}; ///< Each input's delay, d·Ts + τ (none: zero)
};

/**
 * @brief The output cost of one period, ∫ (y′(t) − r′)ᵀ·Q_y·(y′(t) − r′) dt over [0, Ts), as a
 *        quadratic form on s = [x; u′; d; r′] at the period's start (Van Loan)
 *
 * Over the period the input is held, u = S_u·u′; d and r′ are constant, y′ = S_y⁻¹·(C·x + D·u).
 * The reference and the disturbance are carried as constant states of the plant, so one Van Loan
 * integral gives every cross term exactly: the state's motion within the period under the held
 * input, the disturbance, and the reference.
 *
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3)
 */
template<size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NXP + NU + ND + NY, NXP + NU + ND + NY, T>> mpc_period_cost(
    const MpcContinuousCost<NXP, NU, NY, ND, T>& plant,
    const Matrix<NY, NY, T>&                     Qy,
    const ColVec<NU, T>&                         scale_u,
    const ColVec<NY, T>&                         scale_y
) {
    constexpr size_t    NPS = NXP + ND + NY;     // p = [x; d; r′], d and r′ held
    constexpr size_t    NW = NPS + NU;           // w = [p; u], the Van Loan order
    constexpr size_t    NS = NXP + NU + ND + NY; // s = [x; u′; d; r′]
    Matrix<NPS, NPS, T> Ap{};
    mat::block<NXP, NXP>(Ap, 0, 0) = plant.A;
    mat::block<NXP, ND>(Ap, 0, NXP) = plant.Bd;
    Matrix<NPS, NU, T> Bp{};
    mat::block<NXP, NU>(Bp, 0, 0) = plant.B;
    //! The scaled output error e = E·p + Ds·u: E = [S_y⁻¹C, 0, −I], Ds = S_y⁻¹D
    Matrix<NY, NPS, T> E{};
    Matrix<NY, NU, T>  Ds{};
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NXP; ++j) {
            E(i, j) = plant.C(i, j) / scale_y(i);
        }
        E(i, NXP + ND + i) = T{-1};
        for (size_t j = 0; j < NU; ++j) {
            Ds(i, j) = plant.D(i, j) / scale_y(i);
        }
    }
    const Matrix<NPS, NY, T>  EtQ = E.transpose() * Qy;
    const LQRCost<NPS, NU, T> integrand{.Q = EtQ * E, .R = Ds.transpose() * (Qy * Ds), .N = EtQ * Ds};
    Matrix<NW, NW, T>         Wp{};
    const auto                c_opt = cost_per_step(Ap, Bp, integrand.Q, integrand.R, plant.Ts, integrand.N);
    if (!c_opt) {
        return damp::nullopt;
    }
    const auto& c = *c_opt;
    mat::block<NPS, NPS>(Wp, 0, 0) = c.Q;
    mat::block<NPS, NU>(Wp, 0, NPS) = c.N;
    mat::block<NU, NPS>(Wp, NPS, 0) = c.N.transpose();
    mat::block<NU, NU>(Wp, NPS, NPS) = c.R;
    //! w = P·s: the QP's order [x; u′; d; r′], the input scaled, u = S_u·u′
    Matrix<NW, NS, T> P{};
    for (size_t j = 0; j < NXP; ++j) {
        P(j, j) = T{1};
    }
    for (size_t j = 0; j < ND; ++j) {
        P(NXP + j, NXP + NU + j) = T{1};
    }
    for (size_t j = 0; j < NY; ++j) {
        P(NXP + ND + j, NXP + NU + ND + j) = T{1};
    }
    for (size_t j = 0; j < NU; ++j) {
        P(NPS + j, NXP + j) = scale_u(j);
    }
    return mat::detail::symmetric_product(Matrix<NS, NW, T>(P.transpose()), Matrix<NW, NS, T>(Wp * P));
}

/** @brief The stretches of a period over which every input of a late-arriving plant holds one value: edge[0 … cuts], 0, each switch once in time order, then Ts. */
template<size_t NU, typename T>
struct MpcStretches {
    damp::array<T, NU + 2> edge{};  ///< The stretches' ends, the first cuts + 1 used
    size_t                 cuts{1}; ///< The stretches
};

/** @brief The stretches of @p plant's period: cut at each input's switch τ_j inside it. */
template<size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr MpcStretches<NU, T> mpc_input_switches(const MpcContinuousCost<NXP, NU, NY, ND, T>& plant) {
    MpcStretches<NU, T> s{};
    for (size_t j = 0; j < NU; ++j) {
        const T tau = plant.inputs[j].fraction;
        bool    seen = !(tau > T{0});
        for (size_t c = 1; c < s.cuts; ++c) {
            seen = seen || (s.edge[c] == tau);
        }
        if (!seen) {
            size_t c = s.cuts++;
            for (; c > 1 && s.edge[c - 1] > tau; --c) {
                s.edge[c] = s.edge[c - 1];
            }
            s.edge[c] = tau;
        }
    }
    s.edge[s.cuts] = plant.Ts;
    return s;
}

/** @brief The motion and the output cost of w = [p; v] while the input v is held, p = [x; d; r′] with d and r′ constant. */
template<size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
struct MpcHeldInputCost {
    static constexpr size_t NW = NXP + ND + NY + NU;

    Matrix<NW, NW, T> flow{};   ///< d/dt [p; v] = [Ap·p + Bp·v; 0]
    Matrix<NW, NW, T> weight{}; ///< eᵀ·Qy·e on [p; v], e = S_y⁻¹·(C·x + D·v) − r′
};

/** @brief The held-input motion and cost of @p plant, for Van Loan over each stretch of mpc_delayed_period_cost. */
template<size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr MpcHeldInputCost<NXP, NU, NY, ND, T> mpc_held_input_cost(
    const MpcContinuousCost<NXP, NU, NY, ND, T>& plant,
    const Matrix<NY, NY, T>&                     Qy,
    const ColVec<NY, T>&                         scale_y
) {
    constexpr size_t    NPS = NXP + ND + NY; // p = [x; d; r′], d and r′ held
    Matrix<NPS, NPS, T> Ap{};
    mat::block<NXP, NXP>(Ap, 0, 0) = plant.A;
    mat::block<NXP, ND>(Ap, 0, NXP) = plant.Bd;
    Matrix<NPS, NU, T> Bp{};
    mat::block<NXP, NU>(Bp, 0, 0) = plant.B;
    Matrix<NY, NPS, T> E{};
    Matrix<NY, NU, T>  Ds{};
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NXP; ++j) {
            E(i, j) = plant.C(i, j) / scale_y(i);
        }
        E(i, NXP + ND + i) = T{-1};
        for (size_t j = 0; j < NU; ++j) {
            Ds(i, j) = plant.D(i, j) / scale_y(i);
        }
    }
    const Matrix<NPS, NY, T>             EtQ = E.transpose() * Qy;
    const Matrix<NPS, NU, T>             Np = EtQ * Ds;
    MpcHeldInputCost<NXP, NU, NY, ND, T> out{};
    mat::block<NPS, NPS>(out.flow, 0, 0) = Ap;
    mat::block<NPS, NU>(out.flow, 0, NPS) = Bp;
    mat::block<NPS, NPS>(out.weight, 0, 0) = EtQ * E;
    mat::block<NPS, NU>(out.weight, 0, NPS) = Np;
    mat::block<NU, NPS>(out.weight, NPS, 0) = Np.transpose();
    mat::block<NU, NU>(out.weight, NPS, NPS) = Ds.transpose() * (Qy * Ds);
    return out;
}

/**
 * @brief mpc_period_cost on a plant whose input arrives late: the output cost of one period as a
 *        quadratic form on s = [z; u′; d; r′], z = [x; v(k−1); …; v(k−N)] the delayed model's state
 *
 * Within the period input j holds v_j(k − d_j − 1) until its switch at τ_j, then v_j(k − d_j), the
 * command u′ itself when d_j = 0 (discretize with an InputDelay). The switches cut the period
 * into stretches over which every input holds one value. Over each, Van Loan gives the exact
 * cost of [x; d; r′] from the stretch's start under the held value, and the exponential carries
 * the start to the next stretch. The start and the held values are linear maps of s, so the
 * stretches sum to a quadratic form on it, as delayed_cost does for the LQ designs.
 */
template<size_t NX, size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX + NU + ND + NY, NX + NU + ND + NY, T>> mpc_delayed_period_cost(
    const MpcContinuousCost<NXP, NU, NY, ND, T>& plant,
    const Matrix<NY, NY, T>&                     Qy,
    const ColVec<NU, T>&                         scale_u,
    const ColVec<NY, T>&                         scale_y
) {
    constexpr size_t NPS = NXP + ND + NY;    // p = [x; d; r′], d and r′ held
    constexpr size_t NW = NPS + NU;          // w = [p; v], v the input the plant holds
    constexpr size_t NS = NX + NU + ND + NY; // s = [z; u′; d; r′]
    const auto       held = mpc_held_input_cost(plant, Qy, scale_y);
    const auto&      flow = held.flow;
    const auto&      weight = held.weight;

    const auto   stretches = mpc_input_switches(plant);
    const auto&  edge = stretches.edge;
    const size_t cuts = stretches.cuts;

    //! p at the period's start as a map of s: the plant's states of z, d and r′
    Matrix<NPS, NS, T> start{};
    for (size_t i = 0; i < NXP; ++i) {
        start(i, i) = T{1};
    }
    for (size_t j = 0; j < ND + NY; ++j) {
        start(NXP + j, NX + NU + j) = T{1};
    }
    Matrix<NS, NS, T> total{};
    for (size_t c = 0; c < cuts; ++c) {
        const T a = edge[c];
        const T h = edge[c + 1] - a;
        if (!(h > T{0})) {
            continue;
        }
        Matrix<NW, NS, T> M{}; // [p; v] at the stretch's start
        mat::block<NPS, NS>(M, 0, 0) = start;
        for (size_t j = 0; j < NU; ++j) {
            const bool   before = plant.inputs[j].fraction > T{0} && a < plant.inputs[j].fraction;
            const size_t age = plant.inputs[j].whole + (before ? 1 : 0);
            if (age == 0) {
                M(NPS + j, NX + j) = scale_u(j); // the command itself, u = S_u·u′
            } else {
                M(NPS + j, NXP + ((age - 1) * NU) + j) = T{1}; // a delay state, in physical units
            }
        }
        const auto over = van_loan(flow, weight, h); // the stretch's motion and its cost
        if (!over) {
            return damp::nullopt;
        }
        total = total + mat::detail::symmetric_product(Matrix<NS, NW, T>(M.transpose()), Matrix<NW, NS, T>(over->W * M));
        start = mat::block<NPS, NW>(over->Phi, 0, 0) * M; // p at the next stretch's start
    }
    return total;
}

/** @brief The output cost of one period on the law's model of @p NX states: the plant's own (mpc_period_cost), or the delayed one when the model carries delay states. */
template<size_t NX, size_t NXP, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX + NU + ND + NY, NX + NU + ND + NY, T>> mpc_model_period_cost(
    const MpcContinuousCost<NXP, NU, NY, ND, T>& plant,
    const Matrix<NY, NY, T>&                     Qy,
    const ColVec<NU, T>&                         scale_u,
    const ColVec<NY, T>&                         scale_y
) {
    if constexpr (NX == NXP) {
        return mpc_period_cost(plant, Qy, scale_u, scale_y);
    } else {
        static_assert(NX > NXP && (NX - NXP) % NU == 0, "The law's model is the plant, then the delay states of its inputs.");
        return mpc_delayed_period_cost<NX>(plant, Qy, scale_u, scale_y);
    }
}

/** @brief The output part of the stage cost on the law's state and the scaled input (r′ = 0, d = 0), from a period cost on [x; u′; d; r′]. */
template<size_t NX, size_t NU, size_t NS, typename T>
[[nodiscard]] constexpr MpcStageCost<NX, NU, T> mpc_stage_of(const Matrix<NS, NS, T>& W) {
    return MpcStageCost<NX, NU, T>{
        .Q_x = mat::block<NX, NX>(W, 0, 0),
        .N_xu = mat::block<NX, NU>(W, 0, NX),
        .R_uu = mat::block<NU, NU>(W, NX, NX),
    };
}

/** @brief The periods mpc_output_cost keeps a gradient map of: every one with a DisturbancePreview, none without. */
template<MpcShape S>
inline constexpr size_t preview_periods = (S.nmp > 0) ? S.np : 0;

/**
 * @brief The output cost of the horizon in the condensed QP: on the sampled outputs y′₁ … y′_NP
 *        (a discrete plant), or on the period integrals of a continuous one.
 *
 * Sets ½·the Hessian @p Hm and ½·the state gradient map @p Fx of the output cost, and art.F_r.
 * The continuous cost of period k is s_kᵀ·W·s_k on s_k = [q_k; r′_k], q_k = [x_k; u′_k; d] with
 * u′_k the input held over the period (the input rows of x̃_{k+1}), and move j enters at the period
 * @p starts[j]. The last step, or period, is
 * a TerminalCost's: on its weight; with the DARE cost the terminal cost replaces a discrete
 * plant's last output and a continuous one's last period keeps Qy (the cost-to-go starts at NP).
 * @p W_opt is the period cost on Qy (mpc_model_period_cost) on a continuous plant, which mpc_impl
 * takes once for this and for the DARE's stage cost. With a DisturbancePreview @p by_period takes a
 * continuous plant's state gradient map of each period alone (mpc_preview_maps).
 *
 * @return false if a period's exponential fails (a non-finite weight)
 */
template<MpcShape S, typename T, size_t NXP, size_t NX, size_t ND, size_t NXA, size_t NMOVES>
[[nodiscard]] constexpr bool mpc_output_cost(
    MPCArtifacts<S, T>&                                      art,
    const MpcPred<S.np, S.nc, NXA, NX, S.nu, S.ny, T>&       pred,
    const Matrix<NXA, NXA, T>&                               Aa,
    const Matrix<NXA, S.nu, T>&                              Ba,
    const damp::array<size_t, S.nc>&                         starts,
    const MPCStageCost<S.nu, S.ny, T>&                       weights,
    const MpcContinuousCost<NXP, S.nu, S.ny, ND, T>&         plant,
    const MPCTerminalChoice<S.ny, T>&                        terminal,
    const damp::optional<Matrix<NXA + S.ny, NXA + S.ny, T>>& W_opt,
    Matrix<NMOVES, NMOVES, T>&                               Hm,
    Matrix<NMOVES, NXA, T>&                                  Fx,
    damp::array<Matrix<NMOVES, NXA, T>, preview_periods<S>>& by_period
) {
    constexpr size_t NP = S.np;
    constexpr size_t NC = S.nc;
    constexpr size_t NU = S.nu;
    constexpr size_t NY = S.ny;
    const bool       dare_on = terminal.kind != MPCTerminal::weight;
    if (!plant.on) {
        const Matrix<NY, NY, T>    Q_last = dare_on ? Matrix<NY, NY, T>{} : terminal.Qy;
        Matrix<NP * NY, NMOVES, T> QG{};
        Matrix<NP * NY, NXA, T>    QPhi{};
        for (size_t kb = 0; kb < NP; ++kb) {
            const Matrix<NY, NY, T>& Qk = (kb == NP - 1) ? Q_last : weights.Qy;
            mat::block<NY, NMOVES>(QG, kb * NY, 0) = Qk * mat::block<NY, NMOVES>(pred.Gamma, kb * NY, 0);
            mat::block<NY, NXA>(QPhi, kb * NY, 0) = Qk * mat::block<NY, NXA>(pred.Phi, kb * NY, 0);
        }
        Hm = pred.Gamma.transpose() * QG;
        Fx = pred.Gamma.transpose() * QPhi;
        art.F_r = T{2} * QG.transpose();
        return true;
    }
    const auto W_last_opt = dare_on ? W_opt : mpc_model_period_cost<NX>(plant, terminal.Qy, art.scale_u, art.scale_y);
    if (!W_opt || !W_last_opt) {
        return false;
    }
    const auto&            W = *W_opt;
    const auto&            W_last = *W_last_opt;
    Matrix<NXA, NXA, T>    Tx = Matrix<NXA, NXA, T>::identity(); // x̃_k = Tx·x̃₀ + TZ·Z
    Matrix<NXA, NMOVES, T> TZ{};
    size_t                 move = 0; // the next one the plan makes
    for (size_t k = 0; k < NP; ++k) {
        const Matrix<NXA, NXA, T> Tx1 = Aa * Tx;
        Matrix<NXA, NMOVES, T>    TZ1 = Aa * TZ;
        if (move < NC && starts[move] == k) {
            mat::block<NXA, NU>(TZ1, 0, move * NU) += Ba;
            ++move;
        }
        //! q_k = Mq·x̃₀ + MZ·Z: the state and disturbance rows of x̃_k, the input rows of x̃_{k+1}
        Matrix<NXA, NXA, T>    Mq = Tx;
        Matrix<NXA, NMOVES, T> MZ = TZ;
        mat::block<NU, NXA>(Mq, NX, 0) = mat::block<NU, NXA>(Tx1, NX, 0);
        mat::block<NU, NMOVES>(MZ, NX, 0) = mat::block<NU, NMOVES>(TZ1, NX, 0);
        const auto&                  Wk = (k == NP - 1) ? W_last : W;
        const Matrix<NMOVES, NXA, T> MZtW = MZ.transpose() * mat::block<NXA, NXA>(Wk, 0, 0);
        Hm = Hm + (MZtW * MZ);
        Fx = Fx + (MZtW * Mq);
        if constexpr (S.nmp > 0) {
            by_period[k] = T{2} * MZtW;
        }
        mat::block<NMOVES, NY>(art.F_r, 0, k * NY) = (MZ.transpose() * mat::block<NXA, NY>(Wk, 0, NXA)) * T{-2};
        Tx = Tx1;
        TZ = TZ1;
    }
    return true;
}

/**
 * @brief The first step k at which each input's move reaches an output, or @p max_steps if it has
 *        not by then
 *
 * Output y's response to input j's move, k steps on, is (C A^k B)(y, j). Roundoff leaves a true zero
 * of it within about n·(k+1)·ε of (|C| |A|^k |B|)(y, j), so a response above 16 times that is a path.
 * The two scale together with the units of x, u and y, and a structural zero is exactly 0 in both,
 * so neither the units nor a dense basis of the same model changes the answer. Each input's column
 * is renormalized every step, so neither overflows on an unstable A.
 */
template<size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr damp::array<size_t, NU> first_reaching_steps(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const Matrix<NY, NX, T>& C, size_t max_steps) {
    damp::array<size_t, NU> first{};
    for (size_t j = 0; j < NU; ++j) {
        ColVec<NX, T> v{}; // A^k B's column j, then scaled
        ColVec<NX, T> w{}; // |A|^k |B|'s, scaled the same
        for (size_t i = 0; i < NX; ++i) {
            v(i) = B(i, j);
            w(i) = damp::abs(B(i, j));
        }
        first[j] = max_steps;
        for (size_t k = 0; k < max_steps && first[j] == max_steps; ++k) {
            const T tol = T{16} * static_cast<T>(NX * (k + 1)) * eps<T>();
            for (size_t y = 0; y < NY; ++y) {
                T response{0};
                T bound{0};
                for (size_t i = 0; i < NX; ++i) {
                    response += C(y, i) * v(i);
                    bound += damp::abs(C(y, i)) * w(i);
                }
                first[j] = (damp::abs(response) > tol * bound) ? k : first[j];
            }
            ColVec<NX, T> v_next{};
            ColVec<NX, T> w_next{};
            T             scale{0};
            for (size_t r = 0; r < NX; ++r) {
                for (size_t c = 0; c < NX; ++c) {
                    v_next(r) += A(r, c) * v(c);
                    w_next(r) += damp::abs(A(r, c)) * w(c);
                }
                scale = damp::max(scale, w_next(r));
            }
            if (!(scale > T{0})) {
                break; // A^k B is exactly 0 from here on
            }
            v = v_next / scale;
            w = w_next / scale;
        }
    }
    return first;
}

/**
 * @brief Whether the first move is used: every input with no Ru weight reaches a predicted output
 *        within NP steps, and some input does
 *
 * Only the first move is applied, so an input whose first move no output sees is never used: a
 * horizon no longer than the input delay, or than the plant's relative degree, leaves it at rest.
 * An Ru weight still steers its input to the input target, as long as some input reaches an output.
 */
template<size_t NP, size_t NXA, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr bool mpc_first_moves_reach_outputs(
    const Matrix<NXA, NXA, T>& A,
    const Matrix<NXA, NU, T>&  B,
    const Matrix<NY, NXA, T>&  C,
    const Matrix<NU, NU, T>&   Ru
) {
    const auto first = first_reaching_steps(A, B, C, NP);
    bool       any = false;
    for (size_t j = 0; j < NU; ++j) {
        const bool reaches = first[j] < NP;
        any = any || reaches;
        if (!reaches && !(Ru(j, j) > T{0})) {
            return false;
        }
    }
    return any;
}

/**
 * @brief The certificate of the loop the law closes while no limit is active: ok when it is Schur
 *        stable on the law's model, else why not
 *
 * With no row of the QP active its minimizer is linear in its data, Z* = −H_z⁻¹·f, so the first
 * move is Δu′₀ = −K·z plus the reference's, the input target's and the disturbance's terms, with
 * K the first NU rows of H_z⁻¹·F_x on z = [x − x_t; u′_prev − u′_t] (mpc_first_move_gain). The
 * law then closes z⁺ = (A_z − B_z·K)·z on its model (mpc_terminal_model, the Δu form), the terms
 * that do not depend on z entering from outside it. Its poles are checked as a given gain's are (given_gain_on):
 * every entry finite and every pole inside the unit circle by more than the roundoff of computing
 * it (on_boundary_band, an LQ design's band), else not_stabilizable. This covers
 * what the terminal cost's argument does not, a TerminalCost or NC < NP; with the DARE cost and
 * NC = NP the law is the terminal LQR and the check confirms it. A filter's poles are its own
 * design's (separation): the loop checked is the law's on its model, the disturbance states
 * outside it.
 *
 * A pole on the unit circle in exact arithmetic is computed to either side of it, so |λ| < 1
 * alone would pass or refuse it by its rounding. The plain cost (@p plain, its stage cost
 * @p cost, what its weights see on any step) has one when a mode on the unit circle is one no
 * weight sees: the law never moves it (an input combination that moves no weighed output at
 * steady state, with Ru = 0). That is tested first, as a DARE tests its weights
 * (riccati_failure): a mode on or past the unit circle the move cannot reach is
 * not_stabilizable, one on it the cost does not see bad_weights, as the terminal cost's DARE
 * refuses the same weights.
 *
 * H_z is factored once, for K (mpc_first_move_gain); one that does not factor is refused
 * (singular).
 */
template<MpcShape S, typename T, size_t NX>
constexpr DesignStatus mpc_unconstrained_loop(
    const MPCArtifacts<S, T>&       art,
    const Matrix<NX, NX, T>&        A,
    const Matrix<NX, S.nu, T>&      Bs,
    const MpcMoveCost<NX, S.nu, T>& cost,
    bool                            plain
) {
    const auto K = mpc_first_move_gain(art);
    if (!K) {
        return DesignStatus::singular;
    }
    const auto m = mpc_terminal_model(A, Bs);
    if (plain && mat::cholesky(cost.R)) { // with R singular the cross term does not fold: the poles alone
        const DesignStatus unseen = riccati_failure<TimeDomain::discrete>(m.A, m.B, cost.Q, cost.R, cost.N, DesignStatus::ok);
        if (unseen != DesignStatus::ok) {
            return unseen;
        }
    }
    return given_gain_on(m.A, m.B, *K, art.Ts).status;
}

/**
 * @brief Why design::mpc refuses its data before any synthesis, or ok: a sample time that is not
 *        finite and positive, a feedthrough on an output the QP weighs or bounds (a coupled limit's
 *        too), weights or softness it does not accept, limits that are not boxes or list a signal twice, a hard coupled
 *        limit on the inputs that no input inside their box meets (coupled_rows_meetable), an integer
 *        input that is not the plant's, or that its limits leave no integer or no step, holds that
 *        are not the horizon's (holds_cover_horizon), or a QP budget of no iteration
 */
template<MpcShape S, size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr DesignStatus mpc_data_status(
    const StateSpace<NX, S.nu, S.ny, T, NW, NV>&                 sys,
    const MPCStageCost<S.nu, S.ny, T>&                           cost,
    const Matrix<S.ny, S.ny, T>&                                 Qy_last,
    const MPCConstraintSet<S.nu, S.nxc, S.nyc, T, S.ndu, S.ncl>& constraints,
    const damp::array<size_t, S.nui>&                            integers,
    const damp::array<size_t, S.nh>&                             holds,
    const MPCCoupling<S.ncl, S.nclp, S.nu, S.ny, T>&             coupling,
    size_t                                                       max_qp_iterations
) {
    constexpr size_t NU = S.nu;
    constexpr size_t NY = S.ny;
    if (!(sys.Ts > T{0}) || !damp::isfinite(sys.Ts)) {
        return DesignStatus::invalid_sample_time;
    }
    if (const DesignStatus reads = coupling_status(coupling); reads != DesignStatus::ok) {
        return reads;
    }
    for (size_t r = 0; r < NY; ++r) {
        const bool used = mpc_output_used(cost, Qy_last, constraints, r) || row_reads(coupling.Ey.transpose(), r);
        for (size_t c = 0; c < NU; ++c) {
            if ((!damp::isfinite(sys.D(r, c)) || sys.D(r, c) != T{0}) && used) {
                return DesignStatus::bad_weights; // the prediction is y = C·x: no feedthrough (a NaN one either) on an output the QP weighs or bounds
            }
        }
    }
    if (!mpc_weights_valid(cost, Qy_last, constraints)) {
        return DesignStatus::bad_weights; // as design::state_feedback: indefinite, asymmetric or non-finite
    }
    if (!indices_valid<NU>(integers)) {
        return DesignStatus::bad_index_lists;
    }
    const auto& lim = constraints.limits;
    if (!lim.actuator.valid() || !lim.actuator_rate.valid() || !integer_steps_fit(lim.actuator_rate, sys.Ts, integers)) {
        return DesignStatus::invalid_parameter; // as set_limits: a NaN, infinite or inverted limit, one with no integer in it, or a rate of less than a step
    }
    if constexpr (S.ncl > 0) {
        if (!lim.coupled.valid() || !coupled_rows_meetable(coupling, lim)) {
            return DesignStatus::invalid_parameter; // as set_limits: a hard row on the inputs that no input inside their box meets
        }
    }
    if (const DesignStatus bounds = mpc_signal_bounds_status<NX, NY>(constraints); bounds != DesignStatus::ok) {
        return bounds;
    }
    if (!holds_cover_horizon<S.np>(holds)) {
        return DesignStatus::invalid_parameter; // a move held for no period, or holds that are not NP together
    }
    if (max_qp_iterations == 0) {
        return DesignStatus::invalid_parameter; // QPIterations{0}: not one active-set step
    }
    return DesignStatus::ok;
}

/**
 * @brief Sets the QP's scales from the limits (scale_from_range): each input's (1 on an integer one,
 *        whose moves the QP plans in whole steps), each listed
 *        output's (1 on an output no OutputLimits lists), each bounded state's, each coupled limit's,
 *        and the slack's from the softest row
 */
template<MpcShape S, typename T>
constexpr void mpc_set_scales(MPCArtifacts<S, T>& art, const MPCConstraintSet<S.nu, S.nxc, S.nyc, T, S.ndu, S.ncl>& constraints, const damp::array<size_t, S.nui>& integers) {
    constexpr size_t NU = S.nu;
    constexpr size_t NY = S.ny;
    constexpr size_t NYC = S.nyc;
    constexpr size_t NXC = S.nxc;
    const auto&      lim = constraints.limits;
    for (size_t j = 0; j < NU; ++j) {
        art.scale_u(j) = detail::scale_from_range(lim.actuator.lower(j), lim.actuator.upper(j));
    }
    for (const size_t j : integers) {
        art.scale_u(j) = T{1};
    }
    for (size_t i = 0; i < NY; ++i) {
        art.scale_y(i) = T{1}; // an output no OutputLimits lists has no range
    }
    for (size_t k = 0; k < NYC; ++k) {
        art.scale_y(constraints.y_outputs[k]) = detail::scale_from_range(lim.output.lower(k), lim.output.upper(k));
    }
    for (size_t i = 0; i < NXC; ++i) {
        art.scale_x(i) = detail::scale_from_range(lim.state.lower(i), lim.state.upper(i));
    }
    ColVec<NYC, T> scale_listed{}; // the listed outputs' scales, in the order of their rows
    for (size_t k = 0; k < NYC; ++k) {
        scale_listed(k) = art.scale_y(constraints.y_outputs[k]);
    }
    T softest = damp::max(softest_row(constraints.y_softness, scale_listed), softest_row(constraints.x_softness, art.scale_x));
    if constexpr (S.ncl > 0) {
        for (size_t g = 0; g < S.ncl; ++g) {
            art.coupling.scale(g) = detail::scale_from_range(lim.coupled.lower(g), lim.coupled.upper(g));
        }
        softest = damp::max(softest, softest_row(art.coupling.softness, art.coupling.scale));
    }
    art.scale_slack = slack_scale(softest);
}

/**
 * @brief Whether some input inside the box on u meets every hard row of the coupled limits @p coupling that
 *        reads the inputs alone, together: false only where the rows are proved to conflict
 *
 * Each row alone against the box is coupled_rows_meetable's, which set_limits shares. Two rows can each
 * meet the box and leave no input for both, and every tick's QP would be infeasible. The test is the QP of
 * the input nearest 0 under the rows and the box, whose active-set method ends Infeasible with a Farkas
 * certificate, and which takes an input without a limit too. It is posed in the QP's scales
 * (mpc_set_scales, from the @p art), each end moved out by the rounding of its row, so rows that meet at a
 * point, and one whose two ends are equal, pass.
 */
template<MpcShape S, MpcShape L, typename T>
    requires(S.ncl > 1)
[[nodiscard]] constexpr bool coupled_rows_compatible(const MPCArtifacts<S, T>& art, const MPCLimits<L, T>& lim) {
    constexpr size_t        NU = S.nu;
    constexpr size_t        ROWS = NU + S.ncl;
    constexpr T             rounding = T{16} * static_cast<T>(ROWS) * eps<T>();
    constexpr T             unbounded = damp::numeric_limits<T>::max() / T{4}; // an end this far bounds nothing, as scaled_bound has it
    const auto&             E = art.coupling;
    Matrix<2 * ROWS, NU, T> A{};
    ColVec<2 * ROWS, T>     b = ColVec<2 * ROWS, T>::constant(unbounded_bound<T>());
    const auto              end = [&](size_t row, T bound, T terms) {
        if (damp::abs(bound) < unbounded) {
            b(row) = bound + (rounding * (terms + damp::abs(bound)));
        }
    };
    ColVec<NU, T> size{}; // of each scaled input inside its box, what a row's rounding is relative to
    for (size_t j = 0; j < NU; ++j) {
        const T hi = scaled_bound(lim.actuator.upper(j), art.scale_u(j));
        const T lo = scaled_bound(lim.actuator.lower(j), art.scale_u(j));
        A(j, j) = T{1};
        A(ROWS + j, j) = T{-1};
        end(j, hi, T{0});
        end(ROWS + j, -lo, T{0});
        const T far = damp::max(damp::abs(hi), damp::abs(lo));
        size(j) = (far < unbounded) ? far : T{0};
    }
    for (size_t g = 0; g < S.ncl; ++g) {
        if (!reads_inputs_alone(E, g)) {
            continue; // met through a move or an output, which the box does not bound
        }
        T terms{0};
        for (size_t j = 0; j < NU; ++j) {
            const T e = E.Eu(g, j) * art.scale_u(j) / E.scale(g);
            A(NU + g, j) = e;
            A(ROWS + NU + g, j) = -e;
            terms += damp::abs(e) * size(j);
        }
        if (E.softness.upper(g) == T{0}) {
            end(NU + g, scaled_bound(lim.coupled.upper(g), E.scale(g)), terms);
        }
        if (E.softness.lower(g) == T{0}) {
            end(ROWS + NU + g, -scaled_bound(lim.coupled.lower(g), E.scale(g)), terms);
        }
    }
    return solve_qp(Matrix<NU, NU, T>::identity(), ColVec<NU, T>{}, A, b).status != QPStatus::Infeasible;
}

/** @brief The law's model on the QP's scaled signals, and the augmented model on x̃ = [x; u′_prev; d] it predicts on. */
template<size_t NX, size_t NU, size_t NY, size_t ND, typename T>
struct MpcScaledModel {
    static constexpr size_t NXA = NX + NU + ND;

    Matrix<NX, NU, T>   Bs{}; ///< B′ = B·S_u, the input in the QP's units
    Matrix<NY, NX, T>   Cs{}; ///< C′ = S_y⁻¹·C, the outputs in the QP's units
    Matrix<NXA, NXA, T> Aa{}; ///< [A B′ B_d; 0 I 0; 0 0 I]
    Matrix<NXA, NU, T>  Ba{}; ///< [B′; I; 0]: a move Δu′ adds to x and to the input held
    Matrix<NY, NXA, T>  Ca{}; ///< [C′ 0 S_y⁻¹·C_d]: the outputs carry the estimated output bias, so the output limits see it
};

/** @brief The model design::mpc predicts on, from the law's model (A, B, C), its disturbance channels, and the QP's scales. */
template<size_t NX, size_t NU, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr MpcScaledModel<NX, NU, NY, ND, T> mpc_scaled_model(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NY, NX, T>& C,
    const Matrix<NX, ND, T>& Bd,
    const Matrix<NY, ND, T>& Cd,
    const ColVec<NU, T>&     scale_u,
    const ColVec<NY, T>&     scale_y
) {
    MpcScaledModel<NX, NU, NY, ND, T> m{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NU; ++j) {
            m.Bs(i, j) = B(i, j) * scale_u(j);
        }
    }
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            m.Cs(i, j) = C(i, j) / scale_y(i);
        }
    }
    mat::block<NX, NX>(m.Aa, 0, 0) = A;
    mat::block<NX, NU>(m.Aa, 0, NX) = m.Bs;
    mat::block<NU, NU>(m.Aa, NX, NX) = Matrix<NU, NU, T>::identity();
    if constexpr (ND > 0) {
        mat::block<NX, ND>(m.Aa, 0, NX + NU) = Bd;
        mat::block<ND, ND>(m.Aa, NX + NU, NX + NU) = Matrix<ND, ND, T>::identity();
    }
    mat::block<NX, NU>(m.Ba, 0, 0) = m.Bs;
    mat::block<NU, NU>(m.Ba, NX, 0) = Matrix<NU, NU, T>::identity();
    mat::block<NY, NX>(m.Ca, 0, 0) = m.Cs;
    if constexpr (ND > 0) {
        for (size_t i = 0; i < NY; ++i) { // the outputs carry an estimated output bias, so the output limits see it
            for (size_t j = 0; j < ND; ++j) {
                m.Ca(i, NX + NU + j) = Cd(i, j) / scale_y(i);
            }
        }
    }
    return m;
}

/**
 * @brief The cost's weights carried onto the QP's scaled signals: the cost is the physical signals',
 *        so the scaling conditions the QP and leaves its minimizer where it was (#255)
 */
template<size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr MPCStageCost<NU, NY, T> mpc_scaled_weights(
    const MPCStageCost<NU, NY, T>& cost,
    const ColVec<NU, T>&           scale_u,
    const ColVec<NY, T>&           scale_y,
    T                              scale_slack
) {
    return MPCStageCost<NU, NY, T>{
        .Qy = on_scaled_signal(cost.Qy, scale_y),
        .Rdu = on_scaled_signal(cost.Rdu, scale_u),
        .Ru = on_scaled_signal(cost.Ru, scale_u),
        .slack_weight = cost.slack_weight * scale_slack * scale_slack,
    };
}

/**
 * @brief Adds the input weights to ½·the Hessian @p Hm and ½·the state gradient map @p Fx of the
 *        output cost, and writes the QP's H, F_x, and F_ut from them
 *
 * R_Δu weighs each move. R_u weighs the input at each of the NP periods, where it is the sum of the moves
 * made by then, so move i is weighed from its own period @p starts[i] to the horizon's end, the last hold
 * included (mpc_weighed_periods), and its gradient reads u′_prev and the input target of each move. The
 * slack's weight closes H.
 */
template<MpcShape S, typename T, size_t NXA, size_t NMOVES>
constexpr void mpc_input_cost(
    MPCArtifacts<S, T>&              art,
    Matrix<NMOVES, NMOVES, T>&       Hm,
    Matrix<NMOVES, NXA, T>&          Fx,
    const damp::array<size_t, S.nc>& starts,
    const Matrix<S.nu, S.nu, T>&     Rdu,
    const Matrix<S.nu, S.nu, T>&     Ru,
    T                                slack_weight
) {
    using Art = MPCArtifacts<S, T>;
    constexpr size_t NX = Art::NXL;
    constexpr size_t NU = S.nu;
    constexpr size_t NC = S.nc;
    for (size_t i = 0; i < NC; ++i) {
        for (size_t j = 0; j < NC; ++j) {
            const size_t m = (i > j) ? i : j;
            mat::block<NU, NU>(Hm, i * NU, j * NU) += static_cast<T>(S.np - starts[m]) * Ru;
        }
        mat::block<NU, NU>(Hm, i * NU, i * NU) += Rdu;
    }
    mat::block<NMOVES, NMOVES>(art.H, 0, 0) = T{2} * Hm;
    if constexpr (Art::NS > 0) {
        art.H(NMOVES, NMOVES) = T{2} * slack_weight;
    }

    damp::array<T, NC> periods{}; // that Ru weighs each move's input, read once: in the loop below g++ -O2 warns of a move past NC
    for (size_t j = 0; j < NC; ++j) {
        periods[j] = static_cast<T>(mpc_weighed_periods(art, j));
    }
    for (size_t i = 0; i < NC; ++i) {
        mat::block<NU, NU>(Fx, i * NU, NX) += static_cast<T>(S.np - starts[i]) * Ru;
        for (size_t j = i; j < NC; ++j) {
            mat::block<NU, NU>(art.F_ut, i * NU, j * NU) = (T{2} * periods[j]) * Ru;
        }
    }
    art.F_x = T{2} * Fx;
}

/**
 * @brief The stage cost on z, for the terminal DARE and the loop's certificate, with R_Δu and R_u
 *        (mpc_move_cost): on Qy with the DARE cost (a continuous plant's from @p W, the output
 *        cost's period cost), or what the plain cost's weights see on any step, Qy plus the
 *        TerminalCost's; empty where a weight sampled non-finite
 */
template<size_t NX, size_t NXP, size_t NU, size_t NY, size_t ND, typename T, size_t NS>
[[nodiscard]] constexpr damp::optional<MpcMoveCost<NX, NU, T>> mpc_stage_move_cost(
    const MpcContinuousCost<NXP, NU, NY, ND, T>& plant,
    const MPCStageCost<NU, NY, T>&               weights,
    const MPCTerminalChoice<NY, T>&              terminal,
    const damp::optional<Matrix<NS, NS, T>>&     W,
    const Matrix<NY, NX, T>&                     Cs,
    const ColVec<NU, T>&                         scale_u,
    const ColVec<NY, T>&                         scale_y,
    const Matrix<NU, NU, T>&                     Rdu,
    const Matrix<NU, NU, T>&                     Ru
) {
    const bool              dare_on = terminal.kind != MPCTerminal::weight;
    const Matrix<NY, NY, T> Qy_stage = dare_on ? weights.Qy : Matrix<NY, NY, T>(weights.Qy + terminal.Qy);
    const auto              W_sum = (plant.on && !dare_on) ? mpc_model_period_cost<NX>(plant, Qy_stage, scale_u, scale_y) : damp::nullopt;
    const auto&             W_stage = dare_on ? W : W_sum; // on Qy itself: the output cost's
    if (plant.on && !W_stage) {
        return damp::nullopt; // a non-finite weight
    }
    const auto stage = plant.on ? mpc_stage_of<NX, NU>(*W_stage) : MpcStageCost<NX, NU, T>{.Q_x = Cs.transpose() * (Qy_stage * Cs)};
    return mpc_move_cost(stage, Rdu, Ru);
}

/** @brief The state the terminal ingredients read, z_N = [x_N − x_t; u′_{N−1} − u′_t] = Φ_z·x̃ + Γ_z·Z. */
template<size_t NX, size_t NU, size_t NXA, size_t NMOVES, typename T>
struct MpcTerminalMap {
    Matrix<NX + NU, NXA, T>    Phi_z{};   ///< Its map of x̃
    Matrix<NX + NU, NMOVES, T> Gamma_z{}; ///< Its map of the moves Z
};

/** @brief z_N from the predictions: the state rows of x̃_N, and input rows that select u′_prev and sum the moves. */
template<size_t NP, size_t NC, size_t NXA, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr MpcTerminalMap<NX, NU, NXA, NC * NU, T> mpc_terminal_map(const MpcPred<NP, NC, NXA, NX, NU, NY, T>& pred) {
    MpcTerminalMap<NX, NU, NXA, NC * NU, T> map{};
    mat::block<NX, NXA>(map.Phi_z, 0, 0) = pred.Phi_x;
    mat::block<NU, NU>(map.Phi_z, NX, NX) = Matrix<NU, NU, T>::identity();
    mat::block<NX, NC * NU>(map.Gamma_z, 0, 0) = pred.Gamma_x;
    for (size_t j = 0; j < NC; ++j) {
        mat::block<NU, NU>(map.Gamma_z, NX, j * NU) = Matrix<NU, NU, T>::identity();
    }
    return map;
}

/**
 * @brief The DARE terminal cost: the cost-to-go P of the stage cost @p move_cost and its LQR
 *        K_terminal (mpc_dare_lqr), and P's term on z_N added to the QP's H and F_x
 */
template<MpcShape S, typename T, size_t NX, size_t NXA, size_t NMOVES>
constexpr DesignStatus mpc_dare_terminal(
    MPCArtifacts<S, T>&                             art,
    const Matrix<NX, NX, T>&                        A,
    const Matrix<NX, S.nu, T>&                      Bs,
    const MpcMoveCost<NX, S.nu, T>&                 move_cost,
    const Matrix<S.nu, S.nu, T>&                    Rdu,
    const Matrix<S.nu, S.nu, T>&                    Ru,
    const MpcTerminalMap<NX, S.nu, NXA, NMOVES, T>& map
) {
    const auto st = mpc_dare_lqr(A, Bs, move_cost, Rdu, Ru, art.P, art.K_terminal);
    if (st != DesignStatus::ok) {
        return st;
    }
    const auto HP = map.Gamma_z.transpose() * (art.P * map.Gamma_z);
    const auto FP = map.Gamma_z.transpose() * (art.P * map.Phi_z);
    mat::block<NMOVES, NMOVES>(art.H, 0, 0) += T{2} * HP;
    art.F_x = art.F_x + (T{2} * FP);
    return DesignStatus::ok;
}

/**
 * @brief Writes the QP's constraint rows: Δu and u at each planned move, the bounded outputs and
 *        states over the prediction horizon with their softness on the slack, and their bounds
 *        (mpc_box_bounds)
 */
template<MpcShape S, typename T, size_t NX, size_t NXA>
constexpr void mpc_constraint_rows(
    MPCArtifacts<S, T>&                                          art,
    const MpcPred<S.np, S.nc, NXA, NX, S.nu, S.ny, T>&           pred,
    const Matrix<NXA, NXA, T>&                                   Aa,
    const Matrix<NXA, S.nu, T>&                                  Ba,
    const damp::array<size_t, S.nc>&                             starts,
    const MPCConstraintSet<S.nu, S.nxc, S.nyc, T, S.ndu, S.ncl>& constraints
) {
    constexpr size_t NU = S.nu;
    constexpr size_t NY = S.ny;
    constexpr size_t NP = S.np;
    constexpr size_t NC = S.nc;
    constexpr size_t NDU = S.ndu;
    constexpr size_t NYC = S.nyc;
    constexpr size_t NXC = S.nxc;
    constexpr size_t NMOVES = NC * NU;
    constexpr size_t NXS = NP * NXC;
    using R = MpcRows<S>;
    const auto I_u = Matrix<NU, NU, T>::identity();
    for (size_t i = 0; i < NC; ++i) {
        if constexpr (NDU > 0) {
            mat::block<NU, NU>(art.A_con.A, R::du + (i * NU), i * NU) = I_u;
        }
        for (size_t j = 0; j <= i; ++j) {
            mat::block<NU, NU>(art.A_con.A, R::u + (i * NU), j * NU) = I_u;
        }
    }
    //! The bounded outputs over the horizon: their rows of the output prediction, step by step.
    for (size_t kb = 0; kb < NP; ++kb) {
        for (size_t j = 0; j < NYC; ++j) {
            const size_t row = (kb * NYC) + j;
            const size_t from = (kb * NY) + constraints.y_outputs[j];
            for (size_t c = 0; c < NMOVES; ++c) {
                art.A_con.A(R::y + row, c) = pred.Gamma(from, c);
            }
            for (size_t c = 0; c < NXA; ++c) {
                art.B_map(row, c) = -pred.Phi(from, c);
            }
            const T unit = art.scale_slack / art.scale_y(constraints.y_outputs[j]); // y ≤ upper + V·ε, scaled
            art.A_con.A(R::y + row, NMOVES) = -constraints.y_softness.upper(j) * unit;
            art.A_con.lower_offset(R::y + row) = -(constraints.y_softness.upper(j) + constraints.y_softness.lower(j)) * unit;
        }
    }
    if constexpr (NXC > 0) {
        //! The bounded states over the horizon, scaled: the state rows of the same prediction, x = S_x·Ã^k·x̃ + ….
        Matrix<NXC, NXA, T> Sx{};
        for (size_t i = 0; i < NXC; ++i) {
            Sx(i, constraints.x_states[i]) = T{1} / art.scale_x(i);
        }
        const auto xpred = mpc_predictions<NP, NC, NXA, NX, NU, NXC, T>(Aa, Ba, Sx, starts);
        mat::block<NXS, NMOVES>(art.A_con.A, R::x, 0) = xpred.Gamma;
        mat::block<NXS, NXA>(art.B_map, R::x - R::y, 0) = -xpred.Phi;
        for (size_t kb = 0; kb < NP; ++kb) {
            for (size_t j = 0; j < NXC; ++j) {
                const T unit = art.scale_slack / art.scale_x(j);
                art.A_con.A(R::x + (kb * NXC) + j, NMOVES) = -constraints.x_softness.upper(j) * unit;
                art.A_con.lower_offset(R::x + (kb * NXC) + j) = -(constraints.x_softness.upper(j) + constraints.x_softness.lower(j)) * unit;
            }
        }
    }
    detail::mpc_box_bounds(art, constraints.limits);
}

/**
 * @brief Writes the rows of the coupled limits, E_u·u_k + E_Δu·Δu_k + E_y·y_k at each of their points k,
 *        scaled, with their softness on the slack; their bounds are mpc_box_bounds'
 *
 * u_k is the input over period k, u_prev and the moves up to k; Δu_k the move made at k; and y_k the
 * output at the sample that starts it, C·x̃ now (k = 0) and the prediction after. The points are the
 * planned moves, or every one from now (coupled_points). A point that repeats the one before it, no move
 * made and no output read, is left a row of zeros, which mpc_box_bounds leaves unbounded, and so is one
 * no planned move reaches (an output alone now, or within a delay).
 */
template<MpcShape S, typename T, size_t NX, size_t NXA>
constexpr void mpc_coupled_rows(
    MPCArtifacts<S, T>&                                art,
    const MpcPred<S.np, S.nc, NXA, NX, S.nu, S.ny, T>& pred,
    const Matrix<S.ny, NXA, T>&                        Ca,
    const damp::array<size_t, S.nc>&                   starts
)
    requires(S.ncl > 0)
{
    constexpr size_t NU = S.nu;
    constexpr size_t NY = S.ny;
    constexpr size_t NC = S.nc;
    constexpr size_t NMOVES = NC * NU;
    using R = MpcRows<S>;
    const auto& E = art.coupling;
    const auto  move_at = [&starts](size_t k) {
        bool made = false;
        for (const size_t start : starts) {
            made = made || start == k;
        }
        return made;
    };
    for (size_t p = 0; p < S.nclp; ++p) {
        const size_t k = (S.nclp > NC) ? p : starts[p];
        const bool   move_now = move_at(k);
        const bool   move_before = k > 0 && k < S.np && move_at(k - 1);
        for (size_t g = 0; g < S.ncl; ++g) {
            const bool reads_output = row_reads(E.Ey, g);
            if (!move_now && !reads_output && !(move_before && row_reads(E.Eu, g) && row_reads(E.Edu, g))) {
                continue; // the point before it again
            }
            const size_t row = R::coupled + (p * S.ncl) + g;
            const T      unit = T{1} / E.scale(g);
            for (size_t i = 0; i < NU; ++i) {
                const T su = art.scale_u(i) * unit;
                art.B_map(row - R::y, NX + i) = -E.Eu(g, i) * su;
                for (size_t j = 0; j < NC && starts[j] <= k; ++j) {
                    art.A_con.A(row, (j * NU) + i) = (E.Eu(g, i) + (starts[j] == k ? E.Edu(g, i) : T{0})) * su;
                }
            }
            for (size_t r = 0; r < NY && reads_output; ++r) {
                const T ey = E.Ey(g, r) * art.scale_y(r) * unit; // on the QP's scaled output
                for (size_t c = 0; c < NXA; ++c) {
                    art.B_map(row - R::y, c) -= ey * ((k == 0) ? Ca(r, c) : pred.Phi(((k - 1) * NY) + r, c));
                }
                for (size_t c = 0; c < NMOVES && k > 0; ++c) {
                    art.A_con.A(row, c) += ey * pred.Gamma(((k - 1) * NY) + r, c);
                }
            }
            art.A_con.A(row, NMOVES) = -E.softness.upper(g) * art.scale_slack * unit;
            art.A_con.lower_offset(row) = -(E.softness.upper(g) + E.softness.lower(g)) * art.scale_slack * unit;
        }
    }
}

/**
 * @brief Writes what the plan reads of a measured disturbance over the horizon (MPCDisturbancePreview),
 *        once the QP's cost, terminal cost, and terminal rows are written
 *
 * With δd_k = d_k − d_0, the free response is e_{k+1} = A·e_k + B_d·δd_k. The cost at period k is on the
 * deviation from that period's target, the steady state [N_x; N_u]·δd_k = @p steady_d·δd_k from the one
 * under d_0, and the terminal cost on the deviation from the last period's, which holds after the horizon.
 * So P is the cost-to-go of the plan's own end: on a plan with a move at every period, the unconstrained
 * command does not depend on where the horizon ends once d is constant.
 *
 * The gradient per unit δd_k collects what all later costs ask of e_{k+1}, an adjoint run back from the
 * terminal cost: G_NP = 2·Γ_zᵀ·P on the state, and G_k = G_{k+1}·A + the cost at k. It leaves out Ru's
 * target, the target's input under each period's d, which the tick forms with a Preview's.
 *
 * @p by_period is a continuous plant's gradient map of each period (mpc_output_cost); a discrete plant's
 * is on its sampled outputs, F_r's.
 */
template<MpcShape S, typename T, size_t NX, size_t NXA, size_t NMOVES>
constexpr void mpc_preview_maps(
    MPCArtifacts<S, T>&                                            art,
    const Matrix<NXA, NXA, T>&                                     Aa,
    const Matrix<S.ny, NX, T>&                                     Cs,
    const Matrix<NX + S.nu, S.nmp, T>&                             steady_d,
    const MpcTerminalMap<NX, S.nu, NXA, NMOVES, T>&                map,
    const damp::array<Matrix<NMOVES, NXA, T>, preview_periods<S>>& by_period,
    bool                                                           continuous
)
    requires(S.nmp > 0)
{
    constexpr size_t NY = S.ny;
    constexpr size_t NU = S.nu;
    constexpr size_t NM = S.nmp;
    constexpr size_t kAt = NX + NU + S.nd; // the measured d among x̃'s rows
    using Preview = MPCDisturbancePreview<mpc_bounded_shape<S, S.nu>, T>;
    Preview&                out = art.preview;
    const Matrix<NX, NX, T> A = mat::block<NX, NX>(Aa, 0, 0);
    const Matrix<NX, NM, T> Bd = mat::block<NX, NM>(Aa, 0, kAt);
    const Matrix<NY, NM, T> target_y = Cs * mat::block<NX, NM>(steady_d, 0, 0); // the outputs of the target, scaled
    Matrix<NX + NU, NM, T>  target_z = steady_d;                                // the target as the terminal cost reads it, its input scaled
    for (size_t j = 0; j < NU; ++j) {
        for (size_t c = 0; c < NM; ++c) {
            target_z(NX + j, c) /= art.scale_u(j);
        }
    }
    const Matrix<NMOVES, NX + NU, T> end = T{2} * (map.Gamma_z.transpose() * art.P); // zero with a TerminalCost, as P is
    Matrix<NMOVES, NX, T>            later = mat::block<NMOVES, NX>(end, 0, 0);
    for (size_t k = S.np - 1; k > 0; --k) {
        const Matrix<NMOVES, NY, T> on_reference = mat::block<NMOVES, NY>(art.F_r, 0, k * NY);
        if (!continuous) {
            later += on_reference * Cs; // the output at sample k + 1
        }
        Matrix<NMOVES, NM, T> g = (later * Bd) - (on_reference * target_y);
        if (k == S.np - 1) {
            g -= end * target_z;
        }
        later = later * A;
        if (continuous) {
            g += mat::block<NMOVES, NM>(by_period[k], 0, kAt);
            later += mat::block<NMOVES, NX>(by_period[k], 0, 0);
        }
        mat::block<NMOVES, NM>(out.gradient, 0, (k - 1) * NM) = g;
    }

    if constexpr (Preview::NXR > 0) {
        out.A = A;
        out.Bd = Bd;
        const auto& c = art.constraints;
        for (size_t i = 0; i < NX; ++i) {
            for (size_t j = 0; j < S.nyc; ++j) {
                out.rows(j, i) = -Cs(c.y_outputs[j], i);
            }
            for (size_t j = 0; j < S.nxc; ++j) {
                out.rows(S.nyc + j, i) = (c.x_states[j] == i) ? T{-1} / art.scale_x(j) : T{0};
            }
            if constexpr (S.nclp > S.np) {
                for (size_t g = 0; g < S.ncl; ++g) {
                    for (size_t r = 0; r < NY; ++r) {
                        out.rows(S.nyc + S.nxc + g, i) -= art.coupling.Ey(g, r) * art.C(r, i) / art.coupling.scale(g);
                    }
                }
            }
        }
    }
    if constexpr (S.nt_max > 0) {
        //! The terminal rows are on z_N from the target, G·z_N + G_target·[y_t; u_t] ≤ h, both moved to the last period's
        Matrix<NY + NU, NM, T> q{};
        mat::block<NY, NM>(q, 0, 0) = art.C * mat::block<NX, NM>(steady_d, 0, 0);
        mat::block<NU, NM>(q, NY, 0) = mat::block<NU, NM>(steady_d, NX, 0);
        out.terminal = (art.G_terminal * target_z) - (art.G_terminal_target * q);
    }
}

/**
 * @brief Puts the DARE terminal cost about the last reference a Preview gives, not the first: its term on
 *        the last step's reference, into F_r
 *
 * The cost-to-go is on z_N from the steady state it goes to, and after the horizon that is the one of the
 * last y_ref given, held from there on. The QP is posed about the steady state of y_ref[0], so the move
 * between the two, [N_x; N_u]·(y_ref[NP − 1] − y_ref[0]) = @p steady_y per unit of it, enters the gradient as
 * −2·Γ_zᵀ·P·[N_x; N_u]. The last step's columns of F_r take it, which the tick multiplies by that move
 * already: nothing where y_ref is held. P is zero with a TerminalCost, whose weight on the last output is
 * about its own reference.
 */
template<MpcShape S, typename T, size_t NX, size_t NXA, size_t NMOVES>
constexpr void mpc_terminal_reference(MPCArtifacts<S, T>& art, const MpcTerminalMap<NX, S.nu, NXA, NMOVES, T>& map, const Matrix<NX + S.nu, S.ny, T>& steady_y) {
    Matrix<NX + S.nu, S.ny, T> target_z = steady_y; // per unit of the scaled reference, its input scaled as the terminal cost reads it
    for (size_t c = 0; c < S.ny; ++c) {
        for (size_t i = 0; i < NX + S.nu; ++i) {
            target_z(i, c) *= art.scale_y(c);
        }
        for (size_t j = 0; j < S.nu; ++j) {
            target_z(NX + j, c) /= art.scale_u(j);
        }
    }
    mat::block<NMOVES, S.ny>(art.F_r, 0, (S.np - 1) * S.ny) += T{2} * (map.Gamma_z.transpose() * (art.P * target_z));
}

/** @brief Keeps the rows of the invariant set @p inv that constrain z as the QP's terminal rows; the rest bound the target alone (a design assumption). */
template<MpcShape S, typename T, typename Set>
constexpr void mpc_keep_terminal_rows(MPCArtifacts<S, T>& art, const Set& inv) {
    constexpr size_t NU = S.nu;
    constexpr size_t NY = S.ny;
    constexpr size_t NZD = MPCArtifacts<S, T>::NXL + NU;
    size_t           kept = 0;
    for (size_t r = 0; r < inv.n_rows; ++r) {
        T zsum{0};
        for (size_t j = 0; j < NZD; ++j) {
            zsum += damp::abs(inv.G(r, j));
        }
        if (!(zsum > T{0})) {
            continue;
        }
        for (size_t j = 0; j < NZD; ++j) {
            art.G_terminal(kept, j) = inv.G(r, j);
        }
        for (size_t j = 0; j < NY + NU; ++j) {
            art.G_terminal_target(kept, j) = inv.G(r, NZD + j);
        }
        art.h_terminal(kept) = inv.h(r);
        ++kept;
    }
    art.n_terminal = kept;
}

/**
 * @brief The terminal set of an InvariantSet: the maximal invariant set of w = [z; q] under
 *        w⁺ = blkdiag(A_z − B_z·K, I)·w, valid for every target q = [y_t; u_t] in the tightened
 *        boxes, the target entering each row's offset; its rows on z become the QP's terminal rows
 */
template<MpcShape S, typename T, size_t NX>
constexpr DesignStatus mpc_invariant_terminal(
    MPCArtifacts<S, T>&                                          art,
    const Matrix<NX, NX, T>&                                     A,
    const Matrix<NX, S.nu, T>&                                   Bs,
    const Matrix<S.ny, NX, T>&                                   C,
    const MPCConstraintSet<S.nu, S.nxc, S.nyc, T, S.ndu, S.ncl>& constraints,
    T                                                            target_margin
) {
    if (!damp::finite_positive(target_margin) || !(target_margin < T{1})) {
        return DesignStatus::invalid_parameter;
    }
    constexpr size_t  NU = S.nu;
    constexpr size_t  NY = S.ny;
    constexpr size_t  NYC = S.nyc;
    constexpr size_t  NDU = S.ndu;
    constexpr size_t  NT_max = S.nt_max;
    constexpr size_t  NZD = NX + NU;
    constexpr size_t  NA = NZD + NY + NU;
    constexpr size_t  NG = (4 * NYC) + (4 * NU) + (2 * NDU);
    const auto        tm = mpc_terminal_model(A, Bs);
    Matrix<NA, NA, T> A_w{};
    mat::block<NZD, NZD>(A_w, 0, 0) = tm.A - (tm.B * art.K_terminal);
    mat::block<NY + NU, NY + NU>(A_w, NZD, NZD) = Matrix<NY + NU, NY + NU, T>::identity();
    Matrix<NG, NA, T> G0{};
    ColVec<NG, T>     h0{};
    mpc_terminal_rows<S>(C, art.K_terminal, art.scale_u, art.scale_y, constraints, target_margin, art.Ts, G0, h0);
    const auto inv = maximal_invariant_set<NT_max>(A_w, G0, h0);
    if (!inv.success) {
        return inv.status;
    }
    mpc_keep_terminal_rows(art, inv);
    return DesignStatus::ok;
}

/** @brief The horizons fit: 1 ≤ NC ≤ NP, NC 0 where the call left it out. */
template<size_t NP, size_t NC>
inline constexpr bool mpc_horizons = NC >= 1 && NC <= NP;

/**
 * @brief design::mpc's QP on a discrete model of the law: its scales, the condensed cost and rows
 *        on the scaled signals, the terminal ingredient, and the certificate of the loop it closes
 *        while no limit is active
 *
 * On a continuous plant (@p plant on) the cost integrates each period, and the move and input
 * weights are per second. @p Bd and @p Cd are the disturbance channels (ND: the estimated, then the
 * measured ones). The steps refuse in order: the data (mpc_data_status), a first move no output
 * sees, a weight the sampling makes non-finite, the terminal DARE, the terminal set, and the loop
 * (mpc_unconstrained_loop). @p steady_y is the target per unit of each output's reference on the law's
 * model (steady_state_of_outputs), and @p steady_d per unit measured d, where a DisturbancePreview reads
 * it (no columns without one).
 */
template<MpcShape S, size_t NX, typename T, size_t NW, size_t NV, size_t ND, size_t NXP>
constexpr MPCArtifacts<S, T> mpc_impl(
    const StateSpace<NX, S.nu, S.ny, T, NW, NV>&                 sys,
    const Matrix<NX, ND, T>&                                     Bd,
    const Matrix<S.ny, ND, T>&                                   Cd,
    const MPCStageCost<S.nu, S.ny, T>&                           cost,
    const MPCConstraintSet<S.nu, S.nxc, S.nyc, T, S.ndu, S.ncl>& constraints,
    const MPCTerminalChoice<S.ny, T>&                            terminal_option,
    const damp::optional<size_t>&                                budget,
    const damp::array<size_t, S.nui>&                            integers,
    const damp::array<size_t, S.nh>&                             holds,
    const MPCCoupling<S.ncl, S.nclp, S.nu, S.ny, T>&             coupling,
    const MpcContinuousCost<NXP, S.nu, S.ny, ND, T>&             plant,
    const Matrix<NX + S.nu, S.ny, T>&                            steady_y,
    const Matrix<NX + S.nu, S.nmp, T>&                           steady_d
) {
    constexpr size_t NP = S.np;
    constexpr size_t NC = S.nc;
    constexpr size_t NU = S.nu;
    constexpr size_t NY = S.ny;
    constexpr size_t NT_max = S.nt_max;
    static_assert(NP >= 1, "Prediction horizon must be at least one step.");
    static_assert(mpc_horizons<NP, NC>, "Control horizon must satisfy 1 <= NC <= NP.");
    static_assert(NX == S.nxl() && ND == S.ndm(), "The QP's model is the law's, its disturbance channels [d̂; d].");

    constexpr size_t NXA = NX + NU + ND;
    constexpr size_t NMOVES = NC * NU;

    using Art = MPCArtifacts<S, T>;
    Art art{};
    art.constraints = constraints;
    art.C = sys.C;
    art.Cd = Cd;
    art.Ts = sys.Ts;
    art.terminal = terminal_option.kind;
    if constexpr (S.nui > 0) {
        art.integer_inputs = integers;
        art.max_qp_iterations = budget.value_or(16 * NC * S.nui); // relaxations of the branch and bound, 16 for each integer move, as solve_miqp's for a variable
    } else {
        // the moves and the slack, then each limit's two sides, the terminal rows and ε ≥ 0
        art.max_qp_iterations = budget.value_or(10 * (Art::NZ1 + (2 * Art::NI_box) + NT_max + Art::NS));
    }
    for (size_t i = 0; i < NT_max; ++i) {
        art.h_terminal(i) = unbounded_bound<T>();
    }
    if (const DesignStatus data = mpc_data_status<S>(sys, cost, terminal_option.Qy, constraints, integers, holds, coupling, art.max_qp_iterations); data != DesignStatus::ok) {
        return set_status(art, data);
    }
    if constexpr (S.ncl > 0) {
        art.coupling = coupling;
        art.coupling.Edu = coupling.Edu * (T{1} / sys.Ts); // on the rate Δu/Ts per second on every plant, as an ActuatorRateLimits (#717)
    }
    mpc_set_scales(art, constraints, integers);
    if constexpr (S.ncl > 1) {
        if (!coupled_rows_compatible(art, constraints.limits)) {
            return set_status(art, DesignStatus::invalid_parameter); // hard rows on the inputs that each meet their box, and no input meets together
        }
    }
    if constexpr (S.nh > 0) {
        for (size_t j = 1; j < NC; ++j) {
            art.move_starts[j] = art.move_starts[j - 1] + holds[j - 1];
        }
    }
    damp::array<size_t, NC> starts{}; // the period each planned move is made at
    for (size_t j = 0; j < NC; ++j) {
        starts[j] = mpc_move_start(art, j);
    }

    const MPCStageCost<NU, NY, T> weights = mpc_scaled_weights(cost, art.scale_u, art.scale_y, art.scale_slack);
    MPCTerminalChoice<NY, T>      terminal = terminal_option;
    terminal.Qy = on_scaled_signal(terminal_option.Qy, art.scale_y);

    const auto  model = mpc_scaled_model(sys.A, sys.B, sys.C, Bd, Cd, art.scale_u, art.scale_y);
    const auto& Bs = model.Bs;
    const auto& Aa = model.Aa;
    const auto& Ba = model.Ba;
    const auto& Ca = model.Ca;

    const auto pred = mpc_predictions<NP, NC, NXA, NX, NU, NY, T>(Aa, Ba, Ca, starts);
    //! A terminal cost weights the state at NP, delay states included, so it sees past the horizon.
    const bool dare_on = terminal.kind != MPCTerminal::weight;
    if (!dare_on && !mpc_first_moves_reach_outputs<NP>(Aa, Ba, Ca, weights.Ru)) {
        return set_status(art, DesignStatus::invalid_parameter);
    }

    //! On a continuous plant the move and input weights are per second: R_Δu on the rate Δu/Ts, R_u over the period
    const Matrix<NU, NU, T>   Rdu = plant.on ? Matrix<NU, NU, T>(weights.Rdu * (T{1} / plant.Ts)) : weights.Rdu;
    const Matrix<NU, NU, T>   Ru = plant.on ? Matrix<NU, NU, T>(weights.Ru * plant.Ts) : weights.Ru;
    Matrix<NMOVES, NMOVES, T> Hm{};
    Matrix<NMOVES, NXA, T>    Fx{};
    //! A continuous plant's period cost on Qy: every period's output cost, and the DARE's stage cost, from one Van Loan pass
    const auto                                              W = plant.on ? mpc_model_period_cost<NX>(plant, weights.Qy, art.scale_u, art.scale_y) : damp::nullopt;
    damp::array<Matrix<NMOVES, NXA, T>, preview_periods<S>> by_period{};
    if (!mpc_output_cost(art, pred, Aa, Ba, starts, weights, plant, terminal, W, Hm, Fx, by_period)) {
        return set_status(art, DesignStatus::bad_weights); // the plant was sampled: a non-finite weight
    }
    mpc_input_cost(art, Hm, Fx, starts, Rdu, Ru, weights.slack_weight);

    const auto map = mpc_terminal_map(pred);
    const auto move_cost = mpc_stage_move_cost<NX>(plant, weights, terminal, W, model.Cs, art.scale_u, art.scale_y, Rdu, Ru);
    if (!move_cost) {
        return set_status(art, DesignStatus::bad_weights); // a non-finite weight
    }
    if (dare_on) {
        if (const DesignStatus st = mpc_dare_terminal(art, sys.A, Bs, *move_cost, Rdu, Ru, map); st != DesignStatus::ok) {
            return set_status(art, st);
        }
    }

    if constexpr (S.ncl > 0) {
        mpc_coupled_rows(art, pred, Ca, starts);
    }
    mpc_constraint_rows(art, pred, Aa, Ba, starts, constraints);
    if constexpr (NT_max > 0) {
        if (terminal.kind == MPCTerminal::invariant_set) {
            if (const DesignStatus st = mpc_invariant_terminal(art, sys.A, Bs, sys.C, constraints, terminal.target_margin); st != DesignStatus::ok) {
                return set_status(art, st);
            }
        }
    }
    mpc_stack_terminal_rows(art, map.Phi_z, map.Gamma_z);
    if constexpr (S.nmp > 0) {
        mpc_preview_maps(art, Aa, model.Cs, steady_d, map, by_period, plant.on);
    } else {
        static_cast<void>(steady_d);
    }
    if constexpr (S.nz > 0) {
        mpc_terminal_reference(art, map, steady_y); // last: the preview's maps read F_r as the output cost's
    }
    if constexpr (Art::NS > 0) {
        art.A_con.A(Art::NI, NMOVES) = T{-1}; // −ε ≤ 0
        art.b_bound.upper(Art::NI) = T{0};
    }
    return set_status(art, mpc_unconstrained_loop(art, sys.A, Bs, *move_cost, !dare_on));
}

/**
 * @brief @p out with the limits its law starts with: its QP's, and @p disturbance on d̂ (a
 *        DisturbanceLimits; unbounded without one); a refused design ships none, and one whose
 *        disturbance limits are not a box is refused with DesignStatus::invalid_parameter
 */
template<typename Result, size_t ND, typename T>
[[nodiscard]] constexpr Result with_mpc_limits(Result out, const Bounds<ND, T>& disturbance) {
    if (out.success) {
        if (!disturbance.valid()) {
            return refused<Result>(DesignStatus::invalid_parameter); // an end NaN or ±Inf, or a lower end above its upper one
        }
        const auto& c = out.mpc.constraints.limits;
        out.limits = typename Result::Limits{c.actuator, c.actuator_rate, c.output, c.state, c.coupled, disturbance};
    }
    return out;
}

/**
 * @brief The options design::mpc takes after the weights: one filter spec at most, and y_ref held one
 *        way at most, by a target (TrackedOutputs) or an estimated d (a disturbance model). A
 *        Handover is an LQ law's: check_mpc_options refuses it with its own message.
 */
using mpc_options = option_set<
    kind::ActuatorLimits, kind::ActuatorRateLimits, one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>, kind::TrackedOutputs, kind::Disturbance,
    kind::MeasuredDisturbance, kind::OutputLimits, kind::StateLimits, kind::CoupledLimits, kind::DisturbanceLimits, kind::Terminal, kind::SlackWeight, kind::QPIterations,
    kind::IntegerInputs, kind::HoldSteps, kind::DisturbancePreview, kind::InputDelay, kind::OutputDelay, kind::OperatingPoint, kind::InitialEstimate, kind::Require>;

/** @brief The options @p Opts hold no Handover, an LQ law's, which design::mpc refuses with its own message. */
template<typename... Opts>
inline constexpr bool mpc_without_handover = option_count<kind::Handover, Opts...> == 0;

/** @brief The terminal option among @p Opts is an InvariantSet: it keeps rows in the QP. */
template<typename... Opts>
inline constexpr bool invariant_set_given = option_count<kind::Terminal, Opts...> == 1 && terminal_rows<Opts...> > 0;

/** @brief An InvariantSet among @p Opts has a free move at every step for its shifted plan, NC = NP: true without one. */
template<size_t NP, size_t NC, typename... Opts>
inline constexpr bool invariant_set_horizon = !invariant_set_given<Opts...> || NC == NP;

/** @brief An InvariantSet among @p Opts stands without a StateLimits, which its rows do not cover: true without one. */
template<typename... Opts>
inline constexpr bool invariant_set_without_state_limits = !invariant_set_given<Opts...> || option_count<kind::StateLimits, Opts...> == 0;

/** @brief An InvariantSet among @p Opts stands without a CoupledLimits, which its rows do not cover: true without one. */
template<typename... Opts>
inline constexpr bool invariant_set_without_coupled_limits = !invariant_set_given<Opts...> || option_count<kind::CoupledLimits, Opts...> == 0;

/** @brief An InvariantSet among @p Opts stands without an IntegerInputs, whose moves its terminal law does not make: true without one. */
template<typename... Opts>
inline constexpr bool invariant_set_without_integer_inputs = !invariant_set_given<Opts...> || option_count<kind::IntegerInputs, Opts...> == 0;

/**
 * @brief The compile-time check of a design::mpc<NP, NC> call's trailing options on a plant with
 *        NU inputs and NY outputs: a kind it does not take, one given twice, two filter specs and
 *        a TrackedOutputs beside a disturbance model are refused (mpc_options), with a
 *        message naming the spelling for the limits, the held outputs, the terminal ingredient
 *        and the QP budget, and so is an InvariantSet with NC < NP, a StateLimits, a CoupledLimits, or an
 *        IntegerInputs, a CoupledLimits of another size than the plant's or that reads nothing, a
 *        TerminalCost whose weight is not NY × NY, and a target that holds more outputs than NU
 *        (a regulator's under a measured d: every output), a HoldSteps that does not give a hold for
 *        each of the NC moves, and a DisturbancePreview without a MeasuredDisturbance.
 */
template<size_t NP, size_t NC, size_t NU, size_t NY, typename... Opts>
constexpr void check_mpc_options() {
    static_assert(
        mpc_without_handover<Opts...>,
        "Handover is an LQ law's: an offset added outside the QP would break its constraints. An MPC hands over from the input track() holds, the base of its first move."
    );
    if constexpr (mpc_without_handover<Opts...>) {
        mpc_options::check<Opts...>(); // a kind it does not take, a kind given twice, two filters, y_ref held two ways
    }
    check_held_outputs<NU, NY, 0, Opts...>(); // the target's: at most NU held
    static_assert(
        invariant_set_horizon<NP, NC, Opts...>,
        "An InvariantSet needs a free move at every step for the shifted plan: mpc<NP, NP>, or leave it out for the DARE terminal cost alone."
    );
    static_assert(
        invariant_set_without_state_limits<Opts...>,
        "An InvariantSet's rows do not cover a StateLimits: bound an output that reads the state with OutputLimits{...}, or leave it out for the DARE terminal cost alone."
    );
    static_assert(
        invariant_set_without_coupled_limits<Opts...>,
        "An InvariantSet's rows do not cover a CoupledLimits: leave the InvariantSet out for the DARE terminal cost alone."
    );
    static_assert(
        coupled_limits_sized<NU, NY, Opts...>,
        "CoupledLimits limits one combination per row: .Eu and .Edu have a column for each input of the plant, .Ey one for each output, and .lower and .upper an entry for each row, "
        "CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}} for one limit on two inputs."
    );
    static_assert(
        coupled_limits_read<Opts...>,
        "CoupledLimits limits a combination of the inputs (.Eu), the moves (.Edu), and the outputs (.Ey): give at least one, as a Matrix."
    );
    static_assert(
        invariant_set_without_integer_inputs<Opts...>,
        "An InvariantSet keeps the QP feasible under a terminal move that is not an integer: leave it out beside an IntegerInputs, for the DARE terminal cost alone."
    );
    static_assert(
        hold_steps_per_move<NC, Opts...>,
        "HoldSteps gives the periods each planned move is held, one entry per move and NP together: mpc<NP, NC> takes NC of them, HoldSteps{1, 1, 2, 6} on mpc<10, 4>."
    );
    static_assert(
        disturbance_preview_measured<Opts...>,
        "DisturbancePreview lets a tick take the measured disturbance d over the horizon: give the design a MeasuredDisturbance{.Bd = Bd} beside it, which says where d enters."
    );
    static_assert(
        terminal_cost_fits<NY, option_t<kind::Terminal, DareCost, Opts...>>,
        "TerminalCost::Qy weighs every output of the plant on the last step, NY x NY: a Matrix, or a scalar on one output (left out: MPCCost::Qy)."
    );
}

/** @brief Whether a design::mpc call has an estimator: a KalmanNoise, ObserverPoles or an ObserverGain among its options. */
template<typename... Opts>
inline constexpr bool mpc_estimated = (FilterSpec<Opts> || ...);

/** @brief The first status that is not ok among @p statuses, else ok. */
template<typename... S>
constexpr DesignStatus first_failure(S... statuses) {
    DesignStatus out = DesignStatus::ok;
    ((out = (out == DesignStatus::ok) ? statuses : out), ...);
    return out;
}

/**
 * @brief The continuous stage cost of a design from @p sys at `Ts`: the plant, its outputs and the
 *        disturbance's continuous channel @p Bd_c; off on a discrete plant (@p D plant).
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND>
[[nodiscard]] constexpr MpcContinuousCost<NX, NU, NY, ND, T> mpc_continuous_cost(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const Matrix<NX, ND, T>&                 Bd_c,
    T                                        Ts,
    const damp::array<DelaySplit<T>, NU>&    inputs = {}
) {
    MpcContinuousCost<NX, NU, NY, ND, T> out{};
    if constexpr (D == Domain::sampled) {
        out = MpcContinuousCost<NX, NU, NY, ND, T>{.A = sys.A, .B = sys.B, .Bd = Bd_c, .C = sys.C, .D = sys.D, .Ts = Ts, .on = true, .inputs = inputs};
    } else {
        static_cast<void>(sys);
        static_cast<void>(Bd_c);
        static_cast<void>(Ts);
        static_cast<void>(inputs);
    }
    return out;
}

/** @brief Each input's delay as discretize split it, d·Ts + τ: none without an InputDelay. */
template<size_t NU, typename T, typename Delay>
[[nodiscard]] constexpr damp::array<DelaySplit<T>, NU> input_delays_of(const Delay& delay, T Ts) {
    if constexpr (OptionOf<Delay, kind::InputDelay>) {
        const auto split = channel_delay_splits<NU>(delay.seconds, Ts, input_delay_states<Delay>);
        return split ? *split : damp::array<DelaySplit<T>, NU>{}; // sampled_model refused a delay discretize does not take
    } else {
        static_cast<void>(delay);
        static_cast<void>(Ts);
        return {};
    }
}

/**
 * @brief Whether the runtime can read y_ref on the outputs @p aim holds: fewer than every output, every
 *        output with no list, or a list of all NY in the plant's order. With every output held
 *        the runtime takes y_ref itself as the QP's reference on each output, so a full list in
 *        another order is refused (DesignStatus::bad_index_lists).
 */
template<size_t NY, typename Aim>
[[nodiscard]] constexpr bool in_output_order(const Aim& aim) {
    const auto list = listed_outputs(aim);
    if constexpr (outputs_listed<Aim> == NY) {
        for (size_t i = 0; i < NY; ++i) {
            if (list[i] != i) {
                return false;
            }
        }
    } else {
        static_cast<void>(list);
    }
    return true;
}

/**
 * @brief The constraints @p c about the operating point @p point, on a law's model of @p NXL states
 *        (@p NID input delay states per input, each at u_op): the QP's rows in deviations from it
 *        (mpc_limits_about), as a design on deviations by hand would take them, the coupled limits less
 *        what @p coupling reads at it. Themselves without a point.
 */
template<size_t NXL, size_t NID, size_t NU, size_t NXC, size_t NYC, typename T, size_t NDU, size_t NCL, size_t NCLP, size_t NY, typename Point>
[[nodiscard]] constexpr MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL> constraints_about(
    const MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL>& c, const MPCCoupling<NCL, NCLP, NU, NY, T>& coupling, const Point& point
) {
    if constexpr (has_point<Point>) {
        MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL> out = c;
        out.limits = mpc_limits_about(c.limits, c.y_outputs, c.x_states, filter_point<NXL, NU, NID>(point).x, point.u, point.y, coupling.at(point.u, point.y));
        return out;
    } else {
        static_cast<void>(coupling);
        static_cast<void>(point);
        return c;
    }
}

/**
 * @brief @p out, an MPC design on the deviation model, about the operating point @p point: its QP's
 *        limits absolute again (@p limits, the call's), its filter carrying the point
 *        (with_operating_point), its target the offset that makes it absolute (target_at_point,
 *        y_ref's map @p held), the point and y_ref's map recorded; refused with invalid_parameter for a
 *        point that is not finite. @p out itself without a point.
 */
template<size_t NID, typename Result, typename Point, size_t NZ, size_t NY, typename T, typename Limits>
constexpr void place_at_point(Result& out, const Point& point, const Matrix<NZ, NY, T>& held, const Limits& limits) {
    if constexpr (has_point<Point>) {
        out.mpc.constraints.limits = limits; // absolute, as the runtime reads and sets them
        out.operating_point = point;
        if constexpr (NZ > 0) {
            out.reference_map = held;
        }
        if (out.success && !point_finite(point)) {
            out = refused<Result>(DesignStatus::invalid_parameter);
        }
    } else {
        static_cast<void>(out);
        static_cast<void>(point);
        static_cast<void>(held);
        static_cast<void>(limits);
    }
}

/** @brief y_ref's map of y for the outputs a target under @p Aim holds (held_selector), none for a regulator. */
template<size_t NY, typename T, typename Aim>
constexpr Matrix<reference_outputs<Aim, NY>, NY, T> held_map_of(const Aim& aim) {
    if constexpr (reference_outputs<Aim, NY> > 0) {
        return held_selector<NY, T>(aim);
    } else {
        static_cast<void>(aim);
        return {};
    }
}

/** @brief A target design @p target about @p point (target_at_point, y_ref's map @p held), itself without one. */
template<size_t NID, typename Target, typename Point, size_t NZ, size_t NY, typename T>
[[nodiscard]] constexpr auto target_at(const Target& target, const Point& point, const Matrix<NZ, NY, T>& held) {
    if constexpr (has_point<Point>) {
        return target_at_point<NID>(target, held, point);
    } else {
        static_cast<void>(point);
        static_cast<void>(held);
        return target;
    }
}

/** @brief A filter design @p filter about @p point (with_operating_point), itself without one. */
template<size_t NID, typename Filter, typename Point>
[[nodiscard]] constexpr auto filter_at(const Filter& filter, const Point& point) {
    if constexpr (has_point<Point>) {
        return with_operating_point<NID>(filter, point);
    } else {
        static_cast<void>(point);
        return filter;
    }
}

/** @brief The last N columns of the target's map @p target, of its measured disturbances or its references, on the law's model of NXL states: a late reading's delay states left out. */
template<size_t NXL, size_t NU, size_t N, size_t NXT, size_t NC, typename T>
[[nodiscard]] constexpr Matrix<NXL + NU, N, T> steady_state_on_law(const Matrix<NXT, NC, T>& target) {
    Matrix<NXL + NU, N, T> out{};
    mat::block<NXL, N>(out, 0, 0) = mat::block<NXL, N>(target, 0, NC - N);
    mat::block<NU, N>(out, NXL, 0) = mat::block<NU, N>(target, NXT - NU, NC - N);
    return out;
}

/** @brief The target per unit of the reference on each output, on the law's model: @p target_y_ref on the outputs it holds, which @p held (held_map_of) picks, 0 on the others. */
template<size_t NXL, size_t NU, size_t NXT, size_t NREF, size_t NY, typename T>
[[nodiscard]] constexpr Matrix<NXL + NU, NY, T> steady_state_of_outputs(const Matrix<NXT, NREF, T>& target_y_ref, const Matrix<NREF, NY, T>& held) {
    if constexpr (NREF > 0) {
        return steady_state_on_law<NXL, NU, NREF>(target_y_ref) * held;
    } else {
        static_cast<void>(target_y_ref);
        static_cast<void>(held);
        return {}; // a regulator: no reference
    }
}

/**
 * @brief The MPC on the measured state: the measurement is x, the QP on the plant's model and its
 *        outputs C·x with the measured-disturbance channel, and the target of
 *        design::detail::steady_state_target with the same options (held_target): on the outputs a
 *        TrackedOutputs @p held lists, else a regulator's (Absent), under the measured d, which a tick
 *        takes over the horizon on NMP inputs (a DisturbancePreview: every one; 0: none).
 */
template<
    Domain D, size_t NP, size_t NC, size_t NT_max, size_t NMP, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NYC, size_t NXC, size_t NDU, size_t NUI, size_t NH,
    size_t NCL, size_t NCLP, size_t NM, typename Held, typename Point = NoPoint, typename Delay = NoDelay>
[[nodiscard]] constexpr auto mpc_measured(
    const StateSpace<NX, NU, NY, T, NW, NV>&           sys,
    T                                                  Ts,
    const MPCStageCost<NU, NY, T>&                     weights,
    const MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL>& constraints,
    const MPCTerminalChoice<NY, T>&                    terminal,
    const damp::optional<size_t>&                      budget,
    const damp::array<size_t, NUI>&                    integers,
    const damp::array<size_t, NH>&                     holds,
    const MPCCoupling<NCL, NCLP, NU, NY, T>&           coupling,
    const MeasuredDisturbance<NX, NM, T>&              measured,
    const Held&                                        held,
    const Point&                                       point = Point{},
    const Delay&                                       delay = Delay{}
) {
    constexpr size_t   NXL = NX + (input_delay_states<Delay> * NU); // the plant, then the delay states
    constexpr size_t   NID = input_delay_states<Delay>;
    constexpr MpcShape S{
        .nx = NX,
        .nu = NU,
        .ny = NY,
        .np = NP,
        .nc = NC,
        .nz = reference_outputs<Held, NY>,
        .nm = NM,
        .nmp = NMP,
        .nid = NID, // the runtime holds the delay states
        .ndu = NDU,
        .nyc = NYC,
        .nxc = NXC,
        .ncl = NCL,
        .nclp = NCLP,
        .nui = NUI,
        .nh = NH,
        .nt_max = NT_max,
        .parts = part_if(point_outputs<Point> > 0, Holds::point),
    };
    using Law = MPCArtifacts<S, T>;
    using Target = decltype(target_at<NID>(damp::declval<held_target_t<Held, NX, NU, NY, NW, Delay, NM, T>>(), point, held_map_of<NY, T>(held)));
    using Result = MPCResult<Law, NoEstimator, Target>;
    const auto m = sampled_model(sys, Ts, D, delay);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    //! d on the plant's states, ZOH'd with a continuous one; none on the delay states
    const auto Bd = measured_channel<D>(sys, Ts, measured, delay);
    if (!Bd) {
        return refused<Result>(DesignStatus::non_finite_model); // a non-finite B_d
    }
    Result     out{};
    const auto cost = mpc_continuous_cost<D>(sys, measured.Bd, Ts, input_delays_of<NU>(delay, Ts));
    const auto map = held_map_of<NY, T>(held);
    // on the QP's model, sampled once
    out.target = target_at<NID>(held_target<D>(sys, Ts, held, delay, *Bd, &m), point, map);
    // about a point, on the deviations
    out.mpc = mpc_impl<S>(
        m.law, *Bd, Matrix<NY, NM, T>{}, weights, constraints_about<NXL, NID>(constraints, coupling, point), terminal, budget, integers, holds, coupling, cost,
        steady_state_of_outputs<NXL, NU>(out.target.target_y_ref, map), steady_state_on_law<NXL, NU, NMP>(out.target.target_d)
    );
    out = set_status(out, first_failure(out.mpc.status, out.target.status, in_output_order<NY>(held) ? DesignStatus::ok : DesignStatus::bad_index_lists));
    place_at_point<NID>(out, point, map, constraints.limits);
    return with_mpc_limits(out, Bounds<0, T>{});
}

/**
 * @brief The MPC through an estimator: the filter of @p filter (a KalmanNoise, ObserverPoles'
 *        PlacedPoles or an ObserverGain's gain: design::observer's with the same options,
 *        filter_design), the QP on the law's model and every output with the disturbance
 *        channel, and the target of design::detail::steady_state_target: under the disturbance model,
 *        holding the outputs it lists, else on the outputs a TrackedOutputs @p held lists, else a
 *        regulator's. A @p measured disturbance (NM > 0) is the filter's known input after u, and
 *        the QP's and the target's channels after the estimated ones: [d̂; d], so d̂ estimates
 *        what d does not account for. A tick takes d over the horizon on NMP inputs (a
 *        DisturbancePreview: every one; 0: none). d̂ runs within @p disturbance_limits (a DisturbanceLimits;
 *        Absent for none).
 */
template<
    Domain D, size_t NP, size_t NC, size_t NT_max, size_t NMP, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Filter, typename Spec,
    typename Held, size_t NYC, size_t NXC, size_t NDU, size_t NUI, size_t NH, size_t NCL, size_t NCLP, size_t NM,
    typename Point = NoPoint, typename Delay = NoDelay, typename DisturbanceBox = Absent, typename Start = Absent>
[[nodiscard]] constexpr auto mpc_estimated_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&           sys,
    T                                                  Ts,
    const MPCStageCost<NU, NY, T>&                     weights,
    const MPCConstraintSet<NU, NXC, NYC, T, NDU, NCL>& constraints,
    const MPCTerminalChoice<NY, T>&                    terminal,
    const damp::optional<size_t>&                      budget,
    const damp::array<size_t, NUI>&                    integers,
    const damp::array<size_t, NH>&                     holds,
    const MPCCoupling<NCL, NCLP, NU, NY, T>&           coupling,
    const Filter&                                      filter,
    const Spec&                                        spec,
    const Held&                                        held,
    const MeasuredDisturbance<NX, NM, T>&              measured,
    const Point&                                       point = Point{},
    const Delay&                                       delay = Delay{},
    const DisturbanceBox&                              disturbance_limits = DisturbanceBox{},
    const Start&                                       start = Start{}
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>; // the disturbance model's, its walk checked by check_disturbance
    constexpr size_t NID = input_delay_states<Delay>;
    constexpr size_t NXL = NX + (NID * NU); // the QP's: the plant, then the input's delay states (the filter's has the late readings' after them)
    const auto&      in = input_delay_of(delay);
    constexpr bool   kLate = !damp::is_same_v<damp::remove_cvref_t<decltype(in)>, Delay>; // a late reading: its delay states are the filter's alone
    const auto       m = sampled_model(sys, Ts, D, in);                                   // the QP's model
    //! The filter's and the target's model, sampled once for both: the QP's, unless a late reading's
    //! delay states set it apart
    const auto mf = [&] {
        if constexpr (kLate) {
            return sampled_model(sys, Ts, D, delay);
        } else {
            return m;
        }
    }();
    const auto on_filter = model_channels(spec, sys, mf, Ts, delay); // the disturbance model's channels on it, worked out once for both
    const auto Bm = measured_channel<D>(sys, Ts, measured, delay);   // on the filter's model
    const auto kf =                                                  // its readings and inputs absolute about a point
        with_start(filter_at<NID>(with_measured_inputs(filter_design<D>(sys, Ts, filter, spec, delay, &mf, &on_filter), Bm), point), start);
    const auto aim = target_spec_of(spec, held);
    const auto share = offset_free_share<NY, T>(aim, Absent{}, spec); // the tracked outputs d̂ corrects
    const auto map = held_map_of<NY, T>(aim);
    using Aim = damp::remove_cvref_t<decltype(aim)>;
    using Target = decltype(target_at<NID>(damp::declval<held_target_t<Aim, NX, NU, NY, NW, Delay, NM, T>>(), point, map));
    constexpr MpcShape S{
        .nx = NX,
        .nu = NU,
        .ny = NY,
        .np = NP,
        .nc = NC,
        .nz = reference_outputs<Aim, NY>,
        .nd = ND,
        .nm = NM,
        .nmp = NMP,
        .nid = NID, // the filter carries the delay states
        .ndu = NDU,
        .nyc = NYC,
        .nxc = NXC,
        .ncl = NCL,
        .nclp = NCLP,
        .nui = NUI,
        .nh = NH,
        .nt_max = NT_max,
        .parts = part_if(point_outputs<Point> > 0, Holds::point),
    };
    using Law = MPCArtifacts<S, T>;
    using Result = MPCResult<Law, damp::remove_cvref_t<decltype(kf)>, Target>;
    Result out{.observer = kf};
    if (m.status != DesignStatus::ok || !Bm) {
        return set_status(out, first_failure(kf.status, m.status, Bm ? DesignStatus::ok : DesignStatus::non_finite_model)); // a delay refused, a non-finite B_d
    }
    //! The disturbance model's channels on the QP's model: the filter's without a late reading
    const auto channels = [&] {
        if constexpr (kLate) {
            return disturbance_channels(spec, sys, m.law, Ts);
        } else {
            return on_filter.given;
        }
    }();
    //! The QP predicts and weighs every output of the law's model (and bounds the ones an OutputLimits lists), the estimate riding B_d and C_d, then the measured d riding its channel
    const auto         cost = mpc_continuous_cost<D>(sys, side_by_side(channels.Bd_c, measured.Bd), Ts, input_delays_of<NU>(in, Ts));
    const auto         about = constraints_about<NXL, NID>(constraints, coupling, point); // about a point, on the deviations
    Matrix<NXL, ND, T> Bd{};
    if constexpr (ND > 0) {
        Bd = mat::block<NXL, ND>(channels.Bd, 0, 0);
    }
    //! On the filter's model: under d̂ with a disturbance model, and d; a late reading's delay states hold the steady output
    out.target = target_at<NID>(held_target<D>(sys, Ts, aim, delay, *Bm, &mf, share.corrected, &on_filter), point, map);
    const auto steady_y = steady_state_of_outputs<NXL, NU>(out.target.target_y_ref, map);
    const auto steady_d = steady_state_on_law<NXL, NU, NMP>(out.target.target_d);
    if constexpr (NM == 0) {
        out.mpc = mpc_impl<S>(m.law, Bd, channels.Cd, weights, about, terminal, budget, integers, holds, coupling, cost, steady_y, steady_d);
    } else {
        const Matrix<NXL, NM, T> Bm_law = mat::block<NXL, NM>(*Bm, 0, 0); // the law's model: before the late readings' delay states
        out.mpc = mpc_impl<S>(m.law, side_by_side(Bd, Bm_law), side_by_side(channels.Cd, Matrix<NY, NM, T>{}), weights, about, terminal, budget, integers, holds, coupling, cost, steady_y, steady_d);
    }
    out = set_status(out, first_failure(kf.status, share.status, out.target.status, out.mpc.status, in_output_order<NY>(aim) ? DesignStatus::ok : DesignStatus::bad_index_lists));
    place_at_point<NID>(out, point, map, constraints.limits);
    return with_mpc_limits(out, disturbance_limits_of<ND, T>(disturbance_limits));
}

/**
 * @brief design::mpc in the plant's time domain (@p D plant) or sampled at @p Ts, once the options
 *        pass check_mpc_options: the options sorted by kind, the QP's room for terminal rows the
 *        InvariantSet's (none without one), about the operating point @p point (point_of's: an
 *        OperatingPoint, or NoPoint).
 */
template<Domain D, size_t NP, size_t NC, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Point, typename... Opts>
[[nodiscard]] constexpr auto mpc_with(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const MPCStageCost<NU, NY, T>& weights, const Point& point, const Opts&... opts) {
    constexpr bool kEstimated = mpc_estimated<Opts...>;
    constexpr bool kKalman = option_count<kind::KalmanNoise, Opts...> > 0; // a Kalman filter reads a disturbance model's walk
    constexpr bool kModelFits = check_delays<D, Opts...>() && check_filtered<kEstimated ? LawFilter::held : LawFilter::none, Opts...>()
                             && check_disturbance<NX, NU, NY, T, NW, NV, kKalman ? Walk::read : Walk::unread, Opts...>();
    using FilterOption = option_t<kind::ObserverGain, option_t<kind::ObserverPoles, Absent, Opts...>, Opts...>;
    constexpr bool   kFilterCount = filter_spec_sized<FilterOption, NX, NU, NY, NW, Opts...>; // ObserverPoles' count, an ObserverGain's size
    constexpr size_t NT_max = terminal_rows<Opts...>;
    const auto       constraints = constraint_set<NU, T>(opts...);
    const auto       terminal = terminal_choice(weights.Qy, opts...);
    const auto       budget = qp_budget_of(opts...);
    const auto       integers = integer_inputs_of(opts...);
    const auto       holds = hold_steps_of<NC>(opts...);
    const auto       coupling = coupling_of<NP, NC, NU, NY, T>(opts...);
    const auto       held = option<kind::TrackedOutputs>(Absent{}, opts...); // none: a regulator
    const auto       measured = measured_of<NX, T>(opts...);
    constexpr size_t NMP = (option_count<kind::DisturbancePreview, Opts...> > 0) ? damp::remove_cvref_t<decltype(measured)>::inputs : 0; // d over the horizon
    const auto       disturbance_limits = option<kind::DisturbanceLimits>(Absent{}, opts...);                                            // the filter's d̂, sized by its disturbance model
    if constexpr (!kModelFits || !kFilterCount) {
        if constexpr (kModelFits) {
            static_cast<void>(check_filter_spec_size<FilterOption, NX, NU, NY, NW, Opts...>());
        }
        static_cast<void>(point);
        return mpc_measured<D, NP, NC, NT_max, NMP>(sys, Ts, weights, constraints, terminal, budget, integers, holds, coupling, measured, held); // the message says why: nothing further
    } else if constexpr (kEstimated) {
        return mpc_estimated_design<D, NP, NC, NT_max, NMP>(
            noise_model(sys), Ts, weights, constraints, terminal, budget, integers, holds, coupling, filter_spec_of<NX, NU, NY, T, NW, NV>(opts...),
            option<kind::Disturbance>(Absent{}, opts...), held, measured, point, delays_of(opts...), disturbance_limits, option<kind::InitialEstimate>(Absent{}, opts...)
        );
    } else {
        static_assert(
            option_count<kind::InitialEstimate, Opts...> == 0,
            "InitialEstimate starts the MPC's filter, which a filter spec (KalmanNoise, ObserverPoles or ObserverGain) gives: an MPC on the measured state estimates nothing."
        );
        static_cast<void>(disturbance_limits_of<0, T>(disturbance_limits)); // none without a disturbance model: one given does not compile
        return mpc_measured<D, NP, NC, NT_max, NMP>(
            sys, Ts, weights, constraints, terminal, budget, integers, holds, coupling, measured, held, point, option<kind::InputDelay>(NoDelay{}, opts...)
        );
    }
}

/** @brief The kinds design::mpc's spec takes: an MPCCost or an MPCBrysonWeights, by its type. */
using mpc_spec = spec_set<kind::MPCCost>;

/** @brief MPCBrysonWeights sized to the plant: a tolerance per output and per input. A compile error otherwise, the sizes its template arguments. */
template<size_t kOutputs, size_t kInputs, size_t kOutputsGiven, size_t kInputsGiven>
consteval bool mpc_bryson_size() {
    static_assert(kOutputsGiven == kOutputs, "MPCBrysonWeights::y_max lists one tolerance per output of the plant (the comparison: the entries given == the plant's outputs).");
    static_assert(
        kInputsGiven == kInputs,
        "MPCBrysonWeights::u_max and du_max list one tolerance per input of the plant, and at least one of the two is given on a plant of several inputs "
        "(the comparison: the entries given == the plant's inputs)."
    );
    return kOutputsGiven == kOutputs && kInputsGiven == kInputs;
}

/**
 * @brief design::mpc's two forms, once the cost in its slot is read: an MPCCost whose weights fit
 *        the plant, sized and in its scalar (stage_cost_of), or the one an MPCBrysonWeights stands
 *        for (mpc_tolerance_cost). Anything else there, bare braces included, does not compile
 *        (mpc_spec), nor does a weight or a tolerance list of another size.
 */
template<Domain D, size_t NP, size_t NC, PlantModel P, typename Cost, typename... Opts>
[[nodiscard]] constexpr auto mpc_spec_of(const P& plant, plant_scalar_t<P> Ts, const Cost& cost, const Opts&... opts) {
    using T = plant_scalar_t<P>;
    constexpr size_t NU = plant_inputs<P>;
    constexpr size_t NY = plant_outputs<P>;
    check_mpc_options<NP, NC, NU, NY, Opts...>();
    const auto& sys = plant_of(plant);
    const auto  point = [&] {
        if constexpr (check_point<P, Opts...>()) {
            return point_of(plant, opts...);
        } else {
            return NoPoint{}; // the message says why: no point, no second error
        }
    }();
    const auto refuse_model = [&](auto out) {
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            return refused<decltype(out)>(model); // a linearization that failed: refused as any failed design
        }
        return out;
    };
    if constexpr (!mpc_spec::check<Cost>()) {
        static_cast<void>(cost);
        return refuse_model(mpc_with<D, NP, NC>(sys, Ts, MPCStageCost<NU, NY, T>{}, point, opts...)); // the message says why: the default cost, no second error
    } else if constexpr (is_mpc_bryson<Cost>) {
        if constexpr (mpc_bryson_size<NY, NU, Cost::outputs, Cost::inputs>()) {
            const auto weights = mpc_tolerance_cost<T>(cost);
            auto       out = mpc_with<D, NP, NC>(sys, Ts, with_slack_weight(weights.cost, opts...), point, opts...);
            if (!weights.valid) {
                out = refused<decltype(out)>(DesignStatus::bad_weights); // a tolerance NaN, −∞, or not positive
            }
            return refuse_model(out);
        } else {
            return refuse_model(mpc_with<D, NP, NC>(sys, Ts, MPCStageCost<NU, NY, T>{}, point, opts...)); // the message says why
        }
    } else {
        constexpr bool kFits = mpc_cost_fits<Cost, NU, NY>;
        static_assert(
            kFits,
            "MPCCost weighs every output and input of the plant: .Qy NY x NY, .Rdu and .Ru NU x NU, each a Matrix, a floating-point scalar for one, or left out "
            "(Qy and Rdu the identity, Ru zero)."
        );
        if constexpr (kFits) {
            return refuse_model(mpc_with<D, NP, NC>(sys, Ts, with_slack_weight(stage_cost_of<NU, NY, T>(cost), opts...), point, opts...));
        } else {
            return refuse_model(mpc_with<D, NP, NC>(sys, Ts, MPCStageCost<NU, NY, T>{}, point, opts...)); // the message says why
        }
    }
}

} // namespace detail
} // namespace design
} // namespace damp
