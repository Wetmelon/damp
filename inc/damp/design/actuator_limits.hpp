// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file actuator_limits.hpp
 * @brief ActuatorLimits and ActuatorRateLimits, the limits on a law's command and on its move, trailing
 *        options of design::state_feedback, design::mpc and the SISO designs (ActuatorLimits of
 *        design::esc, design::pll and design::relay_test too); DisturbanceLimits, the limits on a
 *        disturbance estimate, of design::state_feedback, design::mpc, design::dob and
 *        design::classical_dob; and StateFeedbackLimits, the limits an LQ law takes at run time
 *
 * Both matrix design families read them the same way, actuator_limits_of<NU, T>(opts...) and
 * actuator_rate_limits_of<NU, T>(opts...): the box among the options on the plant's inputs in its
 * scalar, unbounded without one; the SISO designs read their one input's with
 * siso_actuator_limits_of and siso_actuator_rate_limits_of (design/detail/siso_actuator_limits.hpp). What
 * each does with it is the design's (ActuatorLimits, ActuatorRateLimits).
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::design {

/**
 * @struct ActuatorLimits
 * @brief Bounds the command u, per input.
 *
 * Left out, the inputs are unbounded. An end left out is unbounded too, as a Bounds' is. The
 * ends are written flat, one entry per input, and the braces give the count and the scalar:
 * `ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}` for one input,
 * `ActuatorLimits{.lower = {0.0, -1.0}, .upper = {40.0, 1.0}}` for two,
 * `ActuatorLimits{.upper = {40.0, 1.0}}` for two bounded above alone, inside a template on clang
 * too. Entries of mixed types (`{0, 1.5}`) name the type, `ActuatorLimits<2>{…}`, as a Matrix
 * literal's do. A count other than the design's inputs (one on a SISO law) does not compile.
 *
 * What each design does with them is on that design's page. The runtime's set_limits moves them (StateFeedbackLimits::actuator, MPCLimits::actuator, each SISO
 * family's limits().actuator, a PLL's loop_filter.limits().actuator, RelayLimits::actuator), and
 * back_calculate stays for a stage that clamps after the law. Every design refuses an end that is
 * NaN or ±Inf, or a lower end above its upper one, with DesignStatus::invalid_parameter, and
 * design::relay_test a box that clips a relay level.
 *
 * The other limits are options of their own: ActuatorRateLimits on the move, a DemandLimit on what
 * an LQ gain's outer terms ask of one state, an IntegralAction's on its integrators, and an MPC's
 * OutputLimits and StateLimits.
 *
 * @note Compare with MATLAB®'s mpc object's ManipulatedVariables Min/Max.
 */
template<size_t NU = 1, typename T = double>
struct ActuatorLimits {
    static constexpr size_t inputs = NU;      ///< The inputs it bounds
    using option_kind = kind::ActuatorLimits; ///< Its kind of design option
    // An end left out keeps its default first entry, which detail::end_left_out reads as unbounded.
    T lower[NU] = {damp::numeric_limits<T>::max()};  ///< The lowest command per input [units of u]; left out, unbounded
    T upper[NU] = {-damp::numeric_limits<T>::max()}; ///< The highest command per input [units of u]; left out, unbounded
};

/**
 * @struct ActuatorRateLimits
 * @brief Bounds how fast the command moves, per input, in the input's units per second.
 *
 * A rate, as the designs' weights and noise densities are continuous and a SlewLimiter's rates
 * are: `ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}}` lets one input move at most 20 a second
 * either way. Each runtime bounds one tick's move Δu = u_k − u_{k−1} by it over the tick's period,
 * Δu ∈ [lower, upper]·T_s on a fixed-rate tick and [lower, upper]·dt on a
 * PIDController::step(r, y, dt): at T_s = 0.01 s that example moves at most 0.2 a tick. It
 * deduces as ActuatorLimits does, and an end left out is unbounded over any period: an end at or past
 * max()/4, or one whose product with the period would reach it, stays unbounded, and no product
 * overflows.
 *
 * On a law's tick the command is clamped into u_prev + [lower, upper]·Ts and the ActuatorLimits,
 * u_prev being the law's last command, back_calculate's u_sat − u_ff or track's u, and the law's
 * memory holds against that clamp as against the ActuatorLimits'.
 *
 * Only a matrix design with one pays for it: an MPC's QP carries the 2·NC·NU rows on Δu, and an
 * LQ law the clamp and the record of u_prev, only with it. Left out, an MPC shapes its moves with
 * MPCCost::Rdu alone. One left unbounded keeps the rows and the clamp, for set_limits to move
 * at run time (StateFeedbackLimits::actuator_rate, MPCLimits::actuator_rate), in the same units per
 * second, which limits() reads back. A SISO law's runtime, a design's ::Dense, holds its move limit
 * always, unbounded without one, as it does its ActuatorLimits: two comparisons a tick, and the box and
 * u_prev in RAM (PIDLimits::actuator_rate, PRLimits::actuator_rate, …); a `constexpr` design's Law holds
 * it only with one, as a constant of the type, and its ::Tunable as a member. Every design refuses an end that is NaN or
 * ±Inf, or a lower end above its upper one, with DesignStatus::invalid_parameter, and so does
 * every set_limits.
 *
 * Where u_prev sits outside the ActuatorLimits (after a limit change), the two boxes do not meet and
 * the ActuatorLimits win: the command is their end nearest the move's box, as the MPC's clamp gives.
 * After construction and reset() u_prev is 0, as an MPC's held input is, until back_calculate
 * records another (a bumpless transfer).
 *
 * @note Compare with MATLAB®'s mpc object's ManipulatedVariables RateMin/RateMax, hard as they are
 *       by default. Those are per sample period: a RateMax of r there is r/T_s here.
 */
template<size_t NU = 1, typename T = double>
struct ActuatorRateLimits {
    static constexpr size_t inputs = NU;          ///< The inputs whose move it bounds
    using option_kind = kind::ActuatorRateLimits; ///< Its kind of design option
    // A tick's move is the rate times the period, detail::move_bound; a SISO law's clamp is
    // detail::SisoCommand. An end left out keeps its default first entry, which
    // detail::end_left_out reads as unbounded.
    T lower[NU] = {damp::numeric_limits<T>::max()};  ///< The lowest rate per input [units of u/s]; left out, unbounded
    T upper[NU] = {-damp::numeric_limits<T>::max()}; ///< The highest rate per input [units of u/s]; left out, unbounded
};

/**
 * @struct DisturbanceLimits
 * @brief Bounds the disturbance estimate d̂, per disturbance state, in d's units.
 *
 * Each update clamps d̂ into them, so a load past them (a wall the plant is held against, a sensor
 * fault, a bad model) does not wind d̂ up, nor the target or the compensation with it, the way an
 * integrator's limits keep ξ in. Not part of the tuning: the filter's or the observer's gain is the
 * same with or without them, so they are an option. The ends are written flat, one entry per
 * disturbance state, as an ActuatorLimits' are per input:
 * `DisturbanceLimits{.lower = {-2.0}, .upper = {2.0}}` for one.
 *
 * Left out, d̂ is unbounded. A `constexpr` LQ or MPC design's Law and its ::Tunable then hold no
 * box and no clamp, and set_limits refuses to add one; the dense runtime, `Law<kRes, T>::Dense`,
 * holds one, unbounded, for set_limits to move (StateFeedbackLimits::disturbance,
 * MPCLimits::disturbance). An LQ or MPC design without a disturbance model does not compile with
 * one, nor does any design with a count other than its disturbance states (one on a DOB), and
 * every design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with
 * DesignStatus::invalid_parameter. A DOB holds its box at run time, DOBLimits::disturbance, which
 * limits() reads and set_limits() moves.
 */
template<size_t ND = 1, typename T = double>
struct DisturbanceLimits {
    static constexpr size_t disturbances = ND;   ///< The disturbance states it bounds
    using option_kind = kind::DisturbanceLimits; ///< Its kind of design option
    // An end left out keeps its default first entry, which detail::end_left_out reads as unbounded.
    T lower[ND] = {damp::numeric_limits<T>::max()};  ///< The lowest estimate per disturbance state [units of d]; left out, unbounded
    T upper[ND] = {-damp::numeric_limits<T>::max()}; ///< The highest estimate per disturbance state [units of d]; left out, unbounded
};

/**
 * @brief The limits an LQ law takes at run time: u, its move, the integrators ξ, what the outer
 *        terms ask of a state and the disturbance estimate d̂, in physical units. A field left out
 *        is unbounded (the demand limit off), and one the law does not have is empty.
 *
 * The gain, the filter and the target stay as designed. `auto l = law.limits(); l.actuator.upper(0)
 * = …; law.set_limits(l);` changes one, as on an MPC (MPCLimits, whose fields start and end the
 * same way); `l.demand = design::DemandLimit{…}` sets the demand limit, and `l.demand = {}` turns it off.
 * A design's result holds the limits its law starts with in the same struct
 * (StateFeedbackResult::limits).
 *
 * @tparam NX  Plant states (the demand limit's terms: these, then the integrators)
 * @tparam NI  Integrators (0: none, integral empty)
 * @tparam ND  Disturbance states of the filter (0: none, disturbance empty)
 * @tparam NDU Inputs with a move limit: NU with an ActuatorRateLimits among the design's options (0: none, actuator_rate empty)
 */
template<size_t NX, size_t NU, typename T = double, size_t NI = 0, size_t ND = 0, size_t NDU = 0>
struct StateFeedbackLimits {
    Bounds<NU, T>                   actuator{};      ///< Limits on the command (ActuatorLimits)
    Bounds<NDU, T>                  actuator_rate{}; ///< Limits on the command's rate, per second (ActuatorRateLimits; NDU > 0)
    Bounds<NI, T>                   integral{};      ///< Limits on the integrators ξ (IntegralAction::limits; NI > 0)
    detail::DemandTerms<NX + NI, T> demand{};        ///< A limit on what the outer terms ask of one state (a DemandLimit; default off)
    Bounds<ND, T>                   disturbance{};   ///< Limits on the disturbance estimate d̂, in d's units (DisturbanceLimits; ND > 0)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr StateFeedbackLimits<NX, NU, U, NI, ND, NDU> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief Whether a limit option's end was left out: its first entry still holds its default, the
 *        other end's unbounded value (+max() on a lower end, −max() on an upper one), which no
 *        end of its own takes.
 *
 * The ends are C arrays, so that braces give their count, and a C array left out cannot start at
 * ∓max() for every count: its first entry carries the mark and the rest are zeros. A NaN entry is
 * not the mark, so the design still refuses it.
 */
template<typename U>
[[nodiscard]] constexpr bool end_left_out(U first, U mark) {
    if constexpr (damp::floating_point<U>) {
        if (!damp::isfinite(first)) {
            return false; // a NaN end is given: the design refuses it
        }
    }
    return first == mark;
}

/** @brief The box of a limit option's @p lower and @p upper vector ends (OutputLimits, StateLimits), in the scalar `T`: Bounds::as, so an unbounded end stays one. */
template<typename T, size_t N, typename U>
[[nodiscard]] constexpr Bounds<N, T> box_of(const ColVec<N, U>& lower, const ColVec<N, U>& upper) {
    return Bounds<N, U>{.lower = lower, .upper = upper}.template as<T>();
}

/** @brief The box of an actuator limit's @p lower and @p upper ends, in the scalar `T`: an end left out is unbounded, and Bounds::as keeps an unbounded end one. */
template<typename T, size_t N, typename U>
[[nodiscard]] constexpr Bounds<N, T> box_of(const U (&lower)[N], const U (&upper)[N]) {
    using S = damp::conditional_t<damp::floating_point<U>, U, T>; // integer ends read as T
    const bool   has_lower = !end_left_out(lower[0], damp::numeric_limits<U>::max());
    const bool   has_upper = !end_left_out(upper[0], -damp::numeric_limits<U>::max());
    Bounds<N, S> box{}; // unbounded
    for (size_t i = 0; i < N; ++i) {
        if (has_lower) {
            box.lower(i) = static_cast<S>(lower[i]);
        }
        if (has_upper) {
            box.upper(i) = static_cast<S>(upper[i]);
        }
    }
    return box.template as<T>();
}

/** @brief The box of the option of the kind @p Kind among @p opts, on the plant's NU inputs in its scalar @p T (none: unbounded). */
template<typename Kind, size_t NU, typename T, typename Fallback, typename... Opts>
[[nodiscard]] constexpr Bounds<NU, T> actuator_box_of(const Opts&... opts) {
    using Given = option_t<Kind, Fallback, Opts...>;
    if constexpr (Given::inputs != NU) {
        static_assert(
            Given::inputs == NU,
            "ActuatorLimits and ActuatorRateLimits bound each input of the plant: one entry per input in each end given, .upper = {a, b} for two."
        );
        return Bounds<NU, T>{};
    } else {
        const auto o = option<Kind>(Fallback{}, opts...);
        return box_of<T>(o.lower, o.upper);
    }
}

/** @brief The ActuatorLimits among @p opts on the plant's NU inputs, in its scalar @p T (none: unbounded). */
template<size_t NU, typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<NU, T> actuator_limits_of(const Opts&... opts) {
    return actuator_box_of<kind::ActuatorLimits, NU, T, ActuatorLimits<NU, T>>(opts...);
}

/**
 * @brief The box of a DisturbanceLimits @p given (anything else: none) on a model's @p ND
 *        disturbance states, in the scalar `T`: unbounded without one; one on a design without a
 *        disturbance model, or of another count, does not compile
 */
template<size_t ND, typename T, typename Given>
[[nodiscard]] constexpr Bounds<ND, T> disturbance_limits_of(const Given& given) {
    if constexpr (!OptionOf<Given, kind::DisturbanceLimits>) {
        static_cast<void>(given);
        return Bounds<ND, T>{};
    } else {
        static_assert(ND > 0, "DisturbanceLimits bounds a disturbance model's estimate d̂: the design takes it with an InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance.");
        static_assert(ND == 0 || Given::disturbances == ND, "DisturbanceLimits bounds each disturbance state: one entry per column of the disturbance model at each end given, .upper = {a, b} for two.");
        if constexpr (ND > 0 && Given::disturbances == ND) {
            return box_of<T>(given.lower, given.upper);
        } else {
            return Bounds<ND, T>{};
        }
    }
}

/** @brief Inputs with a move limit among `opts`: NU with an ActuatorRateLimits, else 0. */
template<size_t NU, typename... Opts>
inline constexpr size_t rate_limited_inputs = (option_count<kind::ActuatorRateLimits, Opts...> > 0) ? NU : 0;

/** @brief The ActuatorRateLimits among @p opts on the plant's NU inputs, in its scalar @p T (none: unbounded). */
template<size_t NU, typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<NU, T> actuator_rate_limits_of(const Opts&... opts) {
    return actuator_box_of<kind::ActuatorRateLimits, NU, T, ActuatorRateLimits<NU, T>>(opts...);
}

} // namespace detail

} // namespace damp::design
