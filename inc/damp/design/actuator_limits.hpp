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
 *        disturbance estimate, of design::state_feedback, design::mpc, design::innovation_dob and
 *        design::dob; and the limits a law takes at run time, CommandLimits (a SISO law's) and
 *        StateFeedbackLimits (an LQ law's)
 *
 * Both matrix design families read them the same way, actuator_limits_of<NU, T>(opts...) and
 * actuator_rate_limits_of<NU, T>(opts...): the box among the options on the plant's inputs in its
 * scalar, unbounded without one; the SISO designs read their one input's with
 * siso_actuator_limits_of and siso_actuator_rate_limits_of (design/detail/siso_actuator_limits.hpp). What
 * each does with it is the design's (ActuatorLimits, ActuatorRateLimits).
 */

#include "damp/backend.hpp"
#include "damp/controllers/lq_shape.hpp" // IWYU pragma: export (StateFeedbackLimits<LqShape{…}, T>)
#include "damp/design/detail/field.hpp"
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
 * Without this option the inputs are unbounded, and an end left out is unbounded too. Write each
 * end as a number for one input, or as a flat brace list with one entry per input. The ends give the
 * input count and the scalar type: `ActuatorLimits{.lower = -12.0, .upper = 12.0}` for one input,
 * `ActuatorLimits{.lower = {0.0, -1.0}, .upper = {40.0, 1.0}}` for two, or
 * `ActuatorLimits{.upper = {40.0, 1.0}}` for two bounded above alone. Entries of mixed types (such
 * as `{0, 1.5}`) need the count named, `ActuatorLimits<2>{...}`. A count other than the design's
 * inputs (1 on a SISO law) does not compile.
 *
 * @code
 * // A heater: the command, a duty cycle, stays in [0, 1]
 * constexpr double kTs = 1.0; // [s]
 * constexpr auto kHeat = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
 *                                    design::ActuatorLimits{.lower = 0.0, .upper = 1.0});
 * static constinit Law<kHeat, float>::Tunable heater; // ::Tunable holds its limits as members
 *
 * float heater_tick(float r, float y) {
 *     return heater.step(r, y); // inside [0, 1], the integral held against the clamp
 * }
 * bool derate() { // at run time, a weaker supply: at most 80 %
 *     auto lim = heater.limits();
 *     lim.actuator.upper[0] = 0.8f;
 *     return heater.set_limits(lim); // false, and nothing changed, for a box that is not one
 * }
 * @endcode
 *
 * How a design applies the limits is on that design's page: an LQ law or a PID clamps its command,
 * and an MPC's QP constrains it. `set_limits()` changes them at run time
 * (`StateFeedbackLimits::actuator`, `MPCLimits::actuator`, `limits().actuator` of each SISO law,
 * `RelayLimits::actuator`). Use `back_calculate()` to report a stage that clamps after the law.
 * Every design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with
 * `DesignStatus::invalid_parameter`. `design::relay_test` also refuses limits that clip a relay
 * level.
 *
 * The other limits are options of their own: `ActuatorRateLimits` for the command's rate,
 * `DemandLimit` for what an LQ gain's outer terms ask of one state, `IntegralAction::limits` for LQ
 * integrators, and `OutputLimits` and `StateLimits` for an MPC.
 *
 * @note Compare with MATLAB®'s mpc object's ManipulatedVariables Min/Max.
 */
template<size_t NU = 1, typename T = double>
struct ActuatorLimits {
    static constexpr size_t inputs = NU;      ///< Number of bounded inputs
    using option_kind = kind::ActuatorLimits; ///< Design option kind
    // An end left out keeps its default first entry, which detail::end_left_out reads as unbounded.
    detail::ListField<NU, T> lower = {damp::numeric_limits<T>::max()};  ///< Lowest command per input [units of u]; left out, unbounded
    detail::ListField<NU, T> upper = {-damp::numeric_limits<T>::max()}; ///< Highest command per input [units of u]; left out, unbounded
};

// From the ends, each a braced list, a number for one entry, or `{}` for zeros (detail/field.hpp): the
// count, and the scalar both ends convert to.
template<size_t N, typename SL = double, detail::LimitEnd<N> U = detail::NotGiven>
ActuatorLimits(const SL (&)[N], U = {}) -> ActuatorLimits<N, detail::end_scalar_t<SL, U>>;
template<size_t N, detail::LimitEnd<N> L = detail::NotGiven, typename SU = double>
ActuatorLimits(L, const SU (&)[N]) -> ActuatorLimits<N, detail::end_scalar_t<SU, L>>;
template<size_t N, typename SL = double, typename SU = SL>
ActuatorLimits(const SL (&)[N], const SU (&)[N]) -> ActuatorLimits<N, damp::common_type_t<SL, SU>>;
template<detail::FieldNumber L, detail::LimitEnd<1> U = detail::NotGiven>
ActuatorLimits(L, U = {}) -> ActuatorLimits<1, detail::end_scalar_t<detail::field_scalar_t<L>, U>>;

/**
 * @struct ActuatorRateLimits
 * @brief Bounds how fast the command moves, its slew rate, per input, in the input's units per second.
 *
 * The limit is a rate in continuous time, as the designs' weights and noise densities are and as a
 * `SlewLimiter`'s rates are: `ActuatorRateLimits{.lower = -20.0, .upper = 20.0}` lets one input
 * move at most 20 units per second either way. Each tick bounds its move
 * @f$\Delta u = u_k - u_{k-1}@f$ to @f$[\text{lower}, \text{upper}] \cdot T_s@f$, or to the limits
 * times `dt` on a `PIDController::step(r, y, dt)`. At `Ts = 0.01 s` the example moves at most 0.2
 * per tick.
 *
 * @code
 * // A heater whose duty cycle moves at most 0.05 per second either way, inside [0, 1]
 * constexpr double kTs = 1.0; // [s]
 * constexpr auto kHeat = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
 *                                    design::ActuatorLimits{.lower = 0.0, .upper = 1.0},
 *                                    design::ActuatorRateLimits{.lower = -0.05, .upper = 0.05});
 * static constinit Law<kHeat, float> heater;
 * float heater_tick(float r, float y) {
 *     return heater.step(r, y); // within 0.05 of the last command, and inside [0, 1]
 * }
 * @endcode
 *
 * The input count and the scalar come from the ends, as for `ActuatorLimits`. An end left out is
 * unbounded over any period. So is an end at or past `max()/4`, or one whose product with the
 * period would reach it, and no product overflows.
 *
 * On a law's tick, the command is clamped into both `u_prev + [lower, upper] * Ts` and the
 * `ActuatorLimits`. Here `u_prev` is the law's last command, the `u_sat - u_ff` given to
 * `back_calculate()`, or the `u` given to `track()`. The law's memory holds against that clamp as
 * it does against the `ActuatorLimits`.
 *
 * A matrix design pays for this limit only when you give it. An MPC's QP then carries the
 * `NC * NU` rows on Δu, and an LQ law the clamp and the record of `u_prev`. Without it, an MPC
 * shapes its moves with `MPCCost::Rdu` alone. A limit given but left unbounded keeps the rows and
 * the clamp, so that `set_limits()` can change it at run time
 * (`StateFeedbackLimits::actuator_rate`, `MPCLimits::actuator_rate`), in the same units per second.
 *
 * A SISO law's `::Dense` runtime always holds a move limit, unbounded without one
 * (`PIDLimits::actuator_rate`, `PRLimits::actuator_rate`, and so on). It costs two comparisons a
 * tick, and RAM for the box and `u_prev`. The `Law` of a `constexpr` design holds one only when
 * given, as a constant of the type, and its `::Tunable` as a member.
 *
 * Every design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with
 * `DesignStatus::invalid_parameter`. `set_limits()` refuses the same.
 *
 * If `u_prev` lies outside the `ActuatorLimits` (after a limit change), the two boxes may not
 * overlap. The `ActuatorLimits` then win: the command is their end nearest to the move's box. After
 * construction and `reset()`, `u_prev` is 0. For a bumpless transfer, record another with
 * `back_calculate()`.
 *
 * @note Compare with MATLAB®'s mpc object's ManipulatedVariables RateMin/RateMax, which are hard
 *       by default and expressed per sample period: a RateMax of r there equals r / Ts here.
 */
template<size_t NU = 1, typename T = double>
struct ActuatorRateLimits {
    static constexpr size_t inputs = NU;          ///< Number of rate-limited inputs
    using option_kind = kind::ActuatorRateLimits; ///< Design option kind
    // A tick's move is the rate times the period, detail::move_bound; a SISO law's clamp is
    // detail::SisoCommand. An end left out keeps its default first entry, which
    // detail::end_left_out reads as unbounded.
    detail::ListField<NU, T> lower = {damp::numeric_limits<T>::max()};  ///< Lowest rate per input [units of u/s]; left out, unbounded
    detail::ListField<NU, T> upper = {-damp::numeric_limits<T>::max()}; ///< Highest rate per input [units of u/s]; left out, unbounded
};

// From the ends, each a braced list, a number for one entry, or `{}` for zeros (detail/field.hpp): the
// count, and the scalar both ends convert to.
template<size_t N, typename SL = double, detail::LimitEnd<N> U = detail::NotGiven>
ActuatorRateLimits(const SL (&)[N], U = {}) -> ActuatorRateLimits<N, detail::end_scalar_t<SL, U>>;
template<size_t N, detail::LimitEnd<N> L = detail::NotGiven, typename SU = double>
ActuatorRateLimits(L, const SU (&)[N]) -> ActuatorRateLimits<N, detail::end_scalar_t<SU, L>>;
template<size_t N, typename SL = double, typename SU = SL>
ActuatorRateLimits(const SL (&)[N], const SU (&)[N]) -> ActuatorRateLimits<N, damp::common_type_t<SL, SU>>;
template<detail::FieldNumber L, detail::LimitEnd<1> U = detail::NotGiven>
ActuatorRateLimits(L, U = {}) -> ActuatorRateLimits<1, detail::end_scalar_t<detail::field_scalar_t<L>, U>>;

/**
 * @struct DisturbanceLimits
 * @brief Bounds the disturbance estimate d̂, per disturbance state, in d's units.
 *
 * Each update clamps `d̂` into these limits. A load past them (a wall the plant is held against, a
 * sensor fault, a bad model) then does not wind up `d̂`, nor the target or the compensation that
 * uses it, as an integrator's limits keep `ξ` from winding up. The limits are an option and not
 * part of the tuning, because the filter's or the observer's gain is the same with or without them.
 * Write each end as a number for one disturbance state, or as a flat brace list with one entry per
 * state, as in `ActuatorLimits`: `DisturbanceLimits{.lower = -2.0, .upper = 2.0}` for one.
 *
 * Without this option `d̂` is unbounded. The `Law` and the `::Tunable` of a `constexpr` LQ, MPC,
 * MHE, or filter design then hold no box and no clamp, and `set_limits()` refuses to add one. The
 * dense runtime, `Law<kRes, T>::Dense`, always holds a box, unbounded at first, that `set_limits()`
 * can change (`StateFeedbackLimits::disturbance`, `MPCLimits::disturbance`, `MHELimits::disturbance`,
 * `ObserverLimits::disturbance`). On a filter (`design::kalman`, `design::observer`) both its
 * runtimes clamp: `FixedGainObserver` and the recursive `KalmanFilter`, whose covariance the clamp
 * leaves as it is.
 * A DOB and an InnovationDOB hold their box at run time in `DOBLimits::disturbance`, which `limits()`
 * reads and `set_limits()` changes.
 *
 * An LQ, MPC, MHE, or filter design without a disturbance model does not compile with this option, and
 * neither does a design with a count other than its disturbance states (1 on a DOB or an InnovationDOB). Every design
 * refuses an end that is NaN or ±Inf, or a lower end above its upper one, with
 * `DesignStatus::invalid_parameter`.
 */
template<size_t ND = 1, typename T = double>
struct DisturbanceLimits {
    static constexpr size_t disturbances = ND;   ///< Number of bounded disturbance states
    using option_kind = kind::DisturbanceLimits; ///< Design option kind
    // An end left out keeps its default first entry, which detail::end_left_out reads as unbounded.
    detail::ListField<ND, T> lower = {damp::numeric_limits<T>::max()};  ///< Lowest estimate per disturbance state [units of d]; left out, unbounded
    detail::ListField<ND, T> upper = {-damp::numeric_limits<T>::max()}; ///< Highest estimate per disturbance state [units of d]; left out, unbounded
};

// From the ends, each a braced list, a number for one entry, or `{}` for zeros (detail/field.hpp): the
// count, and the scalar both ends convert to.
template<size_t N, typename SL = double, detail::LimitEnd<N> U = detail::NotGiven>
DisturbanceLimits(const SL (&)[N], U = {}) -> DisturbanceLimits<N, detail::end_scalar_t<SL, U>>;
template<size_t N, detail::LimitEnd<N> L = detail::NotGiven, typename SU = double>
DisturbanceLimits(L, const SU (&)[N]) -> DisturbanceLimits<N, detail::end_scalar_t<SU, L>>;
template<size_t N, typename SL = double, typename SU = SL>
DisturbanceLimits(const SL (&)[N], const SU (&)[N]) -> DisturbanceLimits<N, damp::common_type_t<SL, SU>>;
template<detail::FieldNumber L, detail::LimitEnd<1> U = detail::NotGiven>
DisturbanceLimits(L, U = {}) -> DisturbanceLimits<1, detail::end_scalar_t<detail::field_scalar_t<L>, U>>;

/**
 * @brief Holds the limits of a SISO law on its command and on the command's move.
 *
 * The one type of the laws with these two limits and no other: `SMCController`, `STSMCController`,
 * `LeadLagController`, and `SwitchedController`. A design sets the ones its law starts with from an
 * `ActuatorLimits` and an `ActuatorRateLimits` among its options. Read them, change them, and set
 * them: `auto l = law.limits(); l.actuator.upper(0) = 0.8f; law.set_limits(l);`. A law with a limit
 * on its memory too has a type of its own: `PIDLimits`, `PRLimits`, and `ESCLimits`.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct CommandLimits {
    Bounds<1, T> actuator{};      ///< The command u [lower, upper], unbounded by default
    Bounds<1, T> actuator_rate{}; ///< The command's rate [lower, upper], in u's units per second, unbounded by default

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid(); }

    /** @brief The same limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr CommandLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Runtime limits for a state-feedback controller (command, command rate, integrators,
 *        outer-state demand, and disturbance estimate) in physical units.
 *
 * A field left out is unbounded (the demand limit is off), and a field for something the law does
 * not have is empty. Changing a limit leaves the gain, the filter, and the target as designed. To
 * change one, read the limits, edit them, and set them back, as on an MPC (`MPCLimits`):
 * `auto l = law.limits(); l.actuator.upper(0) = ...; law.set_limits(l);`. Set the demand limit with
 * `l.demand = design::DemandLimit{...}` (`design::DemandLimits{...}` with as many caps where the
 * design nested some), and turn it off with `l.demand = {}`.
 * `StateFeedbackResult::limits` holds the limits the law starts with.
 *
 * Its shape names the sizes of the limits alone, the rest of the law's shape left out: the
 * `limits()` of an LQR on two states and one input is a
 * `StateFeedbackLimits<LqShape{.nx = 2, .nu = 1}, float>` whatever it holds beyond them (a target,
 * an operating point, a delay), as an MPC's are (`MPCLimits`).
 *
 * @tparam L The limits' sizes, an LqShape of which it reads `nx` (the plant's states, the demand
 *           limit's terms, then the integrators), `nu` (the inputs), `ni` (the integrators; 0:
 *           integral empty), `nd` (the filter's disturbance states; 0: disturbance empty), `ndu`
 *           (`nu` with an ActuatorRateLimits; 0: actuator_rate empty), and `nc` (the demand limit's
 *           caps: 1 for a DemandLimit or none, more for nested DemandLimits)
 * @tparam T Scalar type
 */
template<LqShape L, typename T = double>
struct StateFeedbackLimits {
    Bounds<L.nu, T>                           actuator{};      ///< Command bounds (from ActuatorLimits)
    Bounds<L.ndu, T>                          actuator_rate{}; ///< Bounds on the command's rate, in u's units per second (from ActuatorRateLimits; L.ndu > 0)
    Bounds<L.ni, T>                           integral{};      ///< Bounds on the integrators ξ (from IntegralAction::limits; L.ni > 0)
    detail::DemandTerms<L.nx + L.ni, T, L.nc> demand{};        ///< Limit on what the outer terms ask of one state (from DemandLimit or DemandLimits; off by default)
    Bounds<L.nd, T>                           disturbance{};   ///< Bounds on the disturbance estimate d̂, in d's units (from DisturbanceLimits; L.nd > 0)

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper, and the demand limit on a state of the plant's, not on one of its own outer terms. */
    [[nodiscard]] constexpr bool valid() const {
        return actuator.valid() && actuator_rate.valid() && integral.valid() && demand.template valid<L.nx>() && disturbance.valid();
    }

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr StateFeedbackLimits<L, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief Whether a limit option's end was left out: its first entry still holds its default, the
 *        other end's unbounded value (+max() on a lower end, −max() on an upper one), which no
 *        end of its own takes.
 *
 * The ends are ListFields, C arrays past one entry, so that braces give their count, and a C array
 * left out cannot start at ∓max() for every count: its first entry carries the mark and the rest
 * are zeros. A NaN entry is not the mark, so the design still refuses it.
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
    return damp::as<T>(Bounds<N, U>{.lower = lower, .upper = upper});
}

/**
 * @brief The box of the ends @p lower and @p upper of an actuator limit on N entries, each a
 *        ListField, in the scalar `T`: an end left out is unbounded, and Bounds::as keeps an
 *        unbounded end one
 */
template<size_t N, typename T, typename Field>
[[nodiscard]] constexpr Bounds<N, T> limit_box(const Field& lower, const Field& upper) {
    using U = damp::remove_cvref_t<decltype(lower[0])>;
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
    return damp::as<T>(box);
}

/** @brief The box of the option of the kind @p Kind among @p opts, on the plant's NU inputs in its scalar @p T (none: unbounded). */
template<typename Kind, size_t NU, typename T, typename Fallback, typename... Opts>
[[nodiscard]] constexpr Bounds<NU, T> actuator_box_of(const Opts&... opts) {
    using Given = option_t<Kind, Fallback, Opts...>;
    if constexpr (Given::inputs != NU) {
        static_assert(
            Given::inputs == NU,
            "ActuatorLimits and ActuatorRateLimits bound each input of the plant: one entry per input in each end given, .upper = {a, b} for two, a bare number for one input alone."
        );
        return Bounds<NU, T>{};
    } else {
        const auto o = option<Kind>(Fallback{}, opts...);
        return limit_box<NU, T>(o.lower, o.upper);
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
        static_assert(ND > 0,
                      "DisturbanceLimits bounds a disturbance model's estimate d̂: the design takes it with an InputDisturbance, OutputDisturbance, PlantDisturbance "
                      "or CustomDisturbance.");
        static_assert(
            ND == 0 || Given::disturbances == ND,
            "DisturbanceLimits bounds each disturbance state: one entry per column of the disturbance model at each end given, .upper = {a, b} for two, a bare number for one alone."
        );
        if constexpr (ND > 0 && Given::disturbances == ND) {
            return limit_box<ND, T>(given.lower, given.upper);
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
