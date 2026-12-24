// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/smith_predictor.hpp"

/**
 * @file smith_design.hpp
 * @brief The design behind design::smith_predictor: the options it takes, and its primary on the
 *        delay-free model packed with the predictor's model
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/smith_model.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/detail/pid_tuning.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/parts.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/discretization.hpp"

namespace damp {
namespace design {

// the result, which smith_predictor.hpp defines
template<typename T, size_t N, Holds Parts>
struct [[nodiscard]] SmithPredictorResult;

namespace detail {

/**
 * @brief The options design::smith_predictor takes after its primary: its PID's but the InputDelay,
 *        which is the predictor's own positional argument. The Require and the MeasurementFilter are the
 *        predictor's; it forwards the others to design::pid and its check.
 */
using smith_predictor_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::IntegralLimits, kind::DerivativeFilter, kind::SetpointWeights, kind::AntiWindup, kind::MeasurementFilter, kind::OperatingPoint, kind::Handover, kind::Require>;

/** @brief What a predictor designed with the options @p Opts holds beyond its model, its primary's: an operating point, a handover's fade. */
template<typename... Opts>
inline constexpr Holds smith_parts = part_if(option_count<kind::OperatingPoint, Opts...> > 0, Holds::point) | part_if(pid_handover<Opts...>, Holds::handover);

/** @brief Whether @p P is a PID in gains you have (Parallel, Standard), which design::pid takes in place of a model and a rule. */
template<typename P>
inline constexpr bool is_pid_gain_form = false;

/** @brief Parallel is. */
template<typename U>
inline constexpr bool is_pid_gain_form<Parallel<U>> = true;

/** @brief Standard is. */
template<typename U>
inline constexpr bool is_pid_gain_form<Standard<U>> = true;

/** @brief The primary @p pid packed with the model of @p model and @p seconds at @p Ts in N delay states; the first refusal's status. */
template<size_t N, typename T, Holds Parts>
constexpr SmithPredictorResult<T, N, Parts> smith_result(const PIDResult<T, Parts>& pid, const FOPDT<T>& model, T seconds, T Ts) {
    using Result = SmithPredictorResult<T, N, Parts>;
    const auto m = smith_model(model.K, model.tau, seconds, Ts, N);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    if (model.L != T{0} || !damp::isfinite(model.L)) {
        return refused<Result>(DesignStatus::invalid_parameter); // the dead time is the InputDelay's
    }
    if (!pid.success) {
        return refused<Result>(pid.status);
    }
    Result out{
        .pid = pid,
        .a = m.a,
        .b = m.b,
        .b_fresh = m.b_fresh,
        .b_stale = m.b_stale,
        .delay_samples = m.delay_samples,
        .Ts = Ts,
        .K = model.K,
        .tau = model.tau,
        .delay = seconds,
    };
    set_status(out, DesignStatus::ok);
    return out;
}

/**
 * @brief design::smith_predictor without its Require, the filter on its reading apart (NoFilter: none):
 *        the checks, the primary's design on the delay-free model, and the predictor's model
 *
 * The filter F is in the plant's reading and not in the models, so the delayed model takes it as
 * read_through does, a gain at DC and a delay, and ŷ_d matches the filtered reading of an exact plant
 * well below F's cutoff. What is left, (F(jω) − F(0)e^{−jωθ_f})G(jω)e^{−jωθ}, is of second order in ωθ_f,
 * where a model without the filter leaves the whole lag in the primary's feedback.
 */
template<typename T, size_t N, typename S, typename Primary, typename Filter, typename... Opts>
constexpr SmithPredictorResult<T, N, smith_parts<Opts...>> smith_design(
    const FOPDT<T>&          model,
    damp::type_identity_t<T> Ts,
    const InputDelay<N, S>&  delay,
    const Primary&           primary,
    const Filter&            filter,
    const Opts&... opts
) {
    static_assert(detail::channel_delays<S, 1>, "A Smith predictor has one input: InputDelay<N>{theta}, a scalar delay.");
    constexpr bool kAmigo = damp::is_same_v<Primary, AMIGO>;
    static_assert(
        !kAmigo,
        "AMIGO tunes on the dead time L > 0, and a Smith predictor's primary sees the delay-free plant (L = 0): "
        "SIMC{.tau_c = ...} tunes it, or give the gains you have, Parallel{...} or Standard{...}."
    );
    constexpr bool kPrimary = kAmigo || detail::is_simc<Primary> || detail::is_pid_gain_form<Primary>;
    static_assert(
        kPrimary,
        "A Smith predictor's primary is the argument after the model, Ts and the delay: SIMC{.tau_c = ...} on the delay-free plant, "
        "or the gains you have, Parallel{...} or Standard{...}. Its options follow it, smith_predictor(model, Ts, delay, primary, opts...); "
        "the form without a primary (SIMC's PI, tau_c = tau) takes none."
    );
    constexpr bool kSecondDelay = detail::option_count<kind::InputDelay, Opts...> > 0;
    static_assert(
        !kSecondDelay,
        "A Smith predictor's delay is its third argument, smith_predictor(model, Ts, InputDelay<N>{theta}, primary, opts...): "
        "its primary is tuned on the delay-free plant and takes none."
    );
    constexpr bool kPointed = detail::option_count<kind::OperatingPoint, Opts...> > 0;
    using Result = SmithPredictorResult<T, N, detail::smith_parts<Opts...>>;
    FOPDT<T>           read{.K = model.K, .L = detail::channel_seconds<T>(delay.seconds, 0), .tau = model.tau}; // the plant with its delay, as the reading shows it
    const DesignStatus through = detail::read_through(read, filter, Ts);
    const T            seconds = read.L;
    const FOPDT<T>     plant{.K = read.K, .L = model.L, .tau = model.tau}; // delay-free: smith_result refuses an L
    if constexpr (kAmigo || !kPrimary || kSecondDelay) {
        static_cast<void>(primary); // the message says why: nothing further
        (static_cast<void>(opts), ...);
        return Result{};
    } else if (through != DesignStatus::ok) {
        return detail::refused<Result>(through);
    } else if constexpr (detail::is_pid_gain_form<Primary> && kPointed) {
        // The gains refuse a point of their own (no plant): the point is the model's, the FOPDT's, and the PID's options the rest.
        detail::check_siso_options<detail::smith_predictor_options, Opts...>();
        if constexpr (detail::check_model_point<detail::PidModel::step_test, Opts...>()) {
            const auto gains = detail::pid_with(Ts, [&](const detail::PIDOptions<T>& /*o*/) { return detail::pid_gains_tuning(primary); }, opts...);
            return detail::smith_result<N>(detail::pid_about(gains, detail::pid_model_point<T>(opts...)), plant, seconds, Ts);
        } else {
            return Result{};
        }
    } else if constexpr (detail::is_pid_gain_form<Primary>) {
        return detail::smith_result<N>(design::pid(primary, Ts, opts...), plant, seconds, Ts);
    } else {
        SIMC<T> rule{.mode = primary.mode};
        rule.tau_c = simc_time_constant(primary, held_dead_time(seconds, Ts)); // left out, as design::pid on the plant with its delay would take it
        return detail::smith_result<N>(design::pid(FOPDT<T>{.K = plant.K, .L = T{0}, .tau = plant.tau}, Ts, rule, opts...), plant, seconds, Ts);
    }
}

} // namespace detail
} // namespace design
} // namespace damp
