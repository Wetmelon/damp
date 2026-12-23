// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/lead_lag.hpp"

/**
 * @file lead_lag_design.hpp
 * @brief The design behind design::lead, design::lag, and design::lead_lag: the options and the specs
 *        they take, the sections deployed at Ts, and their fit to a plant with its certificate. The
 *        formulas of a section are lead_lag_rules.hpp's
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lead_lag_stage.hpp"
#include "damp/design/detail/lead_lag_rules.hpp"
#include "damp/design/detail/sampled_loop.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/detail/siso_point.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/holds.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

namespace damp {
namespace design {

// the gains, the specs, and the result, which lead_lag.hpp defines
template<typename T>
struct LeadLagGains;
template<typename T>
struct LeadSpec;
template<typename T>
struct LagSpec;
template<typename T>
struct LeadLagSpec;
template<typename T, size_t NS, Holds Parts>
struct [[nodiscard]] LeadLagResult;

namespace detail {

/** @brief The options a lead-lag design takes: an InputDelay on a continuous plant alone (lead_lag_on_plant), and a MeasurementFilter and a Require on a plant alone. */
using lead_lag_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::Handover, kind::InputDelay, kind::MeasurementFilter, kind::OperatingPoint, kind::Require>;

/** @brief The spec design::lead takes after the plant (and Ts). */
using lead_spec = spec_set<kind::LeadSpec>;
/** @brief The spec design::lag takes after the plant (and Ts). */
using lag_spec = spec_set<kind::LagSpec>;
/** @brief The spec design::lead_lag takes after the plant (and Ts). */
using lead_lag_spec = spec_set<kind::LeadLagSpec>;

/** @brief A lead's section, placed at @p w. */
template<typename T, typename U>
[[nodiscard]] constexpr damp::array<ZeroPoleGain<T>, 1> sections_of(const LeadSpec<U>& spec, T w) {
    return {lead_section(static_cast<T>(spec.phase_boost), w)};
}

/** @brief A lag's section, placed below @p w. */
template<typename T, typename U>
[[nodiscard]] constexpr damp::array<ZeroPoleGain<T>, 1> sections_of(const LagSpec<U>& spec, T w) {
    return {lag_section(static_cast<T>(spec.dc_gain_boost), w, static_cast<T>(spec.margin_factor))};
}

/** @brief A lead and a lag at @p w, the lead first. */
template<typename T, typename U>
[[nodiscard]] constexpr damp::array<ZeroPoleGain<T>, 2> sections_of(const LeadLagSpec<U>& spec, T w) {
    return {lead_section(static_cast<T>(spec.phase_boost), w), lag_section(static_cast<T>(spec.dc_gain_boost), w, static_cast<T>(spec.margin_factor))};
}

/** @brief Refuses an InputDelay where there is no continuous plant to delay: a design in its own domain @p D (Domain::plant: from a spec or gains alone, or on a discrete plant). */
template<Domain D, typename... Opts>
consteval bool lead_lag_delay_fits() {
    constexpr bool kSampled = D == Domain::sampled;
    constexpr bool kDelayed = option_count<kind::InputDelay, Opts...> > 0;
    static_assert(
        kSampled || !kDelayed,
        "An InputDelay is a continuous plant's, which a lead-lag design then fits and certifies behind it: design::lead(plant, kTs, LeadSpec{...}, InputDelay<N>{theta}). "
        "A design from a spec or gains alone has no loop to delay, and a discrete plant holds its delay in its states."
    );
    return kSampled || !kDelayed;
}

/** @brief The result of a lead-lag design of @p NS sections with the options @p Opts. */
template<typename T, size_t NS, typename... Opts>
using lead_lag_result_t = LeadLagResult<T, NS, siso_parts<Opts...>>;

/**
 * @brief A lead-lag design once its sections are placed and its options checked: @p sections
 *        deployed at @p Ts, about the loop's point among them, refused when a section, a limit, or the point is out of its domain, or with a
 *        Handover where the last section's pole is not at z = 0
 */
template<size_t NS, typename T, typename... Opts>
[[nodiscard]] constexpr lead_lag_result_t<T, NS, Opts...> lead_lag_placed(const damp::array<ZeroPoleGain<T>, NS>& sections, T Ts, const Opts&... opts) {
    using Result = lead_lag_result_t<T, NS, Opts...>;
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    Result out{.Ts = Ts};
    out.limits.actuator = siso_actuator_limits_of<T>(opts...);           // unbounded without one
    out.limits.actuator_rate = siso_actuator_rate_limits_of<T>(opts...); // unbounded without one
    if (!take_loop_point(out, opts...)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    for (size_t i = 0; i < NS; ++i) {
        out.gains[i] = LeadLagGains<T>{.K = sections[i].K, .z = sections[i].z, .p = sections[i].p};
        const bool in_domain = sections[i].ok && lead_lag_section_ok(sections[i].K, sections[i].z, sections[i].p);
        if (!in_domain || !lead_lag_coefficients(sections[i].K, sections[i].z, sections[i].p, Ts).finite()) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    }
    if (!out.limits.valid()) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    if constexpr (Result::kHandover) {
        // A last section with memory of its output is preloaded by track(), exactly: a fade would have nothing to take
        const LeadLagGains<T>& last = out.gains[NS - 1];
        out.fade_time = static_cast<T>(the<kind::Handover>(opts...).fade_time); // finite_positive in T too
        if (!damp::finite_positive(out.fade_time) || !lead_lag_pole_at_origin(lead_lag_coefficients(last.K, last.z, last.p, Ts))) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    }
    set_status(out, DesignStatus::ok);
    return out;
}

/**
 * @brief A lead-lag design from its spec or its gains alone, once its sections are placed: the
 *        options checked (no InputDelay, MeasurementFilter, or Require, with no loop to have them), then lead_lag_placed
 */
template<typename T, size_t NS, typename... Opts>
[[nodiscard]] constexpr lead_lag_result_t<T, NS, Opts...> lead_lag_deployed(const damp::array<ZeroPoleGain<T>, NS>& sections, T Ts, const Opts&... opts) {
    using Result = lead_lag_result_t<T, NS, Opts...>;
    constexpr bool kRequired = !asks_no_margins<Opts...>;
    static_assert(
        !kRequired,
        "A lead-lag design from its spec or its gains alone is not fitted to a plant, so there is no loop for a Require to check: give it the plant, "
        "design::lead(plant, kTs, LeadSpec{...}, Require{...}), or measure its loop on one with design::loop_margins(plant, res)."
    );
    constexpr bool kFiltered = !reads_unfiltered<Opts...>;
    static_assert(
        !kFiltered,
        "A lead-lag design from its spec or its gains alone is not fitted to a plant, so there is no loop for a MeasurementFilter to lag: give it the plant, "
        "design::lead(plant, kTs, LeadSpec{...}, MeasurementFilter{filter}), or measure its loop on one with it, "
        "design::loop_margins(plant, res, MeasurementFilter{filter})."
    );
    if constexpr (kRequired || kFiltered || !lead_lag_delay_fits<Domain::plant, Opts...>() || !check_loop_point<Opts...>()) {
        return Result{}; // the message says why: nothing further
    } else {
        check_siso_options<lead_lag_options, Opts...>();
        return lead_lag_placed<NS>(sections, Ts, opts...);
    }
}

/** @brief The response of @p sections in series at ω: Π K_i(jω + z_i)/(jω + p_i). */
template<typename T, size_t NS>
[[nodiscard]] constexpr damp::complex<T> sections_response(const damp::array<ZeroPoleGain<T>, NS>& sections, T w) {
    damp::complex<T> c{T{1}, T{0}};
    for (size_t i = 0; i < NS; ++i) {
        c = c * ((sections[i].K * damp::complex<T>{sections[i].z, w}) / damp::complex<T>{sections[i].p, w});
    }
    return c;
}

/** @brief The sign of the discrete model's low-frequency gain, the loop gain's first sign: its response at a real z just outside 1, 10⁻³·ωc·T_s away */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr T low_frequency_sign(const StateSpace<NX, 1, 1, T, NW, NV>& sys, T wc) {
    const auto low = damp::eval_frf(sys, damp::complex<T>{T{1} + (static_cast<T>(1e-3) * wc * sys.Ts), T{0}});
    return (low && (*low)(0, 0).real() < T{0}) ? T{-1} : T{1};
}

/**
 * @brief A lead-lag design on the plant @p sys: the sections @p place puts at a frequency, their
 *        gain set so that the loop crosses the unit circle at @p wc, and the loop sampled at the
 *        law's period certified
 *
 * Fitted and certified on one model, the loop the firmware runs (filtered_model): the plant held over
 * T_s, or a discrete one as it is, with the states of an InputDelay and of a MeasurementFilter. The
 * sections are placed at the ω' that Tustin maps onto ωc (placement_omega), so the law's response
 * at z = e^{jωc T_s} is theirs at jω', and the gain makes its product with the model's response there 1.
 * The gain takes the sign of the model's low-frequency gain first and the other only where it alone
 * holds the loop, closed with the law's tick (held_command_certificate, LeadLagResult::to_state_space).
 *
 * Refused as filtered_model refuses the plant or the filter; invalid_parameter for an ωc that is not
 * finite and positive or at or above Nyquist, a spec out of its domain, or as lead_lag_placed refuses
 * the sections; singular where the model's response at ωc is missing or 0; not_stabilizable where
 * neither sign holds the loop.
 */
template<size_t NS, size_t NX, typename T, size_t NW, size_t NV, typename Place, typename... Opts>
[[nodiscard]] constexpr lead_lag_result_t<T, NS, Opts...>
lead_lag_on_plant(const StateSpace<NX, 1, 1, T, NW, NV>& sys, T Ts, Domain domain, T wc, const Place& place, const Opts&... opts) {
    using Result = lead_lag_result_t<T, NS, Opts...>;
    const auto delay = option<kind::InputDelay>(NoDelay{}, opts...);
    const auto model = filtered_model(sys, (domain == Domain::plant) ? sys.Ts : Ts, domain, delay, filter_of(opts...)); // refuses a delay outside [0, N·Ts], and a filter at another period
    if (model.status != DesignStatus::ok) {
        return refused<Result>(model.status);
    }
    const T                          law_Ts = model.law.Ts;
    const T                          w = placement_omega(wc, law_Ts); // 0 for an ωc at or above Nyquist, which no section takes
    damp::array<ZeroPoleGain<T>, NS> sections = place(w);
    for (size_t i = 0; i < NS; ++i) {
        if (!sections[i].ok) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    }
    const auto P = plant_response(model.law, wc);
    const T    gain = P ? damp::abs(sections_response(sections, w) * *P) : T{0};
    if (!damp::finite_positive(gain)) {
        return refused<Result>(DesignStatus::singular);
    }
    const auto holds = held_command_certificate(model.law);
    const T    first = low_frequency_sign(model.law, wc);
    const T    K0 = sections[0].K / gain;
    for (const T sign : damp::array<T, 2>{first, -first}) {
        sections[0].K = sign * K0;
        auto out = lead_lag_placed<NS>(sections, law_Ts, opts...);
        if (!out.success || holds(out.to_state_space())) {
            return out; // a refusal of the sections or the limits is the same for both signs
        }
    }
    return refused<Result>(DesignStatus::not_stabilizable);
}

/** @brief What a lead-lag design reads of its plant @p P: its scalar, and whether it is a continuous TransferFunction, realized first. */
template<typename P>
struct lead_lag_plant_traits {};
/** @brief A SISO StateSpace: continuous with Ts, discrete without. */
template<size_t NX, typename T, size_t NW, size_t NV>
struct lead_lag_plant_traits<StateSpace<NX, 1, 1, T, NW, NV>> {
    using scalar = T;                       ///< The plant's scalar
    static constexpr bool realized = false; ///< Taken as it is
};
/** @brief A TransferFunction, continuous: with Ts alone. */
template<size_t NN, size_t ND, typename T>
struct lead_lag_plant_traits<TransferFunction<NN, ND, T>> {
    using scalar = T;                      ///< The plant's scalar
    static constexpr bool realized = true; ///< Realized in controllable form first
};

/** @brief A SISO linearization (design::linearize): its StateSpace, continuous with Ts, about its point where it has one. */
template<LinearizedModel P>
    requires(plant_inputs<P> == 1 && plant_outputs<P> == 1)
struct lead_lag_plant_traits<P> {
    using scalar = plant_scalar_t<P>;       ///< The plant's scalar
    static constexpr bool realized = false; ///< Its StateSpace taken as it is
};

/** @brief Whether a lead-lag design takes the plant @p P, in the form with Ts (@p D, Domain::sampled) or without (Domain::plant). */
template<typename P, Domain D>
concept LeadLagPlant = requires { typename lead_lag_plant_traits<P>::scalar; } && (D == Domain::sampled || !lead_lag_plant_traits<P>::realized);

/** @brief The scalar of a lead-lag design's plant @p P. */
template<typename P>
using lead_lag_plant_scalar_t = lead_lag_plant_traits<P>::scalar;

/** @brief The result of a lead-lag design of @p NS sections on the plant @p P with the options @p Opts: with its margins where a Require is among them. */
template<typename P, size_t NS, typename... Opts>
using lead_lag_plant_result_t = required_t<LeadLagResult<lead_lag_plant_scalar_t<P>, NS, siso_plant_parts<P, Opts...>>, 1, lead_lag_plant_scalar_t<P>, Opts...>;

/**
 * @brief A lead-lag design on the plant @p plant, with the spec @p spec of a kind @p Specs takes:
 *        the slot's message for another, the TransferFunction's realization, and the point the plant
 *        carries or an OperatingPoint gives, refused as model_status does where a linearization is not at rest
 */
template<typename Specs, size_t NS, Domain D, typename P, typename T, typename Spec, typename... Opts>
[[nodiscard]] constexpr lead_lag_plant_result_t<P, NS, Opts...> lead_lag_plant_form(const P& plant, T Ts, const Spec& spec, const Opts&... opts) {
    using Result = lead_lag_plant_result_t<P, NS, Opts...>;
    if constexpr (!Specs::template check<Spec>() || !lead_lag_delay_fits<D, Opts...>() || !check_siso_plant_point<P, Opts...>()) {
        static_cast<void>(plant);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return Result{}; // the message says why: nothing further
    } else {
        check_siso_options<lead_lag_options, Opts...>();
        const T    wc = static_cast<T>(spec.crossover);
        const auto place = [&spec](T w) { return sections_of<T>(spec, w); };
        if constexpr (PlantModel<P>) {
            if (const DesignStatus st = model_status(plant); st != DesignStatus::ok) {
                return refused<Result>(st);
            }
        }
        const auto point = siso_plant_point<T>(plant, opts...);
        if (!point_finite(point)) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
        const auto fitted = [&](const auto& sys) {
            return at_loop_point(point, [&](const auto&... at) { return required(sys, lead_lag_on_plant<NS>(sys, Ts, D, wc, place, at...), at...); }, opts...);
        };
        if constexpr (!lead_lag_plant_traits<P>::realized) {
            return fitted(plant_of(plant));
        } else {
            const auto sys = plant.to_state_space();
            if (!sys) {
                return refused<Result>(DesignStatus::invalid_parameter); // den[0] = 0
            }
            return fitted(*sys);
        }
    }
}

} // namespace detail
} // namespace design
} // namespace damp
