// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file sampled_model.hpp
 * @brief The discrete model a design is on: its time domain (Domain), the plant's check
 *        (plant_status), the delay traits and checks, and sampled_model, which samples a
 *        continuous plant with its delays
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {
namespace detail {

/**
 * @brief The time domain of a design: the plant's own (fn(sys, …): a discrete plant at its Ts, or
 *        a continuous one for a continuous gain), or sampled at Ts from a continuous plant
 *        (fn(plant, Ts, …)).
 */
enum class Domain : uint8_t {
    plant,   ///< The plant's own domain
    sampled, ///< Sampled at Ts from the continuous plant
};

/** @brief The discrete model a design is on, and whether the plant was accepted. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
struct SampledModel {
    StateSpace<NX, NU, NY, T, NW, NV> law{};                    ///< The discrete model
    DesignStatus                      status{DesignStatus::ok}; ///< ok, invalid_sample_time, non_finite_model, or not_converged
};

/**
 * @brief Whether a design takes `sys`: in its own time domain (@p domain plant) or continuous
 *        with a usable @p Ts (sampled), every entry finite.
 * @return invalid_sample_time for a plant in the other time domain or a Ts that is not finite and
 *         positive; non_finite_model for a non-finite entry of A, B, C, D, G, or H; else ok
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DesignStatus plant_status(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, Domain domain) {
    if ((domain == Domain::plant) ? !damp::finite_positive(sys.Ts) : (!damp::isfinite(sys.Ts) || sys.Ts != T{0} || !damp::finite_positive(Ts))) {
        return DesignStatus::invalid_sample_time; // the plant's own time domain, one discretization
    }
    const auto finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(sys.A, finite) || !mat::all_of(sys.B, finite) || !mat::all_of(sys.C, finite) || !mat::all_of(sys.D, finite)
        || !mat::all_of(sys.G, finite) || !mat::all_of(sys.H, finite)) {
        return DesignStatus::non_finite_model; // every entry, of a discrete plant too, which reaches no discretize
    }
    return DesignStatus::ok;
}

/** @brief No input delay: a design's model is the plant's own (sampled_model). */
struct NoDelay {};

/** @brief The delay states an InputDelay adds to the model, per input: none without one. */
template<typename Delay>
inline constexpr size_t input_delay_states = 0;

/** @brief InputDelay<N>: N delay states per input. */
template<size_t N, typename S>
inline constexpr size_t input_delay_states<InputDelay<N, S>> = N;

/** @brief A design's delays when its reading arrives late: the input's (NoDelay or an InputDelay), then the OutputDelay. */
template<typename In, typename Out>
struct PlantDelays {
    In  input{};  ///< NoDelay, or the InputDelay
    Out output{}; ///< The OutputDelay
};

/** @brief PlantDelays: the input's delay states, the ones a law holds. */
template<typename In, typename Out>
inline constexpr size_t input_delay_states<PlantDelays<In, Out>> = input_delay_states<In>;

/** @brief The delay states per output a late reading adds (NOD): none without an OutputDelay. */
template<typename Delay>
inline constexpr size_t output_delay_states = 0;

/** @brief PlantDelays with an OutputDelay<N>: N per output. */
template<typename In, size_t N, typename S>
inline constexpr size_t output_delay_states<PlantDelays<In, OutputDelay<N, S>>> = N;

/** @brief The delay states a design's delay adds after the plant's NX: NID per input, then NOD per output. */
template<typename Delay, size_t NU, size_t NY>
inline constexpr size_t delay_states = (input_delay_states<Delay> * NU) + (output_delay_states<Delay> * NY);

/** @brief The input part of a design's delay, the one its law holds: NoDelay or an InputDelay. */
template<typename Delay>
[[nodiscard]] constexpr const Delay& input_delay_of(const Delay& delay) {
    return delay;
}

/** @brief PlantDelays: its InputDelay, or NoDelay. */
template<typename In, typename Out>
[[nodiscard]] constexpr const In& input_delay_of(const PlantDelays<In, Out>& delay) {
    return delay.input;
}

/** @brief The delays among a design's options: NoDelay, the InputDelay, or PlantDelays when an OutputDelay is there. */
template<typename... Opts>
[[nodiscard]] constexpr auto delays_of(const Opts&... opts) {
    const auto input = option<kind::InputDelay>(NoDelay{}, opts...);
    if constexpr (option_count<kind::OutputDelay, Opts...> == 0) {
        return input;
    } else {
        return PlantDelays<option_t<kind::InputDelay, NoDelay, Opts...>, option_t<kind::OutputDelay, NoDelay, Opts...>>{input, the<kind::OutputDelay>(opts...)};
    }
}

/**
 * @brief The compile-time check of a design's delays, the same in every design: an InputDelay or
 *        an OutputDelay among @p Opts only on its sampled form (@p D sampled), fn(plant, Ts, …), whose
 *        continuous plant the delay is sampled with.
 * @return They are
 */
template<Domain D, typename... Opts>
consteval bool check_delays() {
    constexpr bool ok = (D == Domain::sampled) || (option_count<kind::InputDelay, Opts...> + option_count<kind::OutputDelay, Opts...> == 0);
    static_assert(ok, "A delay is sampled with the plant: give the continuous plant and Ts, fn(plant, Ts, ..., InputDelay<N>{theta}, OutputDelay<M>{theta}).");
    return ok;
}

/** @brief Whether a design's law holds a filter, which estimates a disturbance model's states and carries a late reading. */
enum class LawFilter : uint8_t {
    none, ///< No filter among the options: the law reads the state, or the design is a target's
    held, ///< A KalmanNoise, ObserverPoles, or an ObserverGain among the options
};

/**
 * @brief The compile-time check of what a filter estimates, carries or keeps, the same in every
 *        design: a disturbance model and an OutputDelay among @p Opts only with a filter
 *        (@p F held).
 * @return They are
 */
template<LawFilter F, typename... Opts>
consteval bool check_filtered() {
    constexpr bool spec = F == LawFilter::held || given_count<kind::Disturbance, Opts...> == 0;
    constexpr bool late = F == LawFilter::held || option_count<kind::OutputDelay, Opts...> == 0;
    static_assert(spec, "A disturbance model is estimated by the law's filter: give one among the options, a KalmanNoise, ObserverPoles or an ObserverGain.");
    static_assert(late, "An OutputDelay is a late reading: it needs a filter to carry it among the options, a KalmanNoise, ObserverPoles or an ObserverGain.");
    return spec && late;
}

/**
 * @brief The discrete model a design on @p sys is on: itself in the plant's own domain (@p domain
 *        plant), else sampled at @p Ts (ZOH) by discretize, with the delay states of `delay`: an
 *        InputDelay's v(k−1) … v(k−N) after the plant's, then a late reading's (PlantDelays with an
 *        OutputDelay).
 * @return status plant_status's; invalid_sample_time for a delay in the plant's own domain, which
 *         has no delayed model; else discretize's: not_converged for a model that overflows within
 *         one period, its refusal of a delay
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay = NoDelay>
[[nodiscard]] constexpr SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV> sampled_model(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    Domain                                   domain,
    const Delay&                             delay = Delay{}
) {
    constexpr bool kDelayed = !damp::is_same_v<Delay, NoDelay>;

    SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV> out{
        .status = (kDelayed && domain == Domain::plant) ? DesignStatus::invalid_sample_time : plant_status(sys, Ts, domain)
    };
    if (out.status != DesignStatus::ok) {
        return out;
    }
    if constexpr (!kDelayed) {
        if (domain == Domain::plant) {
            out.law = sys;
            return out;
        }
    }
    const auto d = [&] {
        if constexpr (!kDelayed) {
            return ::damp::discretize(sys, Ts);
        } else if constexpr (OptionOf<Delay, kind::InputDelay>) {
            return ::damp::discretize(sys, Ts, delay);
        } else if constexpr (input_delay_states<Delay> == 0) {
            return ::damp::discretize(sys, Ts, delay.output); // a late reading alone
        } else {
            return ::damp::discretize(sys, Ts, delay.input, delay.output);
        }
    }();
    if (!d) {
        out.status = d.status;
        return out;
    }
    out.law = *d;
    return out;
}

} // namespace detail
} // namespace design
} // namespace damp
