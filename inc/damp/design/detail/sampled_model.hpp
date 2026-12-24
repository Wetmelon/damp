// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file sampled_model.hpp
 * @brief The discrete model a design is on: its time domain (Domain), the plant's check
 *        (plant_status), the delay traits and checks, sampled_model, which samples a
 *        continuous plant with its delays, and filtered_model, which reads it through a filter
 */

#include "damp/backend.hpp"
#include "damp/design/measurement_filter.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/delay_split.hpp"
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

/**
 * @brief The discrete model a design is on, and whether the plant was accepted. It holds no noise
 *        channels: a filter's design integrates the continuous plant's own over the period.
 */
template<size_t NX, size_t NU, size_t NY, typename T>
struct SampledModel {
    StateSpace<NX, NU, NY, T> law{};                    ///< The discrete model
    DesignStatus              status{DesignStatus::ok}; ///< ok, invalid_sample_time, non_finite_model, or not_converged
};

/** @brief @p sys without its noise channels G and H, which would enlarge the exponential that samples it. */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr StateSpace<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar> without_noise(const Sys& sys) {
    return {.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D, .Ts = sys.Ts};
}

/**
 * @brief Whether a design takes `sys`: in its own time domain (@p domain plant) or continuous
 *        with a usable @p Ts (sampled), every entry finite.
 * @return invalid_sample_time for a plant in the other time domain or a Ts that is not finite and
 *         positive; non_finite_model for a non-finite entry of A, B, C, D, G, or H; else ok
 */
template<StateSpaceModel Sys>
constexpr DesignStatus plant_status(const Sys& sys, typename Sys::scalar Ts, Domain domain) {
    using T = Sys::scalar;
    if ((domain == Domain::plant) ? !damp::finite_positive(sys.Ts) : (!damp::isfinite(sys.Ts) || sys.Ts != T{0} || !damp::finite_positive(Ts))) {
        return DesignStatus::invalid_sample_time; // the plant's own time domain, one discretization
    }
    if (!finite_model(sys)) {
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

/** @brief The SampledModel of the plant @p Sys with the delay states of @p Delay after its own, as sampled_model returns it. */
template<StateSpaceModel Sys, typename Delay>
using sampled_model_t = SampledModel<Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, Sys::inputs, Sys::outputs, typename Sys::scalar>;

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
 *        OutputDelay). The plant's noise channels are checked and left out (SampledModel).
 * @return status plant_status's; invalid_sample_time for a delay in the plant's own domain, which
 *         has no delayed model; else discretize's: not_converged for a model that overflows within
 *         one period, its refusal of a delay
 */
template<StateSpaceModel Sys, typename Delay = NoDelay>
[[nodiscard]] constexpr sampled_model_t<Sys, Delay> sampled_model(
    const Sys&           sys,
    typename Sys::scalar Ts,
    Domain               domain,
    const Delay&         delay = Delay{}
) {
    constexpr bool kDelayed = !damp::is_same_v<Delay, NoDelay>;

    sampled_model_t<Sys, Delay> out{
        .status = (kDelayed && domain == Domain::plant) ? DesignStatus::invalid_sample_time : plant_status(sys, Ts, domain)
    };
    if (out.status != DesignStatus::ok) {
        return out;
    }
    const auto plant = without_noise(sys);
    if constexpr (!kDelayed) {
        if (domain == Domain::plant) {
            out.law = plant;
            return out;
        }
    }
    const auto d = [&] {
        if constexpr (!kDelayed) {
            return ::damp::discretize(plant, Ts);
        } else if constexpr (OptionOf<Delay, kind::InputDelay>) {
            return ::damp::discretize(plant, Ts, delay);
        } else if constexpr (input_delay_states<Delay> == 0) {
            return ::damp::discretize(plant, Ts, delay.output); // a late reading alone
        } else {
            return ::damp::discretize(plant, Ts, delay.input, delay.output);
        }
    }();
    if (!d) {
        out.status = d.status;
        return out;
    }
    out.law = *d;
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
 * @brief The model a law's gain is on, read off @p m, the model of @p sys with @p delay
 *        (sampled_model): without the delay states of a late reading, which come last and which its
 *        filter alone carries, and with every output read as it is taken. @p m itself without an
 *        OutputDelay.
 */
template<StateSpaceModel Sys, typename Delay>
[[nodiscard]] constexpr auto law_model(
    const Sys& sys, typename Sys::scalar Ts, const sampled_model_t<Sys, Delay>& m, const Delay& delay
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    if constexpr (output_delay_states<Delay> == 0) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        return m;
    } else {
        constexpr size_t                                NID = input_delay_states<Delay>;
        constexpr size_t                                NXL = NX + (NID * NU);
        DelayedModel<NID, 0, StateSpace<NX, NU, NY, T>> law{.inputs = input_delays_of<NU>(delay.input, Ts)};
        law.model.A = mat::block<NXL, NXL>(m.law.A, 0, 0);
        law.model.B = mat::block<NXL, NU>(m.law.B, 0, 0);
        law.model.Ts = m.law.Ts;
        law.read_outputs(without_noise(sys), {});
        return SampledModel<NXL, NU, NY, T>{.law = law.model, .status = m.status};
    }
}

/**
 * @brief The discrete plant @p sys with its last command held in NU more states, so that a reading
 *        taken before the tick's command is its C alone: y(k) = C x(k) + D u(k−1)
 */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr StateSpace<Sys::states + Sys::inputs, Sys::inputs, Sys::outputs, typename Sys::scalar> held_command_model(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    StateSpace<NX + NU, NU, NY, T> out{.Ts = sys.Ts};
    mat::block<NX, NX>(out.A, 0, 0) = sys.A;
    mat::block<NX, NU>(out.B, 0, 0) = sys.B;
    mat::block<NU, NU>(out.B, NX, 0) = Matrix<NU, NU, T>::identity();
    mat::block<NY, NX>(out.C, 0, 0) = sys.C;
    mat::block<NY, NU>(out.C, 0, NX) = sys.D;
    return out;
}

/** @brief No filter on the reading: a design's loop reads the plant (filtered_model). */
struct NoFilter {};

/** @brief What a plant's reading takes of the command, for filtered_model. */
enum class Feedthrough : uint8_t {
    held, ///< Perhaps something: the last command is held in a state, which D reads
    none, ///< Nothing by the model's form (an FOPDT's lag), and no state for it
};

/** @brief The filter among a design's options, or NoFilter. */
template<typename... Opts>
[[nodiscard]] constexpr auto filter_of(const Opts&... opts) {
    return option<kind::MeasurementFilter>(NoFilter{}, opts...);
}

/**
 * @brief Whether a loop at @p Ts takes the filter @p model
 * @return its own design's status where that failed; invalid_parameter for an entry that is not
 *         finite; invalid_sample_time for a discrete one at another period; else ok
 */
template<typename Sys, typename T>
constexpr DesignStatus filter_status(const ReadingFilter<Sys>& model, T Ts) {
    if (model.status != DesignStatus::ok) {
        return model.status;
    }
    if (!finite_model(model.sys)) {
        return DesignStatus::invalid_parameter;
    }
    const auto own = model.sys.Ts;
    using S = damp::remove_cvref_t<decltype(own)>;
    if (damp::isfinite(own) && own == S{0}) { // finite first: under -ffast-math, x86 reads NaN == 0 as true
        return DesignStatus::ok;
    }
    const bool same = same_sample_time(static_cast<T>(own), Ts) || same_sample_time(own, static_cast<S>(Ts)); // in the coarser scalar of the two
    return same ? DesignStatus::ok : DesignStatus::invalid_sample_time;
}

/**
 * @brief The discrete model a law reads through @p filter (NoFilter: sampled_model's as it is): a
 *        continuous filter sampled with the plant, a discrete one after the sampled plant, whose
 *        reading is of the command before (held_command_model)
 *
 * The states are the plant's, the delay's, the last command, and the filter's, in an order that
 * depends on the filter's time domain, and the noise channels are left out: a model to certify a
 * loop on, not to estimate with.
 * @tparam Through Whether the plant's reading may take the command, whose state is then in the model
 * @return status filter_status's, invalid_sample_time for a continuous filter on a discrete plant,
 *         else sampled_model's
 */
template<Feedthrough Through = Feedthrough::held, StateSpaceModel Sys, typename Delay, typename Filter>
[[nodiscard]] constexpr auto
filtered_model(const Sys& sys, typename Sys::scalar Ts, Domain domain, const Delay& delay, const Filter& filter) {
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    if constexpr (damp::is_same_v<Filter, NoFilter>) {
        return sampled_model(sys, Ts, domain, delay);
    } else {
        const auto       model = reading_filter(filter.filter);
        const auto       lag = damp::as<T>(model.sys);
        constexpr size_t NF = reading_filter_states<damp::remove_cvref_t<decltype(model)>>;
        using Out = SampledModel<Sys::states + delay_states<Delay, NU, NY> + ((Through == Feedthrough::held) ? NU : 0) + NF, NU, NY, T>;
        const StateSpace<NF, NY, NY, T> F{.A = lag.A, .B = lag.B, .C = lag.C, .D = lag.D, .Ts = (lag.Ts == T{0}) ? T{0} : Ts};
        const auto                      quiet = without_noise(sys);
        if (const DesignStatus st = filter_status(model, Ts); st != DesignStatus::ok) {
            return Out{.status = st};
        }
        const auto at_reading = [](const auto& sampled) {
            if constexpr (Through == Feedthrough::held) {
                return held_command_model(sampled);
            } else {
                return sampled;
            }
        };
        if (F.Ts != T{0}) {
            const auto sampled = sampled_model(quiet, Ts, domain, delay);
            if (sampled.status != DesignStatus::ok) {
                return Out{.status = sampled.status};
            }
            const auto read = ::damp::series(at_reading(sampled.law), F);
            return read ? Out{.law = *read} : Out{.status = DesignStatus::invalid_sample_time};
        }
        const auto analog = ::damp::series(quiet, F);
        if (!analog) {
            return Out{.status = DesignStatus::invalid_sample_time}; // a continuous filter is sampled with its plant
        }
        const auto sampled = sampled_model(*analog, Ts, domain, delay);
        return Out{.law = at_reading(sampled.law), .status = sampled.status};
    }
}

} // namespace detail
} // namespace design
} // namespace damp
