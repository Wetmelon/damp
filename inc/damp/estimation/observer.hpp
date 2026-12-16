// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file observer.hpp
 * @brief The filter design call, design::observer(plant, [Ts,] spec, opts…): the FixedGainObserver
 *        on the model the options build, its gain the steady-state Kalman gain of a KalmanNoise,
 *        placed at ObserverPoles, or given as an ObserverGain
 *
 * One call, the gain spec positional, the options those of every filter design (a disturbance
 * model, a measured disturbance, the delays). design::kalman(plant, [Ts,] noise, opts…) is its
 * searchable name for a KalmanNoise. The result is ObserverResult with the spec's kind in its type,
 * KalmanResult for a noise:
 *
 * @code
 * using namespace damp;
 * constexpr double kTs = 0.01;
 * // the steady-state Kalman gain of a noise
 * static constexpr auto kKf = design::observer(plant, kTs, design::KalmanNoise{.Q = Qc, .R = 1e-4});
 * // a gain placed at the error poles, s-plane in rad/s, one per plant state and per disturbance state
 * static constexpr auto kRes = design::observer(plant, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});
 * // a gain given, checked on the model: its error dynamics Schur stable
 * static constexpr auto kGiven = design::observer(plant, kTs, design::ObserverGain{.M = M});
 * // discrete plant: z-plane poles
 * static constexpr auto kResD = design::observer(plant_d, design::ObserverPoles{0.6, 0.65});
 * static constinit Law<kRes, float> obs;   // the FixedGainObserver on the design's nonzeros
 * // each tick: auto xhat = obs.step(y, u);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/poles.hpp" // detail::pole_scalar, detail::pole_list
#include "damp/estimation/detail/placed_filter.hpp"
#include "damp/estimation/fixed_gain_observer.hpp" // IWYU pragma: export
#include "damp/estimation/kalman.hpp"              // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

/**
 * @struct ObserverPoles
 * @brief Places a filter's error poles, in place of a KalmanNoise's Kalman gain.
 *
 * design::observer takes it as its spec, spelled:
 * `design::observer(plant, kTs, ObserverPoles{-30.0, -35.0, -40.0}, InputDisturbance{})` places a
 * filter's error poles. design::state_feedback and design::mpc take it among their trailing
 * options in place of a KalmanNoise, with any spec of the law's gain, LQRCost, Poles or a Gain:
 * `design::state_feedback(plant, kTs, LQRCost{.Q = Q, .R = R}, ObserverPoles{-40.0, -40.0, -40.0}, InputDisturbance{})`
 * gives the law's filter a placed gain where a KalmanNoise gives it the steady-state Kalman gain.
 * Either is the same FixedGainObserver in the current form,
 * @f$\hat x[k|k] = \hat x[k|k-1] + M (y - C \hat x[k|k-1] - D u)@f$, on the same model, and the
 * result is the ObserverResult of the placed kind. The poles are the eigenvalues of its error
 * dynamics, @f$e[k|k] = (I - M C) A\, e[k-1|k-1]@f$, the same as those of the predictor error
 * (A − L·C), L = A·M.
 *
 * The count is the plant's states plus the disturbance model's (none without one), refused at
 * compile time otherwise. The delay states take theirs at 0: an InputDelay's hold inputs already
 * sent, which the readings do not correct, and a late reading's (OutputDelay) are placed at 0
 * with the rest. A pole that is not finite is refused with DesignStatus::invalid_parameter.
 *
 * The list is in the plant's own time domain: rad/s (s-plane) on the sampled form, mapped to
 * z = e^{s·Ts}; z-plane on a discrete plant. Complex poles come as adjacent conjugate pairs,
 * `ObserverPoles{damp::complex{-30.0, 20.0}, damp::complex{-30.0, -20.0}}`, and a real one
 * converts. The count and the scalar are deduced from the entries (a deduction guide): the first
 * entry's scalar, real or complex, is the list's.
 *
 * @tparam N The poles listed
 * @tparam T Their scalar (the plant's, or converted to it)
 */
template<size_t N, typename T = double>
struct ObserverPoles {
    using option_kind = kind::ObserverPoles; ///< Its kind of design option
    static constexpr size_t listed = N;      ///< The poles it lists
    static_assert(damp::is_floating_point_v<T>, "A pole is a floating-point number or a damp::complex of one: ObserverPoles{-40.0, -40.0}.");

    damp::complex<T> poles[N]{}; ///< The filter's error poles, adjacent conjugate pairs: rad/s on the sampled form, z-plane on a discrete plant
};

/** @brief ObserverPoles{p, …}: the count from the list, the scalar from its first entry. */
template<typename P, typename... Rest>
ObserverPoles(P, Rest...) -> ObserverPoles<1 + sizeof...(Rest), typename detail::pole_scalar<P>::type>;

/**
 * @struct ObserverJordanPoles
 * @brief Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective.
 *
 * The dual of JordanPoles, and taken wherever ObserverPoles is:
 * `design::observer(plant, kTs, ObserverJordanPoles{.blocks = {JordanBlock{-30.0, 2}, JordanBlock{-40.0}}})`.
 * The blocks' sizes add up to the poles ObserverPoles would list, the plant's states plus the
 * disturbance model's, checked where the design runs (`invalid_parameter` otherwise), in the same
 * time domain. A pole takes at most one block per reading, and the blocks' sizes are held against the
 * model's observability indices as JordanPoles' are against the controllability indices. The delay
 * states take theirs at 0, in the least defective structure.
 *
 * The structure and the objective are those of the predictor error (A − L·C). The error after an
 * update, (I − M·C)·A, has the same eigenvalues and the same structure.
 *
 * @tparam NB The blocks listed
 * @tparam T  Their scalar (the plant's, or converted to it)
 */
template<size_t NB, typename T = double>
struct ObserverJordanPoles {
    using option_kind = kind::ObserverPoles; ///< Its kind of design option

    JordanBlock<T>  blocks[NB]{};                          ///< The blocks, their sizes adding up to the error poles placed
    JordanObjective objective{JordanObjective::Separated}; ///< What the free eigenvectors are spent on: Separated (the default, as ObserverPoles places them), or a search for the lowest ConditionNumber or DepartureFromNormality
    T               objective_weight{1};                   ///< Weight of a searched objective against the predictor gain's ‖L‖², which takes the rest, in [0, 1]; 1: the gain's size is free
};

/** @brief ObserverJordanPoles{.blocks = {…}, …}: the count and the scalar from the blocks. */
template<size_t NB, typename T, typename... Rest>
ObserverJordanPoles(const JordanBlock<T> (&)[NB], Rest...) -> ObserverJordanPoles<NB, T>;

/**
 * @struct ObserverGain
 * @brief Gives a filter's innovation gain M directly, in place of a noise or poles.
 *
 * design::observer takes it as its spec, and design::state_feedback and design::mpc among their
 * trailing options in place of a KalmanNoise.
 * `design::observer(plant, Ts, ObserverGain{.M = M}, opts…)` runs @c M as the FixedGainObserver's
 * innovation gain in the current form,
 * @f$\hat x[k|k] = \hat x[k|k-1] + M (y - C \hat x[k|k-1] - D u)@f$, on the model the options
 * build (the one design::kalman would run). @c M is one row per state of that model,
 * the plant's, then the delay states of an InputDelay and an OutputDelay, then the disturbance
 * model's, and one column per reading, refused at compile time otherwise. The design checks the
 * gain as it checks its own: an entry that is not finite is refused with
 * DesignStatus::invalid_parameter, error dynamics (I − M·C)·A that are not Schur stable on the
 * whole model with DesignStatus::not_stabilizable, and eigenvalues that do not converge with
 * DesignStatus::not_converged. Their eigenvalues are the result's error poles `e`.
 *
 * A gain tuned by hand, carried over from another tool, or designed elsewhere (an H∞ or a
 * loop-shaping filter) deploys this way with the runtime, the Law and the options of the others.
 * The size and the scalar are deduced from `M`: a Matrix gives its own, a scalar is 1 × 1.
 *
 * A gain designed for another period deploys this way too. An encoder read every N control ticks
 * takes predict() each tick and update() only when a reading arrives: the filter on [θ, ω], and on
 * a load with an InputDisturbance, moves θ̂ by ω̂·Ts on each predict, and a reading corrects θ̂, ω̂
 * and the load together. Between readings the model runs N ticks, A_Ts^N = A_{N·Ts}, so the error
 * from one reading to the next contracts as (I − M·C)·A_{N·Ts}: place the poles at N·Ts and run
 * that M on the tick's model. A gain designed at Ts and updated every N ticks contracts as
 * (I − M·C)·A_Ts^N instead, which is not where its poles were placed. With a reading every tick
 * (N = 1) and two poles at @f$-\omega_{bw}@f$ on [θ, ω], M/Ts is the encoder PLL's,
 * @f$k_p \approx 2\omega_{bw}@f$ and @f$k_i \approx \omega_{bw}^2@f$ while @f$\omega_{bw} T_s@f$ is
 * small (EncoderTracker). Readings at no fixed interval want a gain
 * that depends on the time since the last one: a KalmanNoise run as `Law<kRes, T>::Recursive`, the
 * KalmanFilter, whose P grows on each tick without a reading and sizes the next update's gain to
 * match.
 *
 * @code
 * constexpr double kTs = 1e-4;          // the control tick
 * constexpr double kTsRead = 4.0 * kTs; // a reading every 4 ticks
 * constexpr auto at_reading = design::observer(axis, kTsRead, design::ObserverPoles{-40.0, -45.0, -50.0}, design::InputDisturbance{});
 * constexpr auto encoder = design::observer(axis, kTs, design::ObserverGain{.M = at_reading.M}, design::InputDisturbance{});
 * static constinit Law<encoder, float> enc;
 * // each tick: if (reading) { enc.update(ColVec{theta}); } u = law(enc.state_estimate()); enc.predict(ColVec{u});
 * @endcode
 *
 * @tparam NX The filter's states: the rows of M
 * @tparam NY The readings: the columns of M
 * @tparam T  The scalar (the plant's, or converted to it)
 */
template<size_t NX, size_t NY, typename T = double>
struct ObserverGain {
    using option_kind = kind::ObserverGain; ///< Its kind of design option
    static constexpr size_t states = NX;    ///< The rows of M: the states of the filter's model
    static constexpr size_t readings = NY;  ///< The columns of M: the readings
    static_assert(damp::is_floating_point_v<T>, "An ObserverGain's M is a Matrix of floating-point entries, or one floating-point number.");

    Matrix<NX, NY, T> M{}; ///< The innovation gain (MATLAB®'s Mx), one row per state of the filter's model and one column per reading: x̂ ← x̂ + M (y − C x̂ − D u)
};

/** @brief ObserverGain{.M = M}: the size and the scalar from M. */
template<size_t NX, size_t NY, typename T>
ObserverGain(Matrix<NX, NY, T>) -> ObserverGain<NX, NY, T>;
/** @brief ObserverGain{.M = m}: one state, one reading. */
template<typename T>
    requires damp::is_floating_point_v<T>
ObserverGain(T) -> ObserverGain<1, 1, T>;

namespace detail {

/** @brief An ObserverGain's M in the plant's scalar, as the design takes it. */
template<size_t NX, size_t NY, typename T>
struct GivenGain {
    Matrix<NX, NY, T> M{}; ///< The innovation gain
};

/** @brief ObserverPoles: the filter's gain placed there, in the plant's scalar, @p kPoles the poles it lists. */
template<typename T, size_t kPoles, typename U>
[[nodiscard]] constexpr PlacedPoles<kPoles, T> observer_spec_of(const ObserverPoles<kPoles, U>& poles) {
    return {pole_list<T>(poles.poles)};
}

/** @brief ObserverJordanPoles: the filter's gain placed there in that structure. */
template<typename T, size_t kPoles, size_t NB, typename U>
[[nodiscard]] constexpr PlacedPoles<kPoles, T> observer_spec_of(const ObserverJordanPoles<NB, U>& spec) {
    return placed_blocks<kPoles, T>(spec);
}

/** @brief ObserverGain: the filter's gain given, in the plant's scalar. */
template<typename T, size_t kPoles, size_t NX, size_t NY, typename U>
[[nodiscard]] constexpr GivenGain<NX, NY, T> observer_spec_of(const ObserverGain<NX, NY, U>& gain) {
    return {gain.M.template as<T>()};
}

/** @brief The delays among the options @p Opts, as delays_of returns them: NoDelay, the InputDelay, or PlantDelays. */
template<typename... Opts>
using delays_t = decltype(delays_of(damp::declval<const Opts&>()...));

/** @brief Whether @p Spec is ObserverPoles, whose count is in its type (ObserverJordanPoles' is the sum of its blocks' sizes). */
template<typename Spec>
inline constexpr bool placed_list = OptionOf<Spec, kind::ObserverPoles> && requires { damp::remove_cvref_t<Spec>::listed; };

/**
 * @brief Whether the filter spec @p Spec fits the model of a filter on this plant with the
 *        options `Opts`: ObserverPoles list the plant's and the disturbance's poles, an
 *        ObserverGain's M is one row per state of the model and one column per reading. A
 *        KalmanNoise is checked by its own size (noise_of), and the walk it reads by
 *        check_disturbance.
 */
template<typename Spec, size_t NX, size_t NU, size_t NY, size_t NW, typename... Opts>
inline constexpr bool filter_spec_sized = [] {
    constexpr size_t ND = disturbance_states_in<NX, NU, NY, NW, Opts...>;
    if constexpr (placed_list<Spec>) {
        return damp::remove_cvref_t<Spec>::listed == NX + ND;
    } else if constexpr (OptionOf<Spec, kind::ObserverGain>) {
        return damp::remove_cvref_t<Spec>::states == filter_states<NX, NU, NY, ND, delays_t<Opts...>> && damp::remove_cvref_t<Spec>::readings == NY;
    } else {
        return true;
    }
}();

/** @brief The compile error of a filter spec that does not fit its model (filter_spec_sized): the count of its poles, or the size of its gain. */
template<typename Spec, size_t NX, size_t NU, size_t NY, size_t NW, typename... Opts>
consteval bool check_filter_spec_size() {
    constexpr size_t ND = disturbance_states_in<NX, NU, NY, NW, Opts...>;
    using S = damp::remove_cvref_t<Spec>;
    if constexpr (placed_list<S>) {
        return observer_pole_count<NX + ND, S::listed>();
    } else if constexpr (OptionOf<S, kind::ObserverGain>) {
        return observer_gain_size<filter_states<NX, NU, NY, ND, delays_t<Opts...>>, NY, S::states, S::readings>();
    } else {
        return true;
    }
}

/**
 * @brief The filter spec among @p opts, for design::state_feedback and design::mpc alike: the
 *        KalmanNoise sized to the plant (noise_of), ObserverPoles' poles or an ObserverGain's gain
 *        in the plant's scalar (observer_spec_of).
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename... Opts>
[[nodiscard]] constexpr auto filter_spec_of(const Opts&... opts) {
    constexpr size_t kPoles = NX + disturbance_states_in<NX, NU, NY, NW, Opts...>;
    if constexpr (option_count<kind::ObserverPoles, Opts...> > 0) {
        return observer_spec_of<T, kPoles>(the<kind::ObserverPoles>(opts...));
    } else if constexpr (option_count<kind::ObserverGain, Opts...> > 0) {
        return observer_spec_of<T, kPoles>(the<kind::ObserverGain>(opts...));
    } else {
        return noise_of<NX, NY, T, NW, NV>(opts...);
    }
}

/**
 * @brief The filter of a design on the model of @p sys with the disturbance model @p spec and the
 *        delays @p delay, from its gain spec `filter`: the Kalman filter of a KalmanNoise
 *        (kalman_design), the filter placed at PlacedPoles (placed_filter_design) or given a
 *        GivenGain (given_filter_design), each the ObserverResult of its kind. design::observer's,
 *        design::state_feedback's and design::mpc's. @p model is the model of @p sys with @p delay
 *        when the caller has sampled it already (sampled_model(sys, Ts, D, delay), as a law's design
 *        has for its own), else null: the filter's design samples it. @p channels are the
 *        disturbance model's channels on it when the caller has worked them out
 *        (disturbance_channels, as design::mpc has for its QP), else null.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Filter, typename Spec, typename Delay>
[[nodiscard]] constexpr auto filter_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Filter&                                                            filter,
    const Spec&                                                              spec,
    const Delay&                                                             delay,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    if constexpr (OptionOf<Filter, kind::KalmanNoise>) {
        return kalman_design<D>(sys, Ts, filter, spec, delay, model, channels);
    } else if constexpr (requires { filter.poles; }) {
        return placed_filter_design<D>(sys, Ts, filter, spec, delay, model, channels);
    } else {
        return given_filter_design<D>(sys, Ts, filter.M, spec, delay, model, channels);
    }
}

/** @brief The kind of the gain spec `Spec`: kind::KalmanNoise for a noise, kind::ObserverPoles for poles, kind::ObserverGain for a gain. */
template<typename Spec>
using spec_kind_t = damp::conditional_t<
    OptionOf<Spec, kind::KalmanNoise>,
    kind::KalmanNoise,
    damp::conditional_t<OptionOf<Spec, kind::ObserverPoles> || requires { damp::declval<const Spec&>().poles; }, kind::ObserverPoles, kind::ObserverGain>>;

/**
 * @brief design::observer for a gain placed (PlacedPoles) or given (GivenGain) with its trailing
 *        options, in the plant's own domain (@p D plant) or at `Ts`: the filter on the Kalman
 *        design's model (filter_design), then a measured disturbance's known inputs after u
 *        (measured_filter).
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Filter, typename... Opts>
[[nodiscard]] constexpr auto observer_with(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Filter& filter, const Opts&... opts) {
    constexpr bool kModelFits = check_filter_options<Opts...>() && check_delays<D, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, false, Opts...>();
    const auto     delay = delays_of(opts...);
    const auto     measured = measured_of<NX, T>(opts...);
    if constexpr (!kModelFits) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(filter);
        static_cast<void>(delay);
        static_cast<void>(measured);
        return ObserverResult<NX, NU, NY, T, 0, 0, 0, spec_kind_t<Filter>>{}; // the message says why: nothing further
    } else {
        const auto kf = filter_design<D>(noise_model(sys), Ts, filter, option<kind::Disturbance>(detail::Absent{}, opts...), delay);
        return measured_filter<D>(kf, sys, Ts, measured, delay);
    }
}

/** @brief The kinds design::observer's spec takes: a KalmanNoise, ObserverPoles or an ObserverGain, by its type. */
using observer_spec = spec_set<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>;

/**
 * @brief design::observer once its spec is read (a KalmanNoise, ObserverPoles or an ObserverGain),
 *        in the plant's own domain (@p D plant) or at `Ts`: checked against the model the options
 *        build, its scalar converted to the plant's, then designed. Anything else where the spec
 *        goes, bare braces included, does not compile (observer_spec).
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename... Opts>
[[nodiscard]] constexpr auto observer_named(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Spec& spec, const Opts&... opts) {
    if constexpr (!observer_spec::check<Spec>()) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return KalmanResult<NX, NU, NY, T>{}; // the message says why: nothing further
    } else if constexpr (OptionOf<Spec, kind::KalmanNoise>) {
        if constexpr (check_noise_size<NX, NY, T, NW, NV, Spec>()) {
            return kalman_with<D>(sys, Ts, spec.template as<T>(), opts...);
        } else {
            static_cast<void>(sys);
            static_cast<void>(Ts);
            (static_cast<void>(opts), ...);
            return KalmanResult<NX, NU, NY, T>{}; // the message says why: nothing further
        }
    } else if constexpr (!filter_spec_sized<Spec, NX, NU, NY, NW, Opts...>) {
        static_cast<void>(check_filter_spec_size<Spec, NX, NU, NY, NW, Opts...>());
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return ObserverResult<NX, NU, NY, T, 0, 0, 0, typename Spec::option_kind>{}; // the message says why: nothing further
    } else {
        return observer_with<D>(sys, Ts, observer_spec_of<T, NX + disturbance_states_in<NX, NU, NY, NW, Opts...>>(spec), opts...);
    }
}

} // namespace detail

/**
 * @brief Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise,
 *        placed at z-plane error poles, or given.
 *
 * The filter design call: the FixedGainObserver on the model the options build, its gain the
 * steady-state Kalman gain of a noise, placed at error poles, or given. One call for every filter
 * gain: the spec is the argument after the plant, positional, its kind recognized by its type.
 * design::kalman is this call for a noise, under its searchable name. The result is the
 * ObserverResult of the spec's kind on the filter's model, so `FixedGainObserver obs{res}` and
 * `Law<kRes, T>` deploy any of them; `Law<kRes, T>::Recursive`, the recursive KalmanFilter, is the
 * Kalman kind's only (a placed or given gain has no noise to propagate).
 *
 * The spec is one of four, each in any scalar (converted to the plant's) and sized to the plant
 * and the options (another size does not compile). Bare braces name no kind and do not compile,
 * nor does anything else in the spec's place:
 * - KalmanNoise{.Q, .R}: the steady-state Kalman gain, design::kalman's design, its result the
 *   KalmanResult with Q, R and P∞. See design::kalman for the filter DARE and the noise.
 * - ObserverPoles{p, …}: the gain placed at the error poles eig((I − M·C)·A), one per plant state
 *   and per state of the disturbance model, real entries converting, complex ones in adjacent
 *   conjugate pairs; another count does not compile.
 * - ObserverJordanPoles{.blocks, …}: the same poles as Jordan blocks, with the structure and what
 *   several readings' freedom is spent on given.
 * - ObserverGain{.M = M}: the gain given, one row per state of the model and one column per
 *   reading, checked as the design checks its own (see Errors).
 *
 * The filter is the current estimator,
 * @f$\hat x[k|k] = \hat x[k|k-1] + M (y - C \hat x[k|k-1] - D u)@f$, its error after an update
 * @f$e[k|k] = (I - M C) A\, e[k-1|k-1]@f$; its poles, those of the predictor error A − L·C with
 * L = A·M, are the result's @c e for every kind.
 *
 * This form takes a discrete plant (Ts > 0), the poles in the z-plane. A gain spec among the
 * options (a KalmanNoise, ObserverPoles or an ObserverGain) does not compile, with a message of its
 * own: it is the argument after the plant. A refused design's status is the first check that
 * fails, in this order: a pole that is not finite, the plant's sample time, the model's entries,
 * then the spec's own.
 *
 * The plant is a StateSpace or a linearization, which carries its operating point. A design about
 * a point, the linearization's or an OperatingPoint option's, keeps it as the result's
 * operating_point, and its runtime takes absolute readings and inputs and reports an absolute
 * estimate (FixedGainObserver). A linearization that failed is refused with its own status.
 *
 * @param sys The discrete plant, a StateSpace or a linearization that carries its operating point.
 * @param spec The gain spec, sized to the plant and the options: a KalmanNoise (Q the process covariance per step), ObserverPoles or ObserverJordanPoles in the z-plane, or an ObserverGain.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the spec's kind on the filter's model: M, L, e and the status, and with a noise Q, R and P.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the filter
 *   is on [x; d], d after the plant's states; poles listed are the plant's, then d's. ND ≤ NY, or
 *   it does not compile.
 * - `MeasuredDisturbance`: the model's D is [D, 0], so the gain is the same without it. Predict
 *   with [u; d].
 * - `OperatingPoint`: the result carries it as operating_point, on the filter's model before the
 *   disturbance, and the runtime forms u − u_op and y − y_op itself, its estimate absolute.
 *
 * @par Errors
 * - `invalid_parameter`: a pole that is not finite, checked first; ObserverJordanPoles whose blocks do
 *   not add up to the poles the filter places, or whose objective_weight is outside [0, 1], or below 1
 *   with no objective to weigh (Separated); an entry of a given gain that is
 *   not finite; an operating point with an entry that is not finite.
 * - `invalid_sample_time`: a plant that is not discrete.
 * - `bad_weights`: an entry of the model or of a measured channel that is not finite.
 * - `not_placeable`: poles on a mode the readings do not observe, a disturbance augment among them,
 *   or a complex pole without its conjugate; ObserverJordanPoles that ask for more
 *   blocks at a pole than readings, or a structure the plant does not admit.
 * - `singular`: poles on a plant whose C is rank-deficient.
 * - `not_stabilizable`: a given gain whose error dynamics (I − M·C)·A are not Schur stable on the
 *   whole model.
 * - `not_converged`: the eigenvalues of a given gain's error dynamics do not converge.
 * - `not_detectable`: a noise on a disturbance augment the readings do not detect. A noise is
 *   refused otherwise as design::kalman refuses it.
 * - `not_at_rest`: a linearization as the plant whose point is not an equilibrium of its model
 *   (LinearizationResult::drift): the filter would predict no motion at x_op under u_op, where the
 *   model moves.
 * - `output_offset`: a linearization without an OperatingPoint whose output at the origin,
 *   h(0, 0), is not 0: the law, about no point, would take it for a deviation.
 *
 * @par Algorithm
 * A noise's gain solves the filter DARE (design::kalman). Poles are placed where the Kalman design
 * solves the DARE: place on (Aᵀ, Cᵀ) as design::state_feedback places,
 * then A·M = L, or M placed directly on (A, C·A) on a numerically singular A. A given gain is
 * checked: its entries, then the eigenvalues of its error dynamics on the whole model.
 *
 * @note Compare with MATLAB®'s kalman(sys, Q, R) for a noise, L = place(A', C', p)' with the
 *       current estimator's Mx = mldivide(A, L) for poles, on the model augmented by hand.
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
 * @see design::kalman, the same call for a noise under its searchable name
 */
template<PlantModel P, typename Spec = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr auto observer(const P& sys, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::observer_named<detail::Domain::plant>(detail::plant_of(sys), detail::plant_scalar_t<P>{0}, spec, opts...), opts...);
}

/**
 * @brief Designs the filter for a continuous plant sampled at Ts, on design::kalman's model, its
 *        gain the Kalman gain of a noise density, placed at s-plane poles, or given.
 *
 * The plant is discretized by ZOH at `Ts`, with its delays when the options hold them, and the
 * filter designed on that model as observer(sys, spec, opts…) designs it: the steady-state Kalman
 * gain of the noise, its process noise a density integrated over the period (Van Loan), the
 * readings' variance as it is (see design::kalman(plant, Ts, …)); the poles mapped to
 * z = e^{s·Ts}, so the same poles in rad/s give the same error dynamics at any rate; or the given
 * gain on the sampled model. The options are the discrete form's and mean the same, with the
 * delays on this form only.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto kKf = design::observer(plant, kTs, design::KalmanNoise{.Q = Qc, .R = 1e-4}, design::InputDelay<3>{0.022});
 * constexpr auto kObs = design::observer(plant, kTs, design::ObserverPoles{-30.0, -35.0}, design::InputDelay<3>{0.022});
 * constexpr auto kLate = design::observer(plant, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::OutputDisturbance{}, design::OutputDelay{0.004});
 * @endcode
 *
 * @param sys The continuous plant, a StateSpace or a linearization that carries its operating point.
 * @param Ts The filter's sample period, finite and positive [s]
 * @param spec The gain spec, sized to the plant and the options: a KalmanNoise (Q a density), ObserverPoles or ObserverJordanPoles in the s-plane [rad/s], or an ObserverGain on the sampled model.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the spec's kind on the sampled model, its delay states and d.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: another
 *   disturbance model than an InputDisturbance is a state of the plant held over the period.
 * - `InputDelay`: the filter is on discretize(plant, Ts, design::InputDelay<N>{θ}), the plant then the
 *   delay states v(k−1) … v(k−N) of the inputs still on their way. A Kalman or placed M has no
 *   rows on them (predict shifts the applied input in, the readings do not correct it), and their
 *   error poles are at 0; with an InputDisturbance they carry d's correction. A given M has a row
 *   for each, read as given.
 * - `OutputDelay`: placed, the delay states' error poles are at 0 with the rest, as chains where
 *   there are more of them than readings.
 *
 * @par Errors
 * - `invalid_sample_time`: a discrete `sys`, or a Ts that is not positive and finite.
 * - `invalid_parameter`: a delay discretize refuses: negative, not finite or longer than its delay
 *   states hold.
 *
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 */
template<PlantModel P, typename Spec = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto observer(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::observer_named<detail::Domain::sampled>(detail::plant_of(sys), Ts, spec, opts...), opts...);
}

} // namespace design
} // namespace damp
