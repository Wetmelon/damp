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
 * // the steady-state Kalman gain: designated braces are a noise
 * constexpr auto kf = design::observer(plant, kTs, {.Q = Qc, .R = 1e-4});
 * // a gain placed: plain braces are the error poles, s-plane in rad/s, one per plant state and per disturbance state
 * constexpr auto res = design::observer(plant, kTs, {-30.0, -35.0, -40.0}, design::InputDisturbance{});
 * // a gain given, checked on the model: its error dynamics Schur stable
 * constexpr auto given = design::observer(plant, kTs, design::ObserverGain{.M = M});
 * // discrete plant: z-plane poles
 * constexpr auto res_d = design::observer(plant_d, {0.6, 0.65});
 * static constinit Law<res, float> obs;   // the FixedGainObserver on the design's nonzeros
 * // each tick: auto xhat = obs.step(y, u);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp" // Domain, delays_of, check_delays
#include "damp/controllers/law.hpp"               // IWYU pragma: export
#include "damp/design/disturbance.hpp"            // IWYU pragma: export
#include "damp/design/options.hpp"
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
 * @brief The error poles of a placed filter: design::observer's spec spelled out, and a trailing
 *        option of design::state_feedback and design::mpc in place of KalmanNoise
 *
 * `design::observer(plant, Ts, {-30.0, -35.0, -40.0}, InputDisturbance{})` places a filter's error
 * poles; `design::state_feedback(plant, Ts, weights, ObserverPoles{-40.0, -40.0, -40.0},
 * InputDisturbance{})` gives the law's filter a placed gain where a KalmanNoise gives it the
 * steady-state Kalman gain. Either is the same FixedGainObserver in the current form,
 * x̂[k|k] = x̂[k|k−1] + M·(y − C·x̂[k|k−1] − D·u), on the same model, and the result is the
 * ObserverResult of the placed kind. The poles are the eigenvalues of its error dynamics,
 * e[k|k] = (I − M·C)·A·e[k−1|k−1], the same as those of the predictor error (A − L·C), L = A·M.
 * Any weights take it, LQRWeights, Poles or a Gain.
 *
 * The count is the plant's states plus the disturbance model's (none without one), refused at
 * compile time otherwise. The delay states take theirs at 0: an InputDelay's hold inputs already
 * sent, which the readings do not correct, and a late reading's (OutputDelay) are placed at 0
 * with the rest. A pole that is not finite is refused with invalid_parameter.
 *
 * The list is in the plant's own time domain: rad/s (s-plane) on the sampled form, mapped to
 * z = e^{s·Ts}; z-plane on a discrete plant. Complex poles come as adjacent conjugate pairs,
 * `ObserverPoles{damp::complex{-30.0, 20.0}, damp::complex{-30.0, -20.0}}`, and a real one
 * converts. The count and the scalar are deduced from the entries, with bare braces (a deduction
 * guide over the C array): the first entry's scalar, real or complex, is the list's.
 *
 * @tparam N The poles listed
 * @tparam T Their scalar (the plant's, or converted to it)
 */
template<size_t N, typename T = double>
struct ObserverPoles {
    using option_kind = kind::ObserverPoles; ///< Its kind of design option
    static constexpr size_t listed = N;      ///< The poles it lists
    static_assert(damp::is_floating_point_v<T>, "A pole is a floating-point number or a damp::complex of one: ObserverPoles{-40.0, -40.0}.");

    damp::complex<T> poles[N]{}; ///< The filter's error poles, adjacent conjugate pairs
};

/** @brief ObserverPoles{p, …}: the count from the list, the scalar from its first entry. */
template<typename P, typename... Rest>
ObserverPoles(P, Rest...) -> ObserverPoles<1 + sizeof...(Rest), typename detail::pole_scalar<P>::type>;

/**
 * @struct ObserverGain
 * @brief A filter's innovation gain, given: design::observer's spec in place of a noise or poles,
 *        and a trailing option of design::state_feedback and design::mpc in place of KalmanNoise
 *
 * `design::observer(plant, Ts, ObserverGain{.M = M}, opts…)` runs @c M as the FixedGainObserver's
 * innovation gain in the current form, x̂[k|k] = x̂[k|k−1] + M·(y − C·x̂[k|k−1] − D·u), on the model
 * the options build (the one design::kalman would run). @c M is one row per state of that model,
 * the plant's, then the delay states of an InputDelay and an OutputDelay, then the disturbance
 * model's, and one column per reading, refused at compile time otherwise. The design checks the
 * gain as it checks its own: an entry that is not finite is refused with invalid_parameter,
 * error dynamics (I − M·C)·A that are not Schur stable on the whole model with not_stabilizable,
 * and eigenvalues that do not converge with not_converged. Their eigenvalues are the result's
 * error poles @c e.
 *
 * A gain tuned by hand, carried over from another tool, or designed elsewhere (an H∞ or a
 * loop-shaping filter) deploys this way with the runtime, the Law and the options of the others.
 * The size and the scalar are deduced from @c M: a Matrix gives its own, a scalar is 1 × 1.
 *
 * A gain designed for another period deploys this way too. An encoder read every N control ticks
 * takes predict() each tick and update() only when a reading arrives: the filter on [θ, ω] (and a
 * load, with an InputDisturbance) moves θ̂ by ω̂·Ts on each predict, and a reading corrects θ̂, ω̂
 * and the load together. Between readings the model runs N ticks, A_Ts^N = A_{N·Ts}, so the error
 * from one reading to the next contracts as (I − M·C)·A_{N·Ts}: place the poles at N·Ts and run
 * that M on the tick's model. A gain designed at Ts and updated every N ticks contracts as
 * (I − M·C)·A_Ts^N instead, which is not where its poles were placed. With a reading every tick
 * (N = 1) and two poles at −ω_bw on [θ, ω], M/Ts is the encoder PLL's, kₚ ≈ 2·ω_bw and
 * kᵢ ≈ ω_bw² while ω_bw·Ts is small (EncoderTracker). Readings at no fixed interval want a gain
 * that depends on the time since the last one: a KalmanNoise run as `Law<kRes, T>::Recursive`, the
 * KalmanFilter, whose P grows on each tick without a reading and sizes the next update's gain to
 * match.
 *
 * @code
 * constexpr double kTs = 1e-4;          // the control tick
 * constexpr double kTsRead = 4.0 * kTs; // a reading every 4 ticks
 * constexpr auto at_reading = design::observer(axis, kTsRead, {-40.0, -45.0, -50.0}, design::InputDisturbance{});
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

    Matrix<NX, NY, T> M{}; ///< The innovation gain (MATLAB®'s Mx): x̂ ← x̂ + M (y − C x̂ − D u)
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

/** @brief ObserverPoles: the filter's gain placed there, in the plant's scalar. */
template<typename T, size_t N, typename U>
[[nodiscard]] constexpr PlacedPoles<N, T> observer_spec_of(const ObserverPoles<N, U>& poles) {
    return {pole_list<T>(poles.poles)};
}

/** @brief ObserverGain: the filter's gain given, in the plant's scalar. */
template<typename T, size_t NX, size_t NY, typename U>
[[nodiscard]] constexpr GivenGain<NX, NY, T> observer_spec_of(const ObserverGain<NX, NY, U>& gain) {
    return {gain.M.template as<T>()};
}

/** @brief The delays among the options @p Opts, as delays_of returns them: NoDelay, the InputDelay, or PlantDelays. */
template<typename... Opts>
using delays_t = decltype(delays_of(damp::declval<const Opts&>()...));

/**
 * @brief Whether the filter spec @p Spec fits the model of a filter on this plant with the
 *        options @p Opts: ObserverPoles list the plant's and the disturbance's poles, an
 *        ObserverGain's M is one row per state of the model and one column per reading. A
 *        KalmanNoise is checked by its own size (noise_of), and the walk it reads by
 *        check_disturbance.
 */
template<typename Spec, size_t NX, size_t NU, size_t NY, size_t NW, typename... Opts>
inline constexpr bool filter_spec_sized = [] {
    constexpr size_t ND = disturbance_states_in<NX, NU, NY, NW, Opts...>;
    if constexpr (OptionOf<Spec, kind::ObserverPoles>) {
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
    if constexpr (OptionOf<S, kind::ObserverPoles>) {
        return observer_pole_count<NX + ND, S::listed>();
    } else if constexpr (OptionOf<S, kind::ObserverGain>) {
        return observer_gain_size<filter_states<NX, NU, NY, ND, delays_t<Opts...>>, NY, S::states, S::readings>();
    } else {
        return true;
    }
}

/**
 * @brief design::observer's poles as bare braces, sized from the plant and the options: the N it
 *        places, from the entries `{p, …}`, each real or complex, in any scalar.
 *
 * The parameter's type is never deduced from the argument, so the braces need no type and the
 * count is the design's: a list of another count does not compile (observer_pole_count), where an
 * aggregate of N entries would take a shorter list and fill the rest with poles at 0. The
 * constructor is implicit, as the braces' conversion.
 */
template<size_t N, typename T>
struct PoleList {
    damp::array<damp::complex<T>, N> poles{}; ///< The poles listed, in the plant's scalar

    /** @brief From the entries of bare braces, each a real or complex number. */
    template<typename... P>
        requires(damp::is_constructible_v<damp::complex<T>, const P&> && ...)
    constexpr PoleList(const P&... listed) { // NOLINT(google-explicit-constructor): the braces of a pole list
        if constexpr (observer_pole_count<N, sizeof...(P)>()) {
            size_t i = 0;
            ((poles[i++] = damp::complex<T>(listed)), ...);
        }
    }
};

/** @brief The poles design::observer takes as braces on this plant with the options @p Opts: the plant's states and the disturbance's, never deduced. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, typename... Opts>
using poles_for = damp::type_identity_t<PoleList<NX + disturbance_states_in<NX, NU, NY, NW, Opts...>, T>>;

/** @brief A brace list's poles as the placement takes them. */
template<size_t N, typename T>
[[nodiscard]] constexpr PlacedPoles<N, T> placed_of(const PoleList<N, T>& listed) {
    return {listed.poles};
}

/** @brief The field of NoiseBraces that no number converts to: braces without designators cannot fill it. */
struct DesignatedOnly {};

/**
 * @brief design::observer's noise as bare designated braces, sized from the plant and the
 *        options: KalmanNoise's fields, behind one that plain braces cannot fill
 *
 * `observer(plant, Ts, {.Q = Qc, .R = 0.01})` is a noise and
 * `observer(plant, Ts, {-30.0, -35.0})` a list of poles. A KalmanNoise whose process noise has one
 * input would take the plain list too, its first entries as a 1 × 1 process and measurement
 * noise, and the call would be ambiguous: the leading field, which no number converts to, keeps
 * plain braces out. Designators skip it.
 */
template<size_t NW, size_t NV, typename T>
struct NoiseBraces {
    [[no_unique_address]] DesignatedOnly designated{};                                           ///< Keeps braces without designators out
    Matrix<NW, NW, T>                    Q = required_noise<Matrix<NW, NW, T>, NoiseField::Q>(); ///< KalmanNoise::Q, required
    Matrix<NV, NV, T>                    R = required_noise<Matrix<NV, NV, T>, NoiseField::R>(); ///< KalmanNoise::R, required

    /** @brief The KalmanNoise of these fields. */
    [[nodiscard]] constexpr KalmanNoise<NW, NV, T> noise() const { return {.Q = Q, .R = R}; }
};

/** @brief The noise design::observer takes as designated braces on this plant: plant_noise's sizes, never deduced. */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV>
using noise_braces_for = damp::type_identity_t<NoiseBraces<noise_inputs<NX, NW>, noise_inputs<NY, NV>, T>>;

/**
 * @brief The filter spec among @p opts, for design::state_feedback and design::mpc alike: the
 *        KalmanNoise sized to the plant (noise_of), ObserverPoles' poles or an ObserverGain's gain
 *        in the plant's scalar (observer_spec_of).
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename... Opts>
[[nodiscard]] constexpr auto filter_spec_of(const Opts&... opts) {
    if constexpr (option_count<kind::ObserverPoles, Opts...> > 0) {
        return observer_spec_of<T>(the<kind::ObserverPoles>(opts...));
    } else if constexpr (option_count<kind::ObserverGain, Opts...> > 0) {
        return observer_spec_of<T>(the<kind::ObserverGain>(opts...));
    } else {
        return noise_of<NX, NY, T, NW, NV>(opts...);
    }
}

/**
 * @brief The filter of a design on the model of @p sys with the disturbance model @p spec and the
 *        delays @p delay, from its gain spec @p filter: the Kalman filter of a KalmanNoise
 *        (kalman_design), the filter placed at PlacedPoles (placed_filter_design) or given a
 *        GivenGain (given_filter_design), each the ObserverResult of its kind. design::observer's,
 *        design::state_feedback's and design::mpc's.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Filter, typename Spec, typename Delay>
[[nodiscard]] constexpr auto filter_design(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Filter& filter, const Spec& spec, const Delay& delay) {
    if constexpr (OptionOf<Filter, kind::KalmanNoise>) {
        return kalman_design<D>(sys, Ts, filter, spec, delay);
    } else if constexpr (requires { filter.poles; }) {
        return placed_filter_design<D>(sys, Ts, filter, spec, delay);
    } else {
        return given_filter_design<D>(sys, Ts, filter.M, spec, delay);
    }
}

/** @brief The kind of the gain spec @p Spec: kind::KalmanNoise for a noise, kind::ObserverPoles for poles, kind::ObserverGain for a gain. */
template<typename Spec>
using spec_kind_t = damp::conditional_t<
    OptionOf<Spec, kind::KalmanNoise>,
    kind::KalmanNoise,
    damp::conditional_t<OptionOf<Spec, kind::ObserverPoles> || requires { damp::declval<const Spec&>().poles; }, kind::ObserverPoles, kind::ObserverGain>>;

/**
 * @brief design::observer for a gain placed (PlacedPoles) or given (GivenGain) with its trailing
 *        options, in the plant's own domain (@p D plant) or at @p Ts: the filter on the Kalman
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
        const auto kf = filter_design<D>(noise_model(sys), Ts, filter, option<kind::Disturbance>(NoDisturbance{}, opts...), delay);
        return recording_innovation<Opts...>(measured_filter<D>(kf, sys, Ts, measured, delay));
    }
}

/** @brief The compile error of design::observer with something else, or nothing, where its gain spec goes (@p kGiven false). */
template<bool kGiven>
consteval void check_spec_given() {
    static_assert(
        kGiven,
        "observer takes its gain spec as the argument after the plant (and Ts): observer(plant, [Ts,] spec, opts...), the spec a KalmanNoise {.Q = ..., .R = ...} "
        "for the steady-state Kalman gain, ObserverPoles {p, ...} for a gain placed there, or an ObserverGain{.M = ...} for a gain given."
    );
}

/**
 * @brief design::observer with a gain spec spelled out (a KalmanNoise, ObserverPoles or an
 *        ObserverGain), in the plant's own domain (@p D plant) or at @p Ts: checked against the
 *        model the options build, then designed as bare braces of the same spec would be.
 *        Anything else where the spec goes does not compile.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename... Opts>
[[nodiscard]] constexpr auto observer_named(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Spec& spec, const Opts&... opts) {
    constexpr bool kSpec = OptionOf<Spec, kind::KalmanNoise> || OptionOf<Spec, kind::ObserverPoles> || OptionOf<Spec, kind::ObserverGain>;
    check_spec_given<kSpec>();
    if constexpr (!kSpec) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return KalmanResult<NX, NU, NY, T>{}; // the message says why: nothing further
    } else if constexpr (OptionOf<Spec, kind::KalmanNoise>) {
        check_noise_size<NX, NY, T, NW, NV, Spec>();
        if constexpr (damp::is_same_v<Spec, plant_noise<NX, NY, T, NW, NV>>) {
            return kalman_with<D>(sys, Ts, spec, opts...);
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
        return observer_with<D>(sys, Ts, observer_spec_of<T>(spec), opts...);
    }
}

/** @brief The compile-time check of a law's filter: at most one spec among its options (design::state_feedback, design::mpc). */
template<typename... Opts>
consteval void check_one_filter() {
    static_assert(filter_specs_in<Opts...> <= 1, "One filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, or an ObserverGain for one given, not two.");
}

} // namespace detail

/**
 * @brief The filter design on a discrete plant: the FixedGainObserver on the model the options
 *        build, its gain the steady-state Kalman gain of a noise, placed at error poles (z-plane),
 *        or given
 *
 * One call for every filter gain; the spec is the argument after the plant, positional, and sizes
 * itself from the plant and the options, so bare braces take it:
 * - `{.Q = Q, .R = R}` (designated braces, or KalmanNoise{…}): the steady-state
 *   Kalman gain, design::kalman's design, its result the KalmanResult with Q, R and P∞. See
 *   design::kalman for the filter DARE and the noise.
 * - `{p, …}` (plain braces, or ObserverPoles{…} in any scalar): the gain placed at the error poles
 *   eig((I − M·C)·A), one per plant state and per state of the disturbance model, real entries
 *   converting, complex ones in adjacent conjugate pairs; another count does not compile. A plain
 *   list is poles on any plant, even one whose KalmanNoise has 1 × 1 fields that would take it. Where
 *   the Kalman design solves the filter DARE for the gain, this one places it (detail::place_filter_gain:
 *   place on (Aᵀ, Cᵀ) by Kautsky–Nichols–Van Dooren, then A M = L, or M placed directly on
 *   (A, C·A) on a numerically singular A).
 * - ObserverGain{.M = M}: the gain given, one row per state of the model and one column per
 *   reading, checked: an entry that is not finite is refused with invalid_parameter, error
 *   dynamics (I − M·C)·A that are not Schur stable with not_stabilizable.
 *
 * The filter is the current estimator, x̂[k|k] = x̂[k|k−1] + M·(y − C·x̂[k|k−1] − D·u), its error
 * after an update e[k|k] = (I − M·C)·A·e[k−1|k−1]; its poles, those of the predictor error
 * A − L·C with L = A·M, are the result's @c e for every kind.
 *
 * @p opts trail in any order, at most one of each kind. A gain spec among them (a KalmanNoise,
 * ObserverPoles or an ObserverGain) does not compile, with a message of its own: it is the argument
 * after the plant.
 * - A disturbance model (InputDisturbance, OutputDisturbance, PlantDisturbance, CustomDisturbance):
 *   the filter is on [x; d], d after the plant's states; poles listed are the plant's then d's.
 *   ND ≤ NY, or it does not compile; an augment the readings do not observe is refused with
 *   not_detectable (a noise) or not_placeable (poles). A noise's Kalman gain reads d's random walk
 *   from the model's .walk, and a model without one does not compile with it; poles and a given
 *   gain do not read it.
 * - MeasuredDisturbance{.Bd}: a disturbance read each tick, a known input after u: the model's B is
 *   [B, B_d] and D is [D, 0], the gain the same without it. Predict with [u; d].
 * - InnovationRecord{}: the runtime keeps its last innovation for innovation(); without it a
 *   `constexpr` design's Law and ::Tunable hold none (InnovationRecord).
 *
 * The result is the ObserverResult of the spec's kind on the filter's model, so
 * `FixedGainObserver obs{res}` and `Law<kRes, T>` deploy any of them; `Law<kRes, T>::Recursive`,
 * the recursive KalmanFilter, is the Kalman kind's only (a placed or given gain has no noise to
 * propagate). A delay among this form's options is refused at compile time: a delay is sampled
 * with the continuous plant (observer(plant, Ts, spec, opts…)).
 *
 * Status, in the order checked: for poles, invalid_parameter for a pole that is not finite comes
 * first; then invalid_sample_time for a plant that is not discrete, bad_weights for a non-finite
 * model entry or measured channel; then the spec's: design::kalman's for a noise; not_placeable
 * for an unobservable mode or a spectrum that cannot be placed (a pole repeated more than NY
 * times, complex poles not in adjacent conjugate pairs), singular for a rank-deficient C;
 * invalid_parameter for a given entry that is not finite, not_stabilizable for a given gain whose
 * error dynamics are not stable, not_converged when their eigenvalues do not converge.
 *
 * @note Compare with MATLAB®'s kalman(sys, Q, R) for a noise, L = place(A', C', p)' with the
 *       current estimator's Mx = A \ L for poles, on the model augmented by hand.
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
 * @see design::kalman, the same call for a noise under its searchable name
 *
 * @param sys   Discrete plant (Ts > 0)
 * @param noise The noise, as designated braces (this overload), sized from the plant and the options
 * @param opts  A disturbance model and a MeasuredDisturbance, each or none
 * @return The ObserverResult of the spec's kind on the filter's model: M, L, e and status, and with a noise Q, R and P
 */
template<PlantModel P, size_t NX = detail::plant_states<P>, size_t NU = detail::plant_inputs<P>, size_t NY = detail::plant_outputs<P>, typename T = detail::plant_scalar_t<P>, size_t NW = detail::plant_shape<detail::plant_t<P>>::NW, size_t NV = detail::plant_shape<detail::plant_t<P>>::NV, typename... Opts>
[[nodiscard]] constexpr auto observer(const P& sys, const damp::type_identity_t<detail::noise_braces_for<NX, NY, T, NW, NV>>& noise, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::kalman_with<detail::Domain::plant>(detail::plant_of(sys), T{0}, noise.noise(), opts...), opts...);
}

/** @brief The filter placed at the error poles @p poles, z-plane, on a discrete plant, as plain braces `{p, …}`: as observer(sys, spec, opts…). */
template<PlantModel P, size_t NX = detail::plant_states<P>, size_t NU = detail::plant_inputs<P>, size_t NY = detail::plant_outputs<P>, typename T = detail::plant_scalar_t<P>, size_t NW = detail::plant_shape<detail::plant_t<P>>::NW, size_t NV = detail::plant_shape<detail::plant_t<P>>::NV, typename... Opts>
[[nodiscard]] constexpr auto observer(const P& sys, const damp::type_identity_t<detail::poles_for<NX, NU, NY, T, NW, Opts...>>& poles, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::observer_with<detail::Domain::plant>(detail::plant_of(sys), T{0}, detail::placed_of(poles), opts...), opts...);
}

/**
 * @brief The filter design on a discrete plant, its spec spelled out: KalmanNoise{…}, ObserverPoles{…}
 *        in any scalar, or ObserverGain{.M}, as observer(sys, spec, opts…). Anything else does not
 *        compile, its message saying what the spec's place takes, nor does a spec not sized to the plant.
 */
template<PlantModel P, size_t NX = detail::plant_states<P>, size_t NU = detail::plant_inputs<P>, size_t NY = detail::plant_outputs<P>, typename T = detail::plant_scalar_t<P>, size_t NW = detail::plant_shape<detail::plant_t<P>>::NW, size_t NV = detail::plant_shape<detail::plant_t<P>>::NV, typename Spec, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr auto observer(const P& sys, const Spec& spec, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::observer_named<detail::Domain::plant>(detail::plant_of(sys), T{0}, spec, opts...), opts...);
}

/**
 * @brief The filter design for a continuous plant sampled at @p Ts: the noise a density, the poles
 *        s-plane in rad/s, on the model design::kalman(plant, Ts, …) is on
 *
 * The plant is discretized by ZOH at @p Ts, with its delays when the options hold them, and the
 * filter designed on that model as observer(sys, spec, opts…) designs it: the steady-state Kalman
 * gain of the noise, its process noise a density integrated over the period (Van Loan), the
 * readings' variance as it is (see design::kalman(plant, Ts, …)); the poles mapped to
 * z = e^{s·Ts}, so the same poles in rad/s give the same error dynamics at any rate; or the given
 * gain on the sampled model. A discrete @p sys, or a Ts that is not positive and finite, is
 * refused with invalid_sample_time.
 *
 * @p opts trail in any order, at most one of each kind:
 * - A disturbance model, as on the discrete form: InputDisturbance adds to u, so with an InputDelay
 *   it reaches the plant through the delay states; another disturbance model's d is a state of the plant held
 *   over the period (CustomDisturbance's B_d continuous, ZOH'd with the plant).
 * - MeasuredDisturbance{.Bd}: B_d continuous, ZOH'd with the plant, none on the input's delay
 *   states, and on a late reading's what the plant moved under it until the reading was taken.
 * - InputDelay<N>{θ}: the filter is on discretize(plant, Ts, InputDelay<N>{θ}), the plant then
 *   the delay states v(k−1) … v(k−N) of the inputs still on their way. A Kalman or placed M has
 *   no rows on them (predict shifts the applied input in, the readings do not correct it), and
 *   their error poles are at 0; with an InputDisturbance they carry d's correction. A given M has
 *   a row for each, read as given.
 * - OutputDelay<M>{θ}: each reading arrives θ late (one θ, or a ColVec of one per output); the
 *   filter carries the readings already taken in M delay states per output, and update(y) takes
 *   the reading as it arrives. Placed, their error poles are at 0 with the rest: with several
 *   readings a pole is placed at most NY times, so two or more delay states per reading are
 *   refused with not_placeable.
 * - InnovationRecord{}: as on the discrete form.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto kf = design::observer(plant, kTs, {.Q = Qc, .R = 1e-4}, InputDelay<3>{0.022});
 * constexpr auto obs = design::observer(plant, kTs, {-30.0, -35.0}, InputDelay<3>{0.022});
 * constexpr auto late = design::observer(plant, kTs, {-30.0, -35.0, -40.0}, design::OutputDisturbance{}, OutputDelay{0.004});
 * @endcode
 *
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 *
 * @param sys   Continuous plant (sys.Ts = 0)
 * @param Ts    [s] Sampling time of the filter
 * @param noise The noise, as designated braces (this overload): Q a density, R the covariance of each sample's readings
 * @param opts  A disturbance model, a MeasuredDisturbance, an InputDelay and an OutputDelay, each or none
 * @return The ObserverResult of the spec's kind on the sampled model, its delay states and d
 */
template<PlantModel P, size_t NX = detail::plant_states<P>, size_t NU = detail::plant_inputs<P>, size_t NY = detail::plant_outputs<P>, typename T = detail::plant_scalar_t<P>, size_t NW = detail::plant_shape<detail::plant_t<P>>::NW, size_t NV = detail::plant_shape<detail::plant_t<P>>::NV, typename... Opts>
[[nodiscard]] constexpr auto observer(
    const P&                                                                  sys,
    damp::type_identity_t<T>                                                  Ts,
    const damp::type_identity_t<detail::noise_braces_for<NX, NY, T, NW, NV>>& noise,
    const Opts&... opts
) {
    return detail::filter_about<Opts...>(sys, detail::kalman_with<detail::Domain::sampled>(detail::plant_of(sys), Ts, noise.noise(), opts...), opts...);
}

/** @brief The filter placed at the error poles @p poles, s-plane in rad/s, for a continuous plant sampled at @p Ts, as plain braces `{p, …}`: as observer(sys, Ts, spec, opts…). */
template<PlantModel P, size_t NX = detail::plant_states<P>, size_t NU = detail::plant_inputs<P>, size_t NY = detail::plant_outputs<P>, typename T = detail::plant_scalar_t<P>, size_t NW = detail::plant_shape<detail::plant_t<P>>::NW, size_t NV = detail::plant_shape<detail::plant_t<P>>::NV, typename... Opts>
[[nodiscard]] constexpr auto observer(
    const P&                                                                    sys,
    damp::type_identity_t<T>                                                    Ts,
    const damp::type_identity_t<detail::poles_for<NX, NU, NY, T, NW, Opts...>>& poles,
    const Opts&... opts
) {
    return detail::filter_about<Opts...>(sys, detail::observer_with<detail::Domain::sampled>(detail::plant_of(sys), Ts, detail::placed_of(poles), opts...), opts...);
}

/**
 * @brief The filter design for a continuous plant sampled at @p Ts, its spec spelled out:
 *        KalmanNoise{…}, ObserverPoles{…} in any scalar, or ObserverGain{.M}, as
 *        observer(sys, Ts, spec, opts…). Anything else, or a spec not sized to the plant, does not
 *        compile.
 */
template<PlantModel P, size_t NX = detail::plant_states<P>, size_t NU = detail::plant_inputs<P>, size_t NY = detail::plant_outputs<P>, typename T = detail::plant_scalar_t<P>, size_t NW = detail::plant_shape<detail::plant_t<P>>::NW, size_t NV = detail::plant_shape<detail::plant_t<P>>::NV, typename Spec, typename... Opts>
[[nodiscard]] constexpr auto observer(const P& sys, damp::type_identity_t<T> Ts, const Spec& spec, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::observer_named<detail::Domain::sampled>(detail::plant_of(sys), Ts, spec, opts...), opts...);
}

/** @brief Refuses design::observer(plant, Ts) with no gain spec. Does not compile. */
template<PlantModel P, size_t NX = detail::plant_states<P>, size_t NU = detail::plant_inputs<P>, size_t NY = detail::plant_outputs<P>, typename T = detail::plant_scalar_t<P>, size_t NW = detail::plant_shape<detail::plant_t<P>>::NW, size_t NV = detail::plant_shape<detail::plant_t<P>>::NV>
constexpr auto observer(const P& sys, damp::type_identity_t<T> Ts) {
    detail::check_spec_given<sizeof(T) == 0>(); // no spec: never given
    static_cast<void>(sys);
    static_cast<void>(Ts);
    return KalmanResult<NX, NU, NY, T>{};
}

} // namespace design
} // namespace damp
