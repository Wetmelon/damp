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
 * model, a measured disturbance, the delays, a box on the disturbance's estimate). design::kalman(plant,
 * [Ts,] noise, opts…) is its searchable name for a KalmanNoise. The result is ObserverResult with the
 * spec's kind in its type, KalmanResult for a noise:
 *
 * @code
 * using namespace damp;
 * constexpr double     kTs = 0.01;
 * // a cart: position and speed, position read
 * constexpr StateSpace kPlant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * constexpr auto       kPlantD = *discretize(kPlant, kTs); // the same cart, sampled
 * // the steady-state Kalman gain of a noise: Q a density on the states, R each reading's variance
 * constexpr auto kKf = design::observer(kPlant, kTs, design::KalmanNoise{.Q = Matrix{{0.0, 0.0}, {0.0, 1.0}}, .R = 1e-4});
 * // a gain placed at the error poles, s-plane in rad/s, one per plant state and per disturbance state
 * constexpr auto kRes = design::observer(
 *     kPlant, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});
 *
 * // a gain given, checked on the model: its error dynamics Schur stable
 * constexpr auto kGiven = design::observer(kPlantD, design::ObserverGain{.M = Matrix{{0.5}, {5.0}}});
 * // discrete plant: z-plane poles
 * constexpr auto kResD = design::observer(kPlantD, design::ObserverPoles{0.6, 0.65});
 * static constinit Law<kRes, float> obs; // the FixedGainObserver on the design's nonzeros
 *
 * // Each tick, with the position read and the force applied over the period before it
 * float tick(float position, float u_last) {
 *     const auto x_hat = obs.step(ColVec{position}, ColVec{u_last}); // [position, speed, load]
 *     return x_hat(2);
 * }
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/poles.hpp" // detail::pole_scalar, detail::pole_list
#include "damp/estimation/detail/placed_filter.hpp"
#include "damp/estimation/fixed_gain_observer.hpp" // IWYU pragma: export
#include "damp/estimation/kalman.hpp"              // IWYU pragma: export
#include "damp/law.hpp"                            // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

/**
 * @struct ObserverPoles
 * @brief Places a filter's error poles, as a Luenberger observer's, in place of a KalmanNoise's
 *        Kalman gain.
 *
 * `design::observer` takes it as its spec, the argument after the plant (and Ts):
 * `design::observer(plant, kTs, ObserverPoles{-30.0, -35.0, -40.0}, InputDisturbance{})`.
 * `design::state_feedback` and `design::mpc` take it among their trailing options in place of a
 * KalmanNoise, with any spec of the law's own gain (an LQRCost, Poles, or a Gain):
 * `design::state_feedback(plant, kTs, LQRCost{.Q = Q, .R = R}, ObserverPoles{-40.0, -40.0, -40.0}, InputDisturbance{})`.
 * Either way the filter is the FixedGainObserver in the current form,
 * @f$\hat x[k|k] = \hat x[k|k-1] + M(y - C\hat x[k|k-1] - D u)@f$, on the model the Kalman design would
 * use, and the result is the ObserverResult of the placed kind. The poles are the eigenvalues of its
 * error dynamics, @f$e[k|k] = (I - M C) A\, e[k-1|k-1]@f$. They are also those of the predictor error
 * (A − L·C), with L = A·M.
 *
 * List one pole per plant state and one per state of the disturbance model. Another count does not
 * compile. The delay states of an InputDelay and an OutputDelay take theirs at 0. A pole that is not
 * finite is refused (`DesignStatus::invalid_parameter`).
 *
 * The poles are in the plant's own time domain: s-plane poles [rad/s] on a continuous plant, mapped to
 * @f$z = e^{s T_s}@f$, and z-plane poles on a discrete one. Complex poles come as adjacent conjugate pairs,
 * `ObserverPoles{damp::complex{-30.0, 20.0}, damp::complex{-30.0, -20.0}}`, and a real entry converts.
 * The count is deduced from the list, and the scalar from its first entry.
 *
 * @tparam N The number of poles listed
 * @tparam T Their scalar, which the design converts to the plant's
 */
template<size_t N, typename T = double>
struct ObserverPoles {
    using option_kind = kind::ObserverPoles; ///< Design option kind
    static constexpr size_t listed = N;      ///< The number of poles it lists
    static_assert(damp::is_floating_point_v<T>, "A pole is a floating-point number or a damp::complex of one: ObserverPoles{-40.0, -40.0}.");

    damp::complex<T> poles[N]{}; ///< The filter's error poles, complex ones as adjacent conjugate pairs: s-plane [rad/s] on a continuous plant, z-plane on a discrete one
};

/** @brief ObserverPoles{p, …}: the count from the list, the scalar from its first entry. */
template<typename P, typename... Rest>
ObserverPoles(P, Rest...) -> ObserverPoles<1 + sizeof...(Rest), typename detail::pole_scalar<P>::type>;

/**
 * @struct ObserverJordanPoles
 * @brief Places a filter's error poles with a chosen Jordan structure, and spends the freedom of
 *        several readings on a chosen objective.
 *
 * It is the dual of JordanPoles, and is taken wherever ObserverPoles is:
 * `design::observer(plant, kTs, ObserverJordanPoles{.blocks = {JordanBlock{-30.0, 2}, JordanBlock{-40.0}}})`.
 * The blocks' sizes must add up to the number of poles ObserverPoles would list: the plant's states plus
 * the disturbance model's. The design checks the sum (`invalid_parameter` otherwise). The poles are in
 * the same time domain as those of ObserverPoles. A pole takes at most one block per reading, and the
 * blocks' sizes are held against the model's observability indices, as those of JordanPoles are against
 * the controllability indices. The delay states take their poles at 0, in the least defective structure.
 *
 * The structure and the objective are those of the predictor error (A − L·C). The error after an update,
 * (I − M·C)·A, has the same eigenvalues and the same structure.
 *
 * @tparam NB The number of blocks listed
 * @tparam T  Their scalar, which the design converts to the plant's
 */
template<size_t NB, typename T = double>
struct ObserverJordanPoles {
    using option_kind = kind::ObserverPoles; ///< Design option kind

    JordanBlock<T> blocks[NB]{}; ///< The Jordan blocks; their sizes add up to the number of error poles placed

    /**
     * @brief What the freedom of several readings is spent on: Separated (the default, as ObserverPoles
     *        places), or a search for the lowest ConditionNumber or DepartureFromNormality.
     */
    JordanObjective objective{JordanObjective::Separated};

    T objective_weight{1}; ///< Weight of a searched objective, in [0, 1]; the rest weights the predictor gain's size ‖L‖² (1, the default, leaves the gain's size free)
};

/** @brief ObserverJordanPoles{.blocks = {…}, …}: the count and the scalar from the blocks. */
template<size_t NB, typename T, typename... Rest>
ObserverJordanPoles(const JordanBlock<T> (&)[NB], Rest...) -> ObserverJordanPoles<NB, T>;

/**
 * @struct ObserverGain
 * @brief Gives a filter's innovation gain M directly, in place of a noise or poles.
 *
 * `design::observer` takes it as its spec, the argument after the plant (and Ts).
 * `design::state_feedback` and `design::mpc` take it among their trailing options in place of a
 * KalmanNoise. `design::observer(plant, Ts, ObserverGain{.M = M}, opts…)` runs M as the innovation gain
 * of the FixedGainObserver, in the current form
 * @f$\hat x[k|k] = \hat x[k|k-1] + M(y - C\hat x[k|k-1] - D u)@f$, on the model the options build, which
 * is the one `design::kalman` would use.
 *
 * M has one row per state of that model (the plant's, then the delay states of an InputDelay and an
 * OutputDelay, then the disturbance model's) and one column per reading. Another size does not compile.
 * The design checks the gain, and the eigenvalues of its error dynamics (I − M·C)·A are the result's
 * error poles `e`. It refuses an entry that is not finite (`DesignStatus::invalid_parameter`), error
 * dynamics that are not Schur stable on the whole model (`not_stabilizable`), and eigenvalues that do not
 * converge (`not_converged`).
 *
 * Use it for a gain tuned by hand, carried over from another tool, or designed elsewhere (an H∞ or a
 * loop-shaping filter). It deploys with the same runtime, `Law`, and options as the others. The size and
 * the scalar are deduced from M, and a scalar is 1 × 1.
 *
 * It also serves a sensor read every N control ticks, such as an encoder. Call `predict()` each tick and
 * `update()` only when a reading arrives. On [θ, ω], and on a load with an InputDisturbance, each predict
 * moves θ̂ by ω̂·Ts, and a reading corrects θ̂, ω̂, and the load together. Between readings the model runs
 * N ticks, @f$A_{T_s}^N = A_{N T_s}@f$, so the error from one reading to the next contracts as
 * @f$(I - M C) A_{N T_s}@f$. Place the poles in a design at the period N·Ts, then give its M to a design
 * at Ts. A gain designed at Ts and updated every N ticks contracts as @f$(I - M C) A_{T_s}^N@f$ instead,
 * and its poles are not where they were placed.
 *
 * With a reading every tick (N = 1) and two poles at @f$-\omega_{bw}@f$ on [θ, ω], M/Ts gives the gains of
 * an encoder PLL, @f$k_p \approx 2\omega_{bw}@f$ and @f$k_i \approx \omega_{bw}^2@f$ while
 * @f$\omega_{bw} T_s@f$ is small (see EncoderTracker).
 *
 * Readings at no fixed interval need a gain that depends on the time since the last one. Use a
 * KalmanNoise, and run it as `Law<kRes, T>::Recursive`, the KalmanFilter: its P grows on each tick without
 * a reading, and sizes the next update's gain to match.
 *
 * @code
 * constexpr double kTs = 1e-4;          // control tick
 * constexpr double kTsRead = 4.0 * kTs; // reading every 4 ticks
 * constexpr auto at_reading = design::observer(
 *     axis, kTsRead, design::ObserverPoles{-40.0, -45.0, -50.0}, design::InputDisturbance{});
 *
 * constexpr auto encoder = design::observer(
 *     axis, kTs, design::ObserverGain{.M = at_reading.M}, design::InputDisturbance{});
 *
 * static constinit Law<encoder, float> enc;
 * // each tick: if (reading) { enc.update(ColVec{theta}); } u = law(enc.state_estimate()); enc.predict(ColVec{u});
 * @endcode
 *
 * @tparam NX The states of the filter's model: the rows of M
 * @tparam NY The readings: the columns of M
 * @tparam T  The scalar, which the design converts to the plant's
 */
template<size_t NX, size_t NY, typename T = double>
struct ObserverGain {
    using option_kind = kind::ObserverGain; ///< Design option kind
    static constexpr size_t states = NX;    ///< The rows of M: the states of the filter's model
    static constexpr size_t readings = NY;  ///< The columns of M: the readings
    static_assert(damp::is_floating_point_v<T>, "An ObserverGain's M is a Matrix of floating-point entries, or one floating-point number.");

    /**
     * @brief The innovation gain of the current form (MATLAB®'s Mx), one row per state of the filter's
     *        model and one column per reading: x̂ ← x̂ + M(y − C·x̂ − D·u).
     */
    Matrix<NX, NY, T> M{};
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
    return {damp::as<T>(gain.M)};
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
 *        KalmanNoise sized to the plant (noise_of), ObserverPoles' poles, or an ObserverGain's gain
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
 *        (kalman_design), the filter placed at PlacedPoles (placed_filter_design), or given a
 *        GivenGain (given_filter_design), each the ObserverResult of its kind. design::observer's,
 *        design::state_feedback's and design::mpc's. @p model is the model of @p sys with @p delay
 *        when the caller has sampled it already (sampled_model(sys, Ts, D, delay), as a law's design
 *        has for its own), else null: the filter's design samples it. @p channels are the
 *        disturbance model's channels on it when the caller has worked them out
 *        (model_channels, as a law's design has for its target), else null.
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
    constexpr bool kModelFits = check_filter_options<Opts...>() && check_delays<D, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, Walk::unread, Opts...>();
    const auto     delay = delays_of(opts...);
    const auto     measured = measured_of<NX, T>(opts...);
    if constexpr (!kModelFits) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(filter);
        static_cast<void>(delay);
        static_cast<void>(measured);
        return ObserverResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY, .nw = 0, .nv = 0}, T, spec_kind_t<Filter>>{}; // the message says why: nothing further
    } else {
        const auto kf = filter_design<D>(noise_model(sys), Ts, filter, option<kind::Disturbance>(detail::Absent{}, opts...), delay);
        return measured_filter<D>(kf, sys, Ts, measured, delay);
    }
}

/** @brief The kinds design::observer's spec takes: a KalmanNoise, ObserverPoles, or an ObserverGain, by its type. */
using observer_spec = spec_set<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>;

/**
 * @brief design::observer once its spec is read (a KalmanNoise, ObserverPoles, or an ObserverGain),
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
        return KalmanResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY}, T>{}; // the message says why: nothing further
    } else if constexpr (OptionOf<Spec, kind::KalmanNoise>) {
        if constexpr (check_noise_size<NX, NY, T, NW, NV, Spec>()) {
            return kalman_with<D>(sys, Ts, damp::as<T>(spec), opts...);
        } else {
            static_cast<void>(sys);
            static_cast<void>(Ts);
            (static_cast<void>(opts), ...);
            return KalmanResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY}, T>{}; // the message says why: nothing further
        }
    } else if constexpr (!filter_spec_sized<Spec, NX, NU, NY, NW, Opts...>) {
        static_cast<void>(check_filter_spec_size<Spec, NX, NU, NY, NW, Opts...>());
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return ObserverResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY, .nw = 0, .nv = 0}, T, typename Spec::option_kind>{}; // the message says why: nothing further
    } else {
        return observer_with<D>(sys, Ts, observer_spec_of<T, NX + disturbance_states_in<NX, NU, NY, NW, Opts...>>(spec), opts...);
    }
}

} // namespace detail

/**
 * @brief Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise,
 *        placed at z-plane error poles, or given.
 *
 * Designs a state observer, which estimates a plant's states from its readings with a constant gain. The
 * filter is a FixedGainObserver on the model that the plant and the options build. One call designs
 * it for every kind of gain. The gain spec is the argument after the plant, and its type says which kind
 * it is. `design::kalman` is this call for a noise, under the name you would search for. The result is the
 * ObserverResult of the spec's kind, and `FixedGainObserver obs{res}` or `Law<kRes, T>` deploys any of
 * them. Only the Kalman kind also deploys as the recursive KalmanFilter (`Law<kRes, T>::Recursive`), since
 * a placed or given gain has no noise to propagate.
 *
 * The spec is one of four. Each takes any scalar, converted to the plant's, and is sized to the plant and
 * the options. Another size does not compile, and neither do bare braces:
 *
 * - `KalmanNoise{.Q, .R}`: the steady-state Kalman gain. The result is the KalmanResult, with Q, R, and
 *   P∞. See `design::kalman` for the filter DARE and the noise.
 * - `ObserverPoles{p, …}`: the gain that places the error poles eig((I − M·C)·A), one per plant state and
 *   per state of the disturbance model. Real entries convert, and complex ones come in adjacent conjugate
 *   pairs.
 * - `ObserverJordanPoles{.blocks, …}`: the same poles as Jordan blocks, with a structure you choose and a
 *   choice of what the freedom of several readings is spent on.
 * - `ObserverGain{.M = M}`: the gain you give, one row per state of the filter's model and one column per
 *   reading. The design checks that its error dynamics are Schur stable.
 *
 * The filter is the current estimator,
 * @f$\hat x[k|k] = \hat x[k|k-1] + M(y - C\hat x[k|k-1] - D u)@f$. Its error after an update is
 * @f$e[k|k] = (I - M C) A\, e[k-1|k-1]@f$. The poles of that error, which are also those of the predictor
 * error A − L·C with L = A·M, are the result's `e` for every kind.
 *
 * This form takes a discrete plant (Ts > 0), and the poles in the z-plane. A gain spec among the trailing
 * options does not compile. A refused design has the status of the first check that fails, in this order:
 * a pole that is not finite, the plant's sample time, the model's entries, then the spec's own checks.
 *
 * The plant is a StateSpace or a linearization, the result of `design::linearize`, which carries its
 * operating point. A design about a point, the linearization's or an OperatingPoint option's, keeps it as
 * the result's `operating_point`. Its runtime takes absolute readings and inputs and reports an absolute
 * estimate (FixedGainObserver). A linearization that failed is refused with its own status.
 *
 * @param sys The discrete plant, a StateSpace or a linearization that carries its operating point.
 * @param spec The gain spec, sized to the plant and the options: a KalmanNoise (Q the process covariance per step), ObserverPoles or ObserverJordanPoles in the z-plane, or an ObserverGain.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the spec's kind on the filter's model: M, L, the error poles e, and the status, and with a noise Q, R, and P.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the filter
 *   estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles,
 *   then those of d. ND ≤ NY, else it does not compile.
 * - `MeasuredDisturbance`: the known d is an input after u, and the model's D is [D, 0]. The gain is the
 *   same without it. Predict with [u; d].
 * - `OperatingPoint`: the result carries the point as `operating_point`, on the filter's model before the
 *   disturbance. The runtime forms u − u_op and y − y_op itself, and its estimate is absolute.
 * - `DisturbanceLimits`: the result holds the box as `limits.disturbance`, and each runtime of it clamps d̂
 *   into the box after each update: FixedGainObserver, and on a design with a KalmanNoise the recursive
 *   KalmanFilter too. The gain is the same without it.
 * - `InitialEstimate`: x̂₀ of the runtime, as its `reset(x0)` takes it: one entry per state of the model
 *   before the disturbance (the plant's, an InputDelay's delay states, and an OutputDelay's late
 *   readings), or one per state with d̂₀ last.
 * - `InitialCovariance`: with a KalmanNoise only, P₀ of the recursive KalmanFilter in place of P. A gain
 *   placed or given has no covariance, and it does not compile.
 *
 * @par Errors
 * - `invalid_parameter`: a pole is not finite, which is checked first; the blocks of an
 *   ObserverJordanPoles do not add up to the poles the filter places; its `objective_weight` is outside
 *   [0, 1], or is below 1 with no objective to weight (`Separated`); an entry of a given gain is not
 *   finite; the operating point or an InitialEstimate has an entry that is not finite; an InitialCovariance
 *   is not positive semidefinite and finite; or the DisturbanceLimits is not a box.
 * - `invalid_sample_time`: the plant is not discrete. A continuous one takes `observer(plant, Ts, …)`.
 * - `non_finite_model`: an entry of the model or of a measured channel is not finite.
 * - `not_placeable`: the poles are on a mode the readings do not observe, a disturbance model's d among
 *   them, or a complex pole comes without its conjugate. With ObserverJordanPoles, also more blocks at a
 *   pole than readings, or a structure the plant does not admit. Also when the gain misses the poles by
 *   more than 5 % for rounding, as it can where the plant's modes are many decades apart or the readings
 *   barely show one: leave the fast modes out of the model, or design in double.
 * - `singular`: poles on a plant whose C is rank-deficient.
 * - `not_stabilizable`: the error dynamics (I − M·C)·A of a given gain are not Schur stable on the whole
 *   model.
 * - `not_converged`: the eigenvalues of a given gain's error dynamics do not converge.
 * - `not_detectable`: a noise on a disturbance model whose d the readings do not detect. Otherwise a noise
 *   is refused as `design::kalman` refuses it.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium of its model
 *   (`LinearizationResult::drift`). The filter would predict no motion at x_op under u_op, where the model
 *   moves.
 * - `output_offset`: the plant is a linearization without an OperatingPoint, and its output at the
 *   origin, h(0, 0), is not 0. The filter, about no point, would take that offset for a deviation.
 *
 * @par Algorithm
 * A noise's gain solves the filter DARE (see `design::kalman`). Poles are placed on the dual pair
 * (Aᵀ, Cᵀ), as `design::state_feedback` places them, which gives the predictor gain L. The innovation gain
 * M then solves A·M = L. On a numerically singular A, M is placed directly on (A, C·A) instead. A given
 * gain is checked: its entries, then the eigenvalues of its error dynamics on the whole model.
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
 * @brief Designs the filter for a continuous plant sampled at Ts, its gain the Kalman gain of a noise
 *        density, placed at s-plane poles, or given.
 *
 * The plant is discretized by ZOH at Ts, with its delays when the options hold them, and the filter is
 * designed on that model as `observer(sys, spec, opts…)` designs it. The spec is read in continuous time:
 *
 * - The process noise of a KalmanNoise is a density, which the design integrates over the period (Van
 *   Loan). Its R is the covariance of each sample's readings, used as it is (see
 *   `design::kalman(plant, Ts, …)`).
 * - ObserverPoles and ObserverJordanPoles are in rad/s, mapped to @f$z = e^{s T_s}@f$, so the same poles give the
 *   same error dynamics at any rate.
 * - An ObserverGain is the exception: its M is the gain on the sampled model.
 *
 * The options are the discrete form's and mean the same, and this form also takes the delays.
 *
 * @code
 * // A mass on a spring, its position read: x = [position, speed], u = force per unit mass
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace kPlant{.A = Matrix{{0.0, 1.0}, {-4.0, -0.4}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * // The error poles in rad/s: one per state, then one for the load that an InputDisturbance adds to u
 * constexpr auto kRes = design::observer(
 *     kPlant, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});
 *
 * static constinit FixedGainObserver obs{kRes.as<float>()}; // a failed design does not compile
 *
 * // Each tick: correct with the reading, cancel the load the estimate holds, then predict with the command
 * float tick(float position, float u_nominal) {
 *     obs.update(ColVec{position});
 *     const float u = u_nominal - obs.disturbance_estimate();
 *     obs.predict(ColVec{u});
 *     return u;
 * }
 *
 * // The same form takes the delays: the force 22 ms late, or the reading 4 ms late
 * constexpr auto kDriven = design::observer(
 *     kPlant, kTs, design::ObserverPoles{-30.0, -35.0}, design::InputDelay<3>{0.022});
 *
 * constexpr auto kLate = design::observer(kPlant, kTs, design::ObserverPoles{-30.0, -35.0}, design::OutputDelay{0.004});
 * @endcode
 *
 * @param sys The continuous plant, a StateSpace or a linearization that carries its operating point.
 * @param Ts The filter's sample period [s], finite and positive.
 * @param spec The gain spec, sized to the plant and the options: a KalmanNoise (Q the process-noise density, R the covariance of each sample's readings), ObserverPoles or ObserverJordanPoles in rad/s, or an ObserverGain on the sampled model.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the spec's kind, on the discretized plant, its delay states, and d.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the d of a
 *   disturbance model other than an InputDisturbance is a state of the plant held over the period.
 * - `InputDelay`: the filter is on `discretize(plant, Ts, design::InputDelay<N>{θ})`: the plant, then the
 *   delay states v(k−1) … v(k−N) of the inputs still on their way. A Kalman or placed M is zero on their
 *   rows, as predict shifts the applied input in and the readings do not correct it, and their error poles
 *   are at 0. With an InputDisturbance those rows carry the correction of d. A given M has a row for each
 *   delay state, used as given.
 * - `OutputDelay`: for placed poles, the error poles of its delay states are at 0 too, as Jordan chains
 *   where there are more of them than readings.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is already discrete, or Ts is not finite and positive.
 * - `invalid_parameter`: `discretize` refuses the delay: it is negative, not finite, or longer than its
 *   delay states hold.
 *
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 */
template<PlantModel P, typename Spec = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto observer(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::observer_named<detail::Domain::sampled>(detail::plant_of(sys), Ts, spec, opts...), opts...);
}

} // namespace design
} // namespace damp
