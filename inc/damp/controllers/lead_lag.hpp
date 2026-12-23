// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lead_lag.hpp
 * @brief Designs and runs lead-lag compensators: design::lead, lag, and lead_lag →
 *        design::LeadLagResult → LeadLagController, one first-order section or a lead and a lag in
 *        series.
 *
 * A section is @f$C(s) = K(s + z)/(s + p)@f$. A lead (@f$z < p@f$) adds phase at the crossover,
 * which raises the phase margin, as a derivative does over a band of frequencies. A lag
 * (@f$z > p@f$) adds gain below the crossover, which shrinks the steady-state error, as an integral
 * does over a band. On a plant, each design sets the gain so that the loop crosses at the
 * @f$\omega_c@f$ of its spec, and certifies the loop as it runs.
 *
 * @code
 * using namespace damp;
 * constexpr double kTs = 1e-3;
 * constexpr auto   kMotor = TransferFunction{.num = {50.0}, .den = {1.0, 5.0, 0.0}}; // 50/(s(s + 5))
 * constexpr auto   kLoop = design::lead_lag(
 *     kMotor, kTs, design::LeadLagSpec{.phase_boost = 45.0, .crossover = 20.0, .dc_gain_boost = 10.0},
 *     design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
 *
 * static constinit Law<kLoop, float> loop; // the lead, then the lag; each tick: u = loop.step(r, y);
 * @endcode
 *
 * @defgroup lead_lag Lead-Lag Compensator
 * @brief Lead/lag compensator design and discrete runtime for classical loop shaping
 *
 * Typical uses: the voltage or current loop of a DC-DC converter, a position loop on a motor, and
 * the phase margin of a loop a PID cannot shape without amplifying the sensor's noise.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/handover_fade.hpp"
#include "damp/controllers/detail/lead_lag_stage.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export
#include "damp/design/actuator_limits.hpp"          // IWYU pragma: export
#include "damp/design/detail/lead_lag_rules.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/sampled_loop.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/detail/siso_point.hpp"
#include "damp/design/handover.hpp" // IWYU pragma: export
#include "damp/design/margins.hpp"  // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/parts.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (LeadLagController<float, 1, void, Holds::handover>)
#include "damp/law.hpp"   // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export (operating_point() returns one)
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct LeadLagGains
 * @brief Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p).
 *
 * Passed to `design::lead_lag(gains, Ts)`, stored per section in `LeadLagResult`, and retuned at
 * run time through `LeadLagController::gains()` and `set_gains()`.
 */
template<typename T = double>
struct LeadLagGains {
    T K{}; ///< High-frequency gain K, finite (DC gain is K·z/p)
    T z{}; ///< Zero frequency z [rad/s], positive (places the zero at s = −z)
    T p{}; ///< Pole frequency p [rad/s], positive (places the pole at s = −p)

    /** @brief The same section in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr LeadLagGains<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Returns the continuous-time transfer function C(s) = K(s + z)/(s + p): num = {K, K·z}, den = {1, p}. */
    [[nodiscard]] constexpr TransferFunction<2, 2, T> to_continuous_transfer_function() const {
        return TransferFunction<2, 2, T>{
            .num = {K, K * z},
            .den = {T{1}, p},
        };
    }

    /** @brief Returns the continuous-time state-space model in controllable canonical form: A = −p, B = 1, C = K(z − p), D = K. */
    [[nodiscard]] constexpr StateSpace<1, 1, 1, T> to_continuous_state_space() const {
        return StateSpace{
            .A = Matrix<1, 1, T>{{-p}},
            .B = Matrix<1, 1, T>{{T{1}}},
            .C = Matrix<1, 1, T>{{K * (z - p)}},
            .D = Matrix<1, 1, T>{{K}},
        };
    }
};

/**
 * @brief Specifies a lead compensator by its peak phase boost and target crossover frequency.
 *
 * Without a plant, the gain at ωc of the lead that runs is 1, and the loop's gain is the one you set
 * elsewhere. On a plant, `design::lead(plant, kTs, LeadSpec{…})`, the gain makes the loop cross at ωc.
 */
template<typename T = double>
struct LeadSpec {
    using option_kind = kind::LeadSpec; ///< The spec of design::lead, the argument after the plant (and Ts), never an option
    T phase_boost{};                    ///< Peak phase boost φ [deg], in (0, 90)
    T crossover{};                      ///< Target crossover ωc where peak phase boost occurs [rad/s], > 0
};

/**
 * @brief Specifies a lag compensator by its crossover, its DC gain boost, and how far below the
 *        crossover it sits.
 *
 * Without a plant, the lag's high-frequency gain is 1. On a plant,
 * `design::lag(plant, kTs, LagSpec{…})`, the gain makes the loop cross at ωc.
 */
template<typename T = double>
struct LagSpec {
    using option_kind = kind::LagSpec; ///< The spec of design::lag, the argument after the plant (and Ts), never an option
    T crossover{};                     ///< Target crossover ωc to stay below [rad/s], > 0
    T dc_gain_boost{};                 ///< DC gain boost factor, > 1 (e.g., 10 for +20 dB)
    T margin_factor{T{10}};            ///< Ratio ωc/z, how far the lag zero sits below the crossover, > 0 (default 10); a larger one lags less at ωc
};

/**
 * @brief Specifies a lead and a lag in series at one crossover frequency.
 *
 * Without a plant, the gain at ωc of the lead that runs is 1. On a plant, `design::lead_lag(plant, kTs,
 * LeadLagSpec{…})`, the gain makes the loop cross at ωc.
 */
template<typename T = double>
struct LeadLagSpec {
    using option_kind = kind::LeadLagSpec; ///< The spec of design::lead_lag, the argument after the plant (and Ts), never an option
    T phase_boost{};                       ///< Lead section's peak phase boost φ [deg], in (0, 90)
    T crossover{};                         ///< Target crossover ωc [rad/s], > 0
    T dc_gain_boost{};                     ///< Lag section's DC gain boost factor, > 1
    T margin_factor{T{10}};                ///< Ratio ωc/z, how far the lag zero sits below the crossover, > 0 (default 10)
};

/**
 * @struct LeadLagResult
 * @brief Holds a lead-lag design deployed at a sample period: its sections in series, the limits
 *        the law starts with, and Ts.
 *
 * C(s) = Π K_i(s + z_i)/(s + p_i), section 0 first. LeadLagController runs each section by Tustin
 * at T_s, the map of a product being the product of the maps.
 *
 * A design about an operating point (`Holds::point`) holds the loop's u_op and y_op, and one with a
 * design::Handover (`Holds::handover`) its fade time; without them the result holds nothing for them.
 *
 * @tparam T     Scalar
 * @tparam NS    Sections in series (1: a lead or a lag; 2: design::lead_lag's lead, then its lag)
 * @tparam Parts What the design holds beyond its sections and limits (damp::Holds): its operating point, its Handover's fade time
 */
template<typename T = double, size_t NS = 1, Holds Parts = Holds::none>
struct [[nodiscard]] LeadLagResult {
    static_assert(NS >= 1, "A lead-lag law has at least one section.");
    static constexpr size_t sections = NS;                                   ///< The first-order sections in series
    static constexpr bool   kHandover = detail::has(Parts, Holds::handover); ///< The design took a Handover
    static constexpr bool   kPoint = detail::has(Parts, Holds::point);       ///< The design is about an operating point
    using Point = detail::maybe<kPoint, OperatingPoint<0, 1, 1, T>, detail::SisoSlot::siso_design_point>;
    using FadeTime = detail::maybe<kHandover, T, detail::LeadLagSlot::lead_lag_design_fade>;

    damp::array<LeadLagGains<T>, NS> gains{};                             ///< Parameters (K, z, p) for each section in series, starting from the input
    detail::CommandLimits<T>         limits{};                            ///< Initial limits on the output and output rate
    T                                Ts{};                                ///< Fixed-rate tick sample period [s]
    bool                             success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                     status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed
    [[no_unique_address]] FadeTime   fade_time{};                         ///< [s] Handover::fade_time, on a design that took a Handover

    /** @brief The loop's input and output at the operating point, u_op and y_op, on a design about one (a linearization as the plant, or an OperatingPoint option) */
    [[no_unique_address]] Point operating_point{};

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr LeadLagResult<U, NS, Parts> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Continuous-time transfer function Π K_i(s + z_i)/(s + p_i), highest power of s first. */
    [[nodiscard]] constexpr TransferFunction<NS + 1, NS + 1, T> to_continuous_transfer_function() const {
        TransferFunction<NS + 1, NS + 1, T> tf{};
        tf.num[0] = T{1};
        tf.den[0] = T{1};
        for (size_t i = 0; i < NS; ++i) { // multiply by K_i s + K_i z_i and by s + p_i, i + 1 coefficients so far
            for (size_t j = i + 1; j > 0; --j) {
                tf.num[j] = (gains[i].K * tf.num[j]) + (gains[i].K * gains[i].z * tf.num[j - 1]);
                tf.den[j] = tf.den[j] + (gains[i].p * tf.den[j - 1]);
            }
            tf.num[0] = gains[i].K * tf.num[0];
        }
        return tf;
    }

    /**
     * @brief Returns the continuous law C(s) as a state-space model from e = r − y to u: the
     *        series, section 0 first, one state per section. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<NS, 1, 1, T> to_continuous_state_space() const {
        return success ? chain<NS - 1>() : StateSpace<NS, 1, 1, T>{};
    }

    /**
     * @brief The law as a discrete state-space block from [r; y] to u, what design::close_loop and the
     *        margins close on the plant
     *
     * The runtime's tick, the continuous series mapped by Tustin at T_s, on r − y. The limits are not
     * part of it. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<NS, 2, 1, T> to_state_space() const {
        if (!success) {
            return {.Ts = Ts};
        }
        return detail::error_law(*discretize(to_continuous_state_space(), Ts, DiscretizationMethod::Tustin));
    }

private:
    /** @brief Sections 0 … I in series. */
    template<size_t I>
    [[nodiscard]] constexpr StateSpace<I + 1, 1, 1, T> chain() const {
        if constexpr (I == 0) {
            return gains[0].to_continuous_state_space();
        } else {
            return *::damp::series(chain<I - 1>(), gains[I].to_continuous_state_space());
        }
    }
};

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

/**
 * @brief Designs a lead compensator that adds phase boost at crossover, deployed at Ts.
 *
 * Designs a lead compensator, which adds phase at the crossover to raise the phase margin and speed
 * up the response. It is one first-order section @f$C(s) = K(s + z)/(s + p)@f$ with @f$z < p@f$,
 * whose largest phase advance, @f$\varphi_{\max}@f$, is at @f$\omega_c@f$. Use it on a plant you
 * have a model of, where a PD's derivative would amplify the sensor's noise: the lead's gain stops
 * rising above @f$p@f$. On a plant, `lead(plant, kTs, LeadSpec{…})`, the gain makes the loop cross
 * the unit circle at @f$\omega_c@f$, and the loop is certified as it runs. Without one, this form's
 * gain at @f$\omega_c@f$ is 1, so the loop crosses there only where the plant's gain is 1. Deploy as
 * `Law<kRes, T>` or construct a `LeadLagController` from the result. It accepts the same trailing
 * options as `design::lead_lag`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * // A motor's angle from its voltage, 50/(s(s + 5)): −166° at 20 rad/s, and the lead adds 46°
 * constexpr auto kMotor = TransferFunction{.num = {50.0}, .den = {1.0, 5.0, 0.0}};
 * constexpr auto kLead = design::lead(kMotor, kTs, design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0},
 *                                     design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
 * static constinit Law<kLead, float> lead; // each tick: u = lead.step(r, y);
 * // Without the plant, a section of unit gain at ωc: design::lead({.phase_boost = 45.0, .crossover = 20.0}, kTs)
 * @endcode
 *
 * @param spec Desired phase boost φ and target crossover frequency ωc.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Single-section design result (@ref LeadLagResult).
 *
 * @par Options
 * - `ActuatorLimits`: clamps the output `step()` returns, and the section's recursion runs on that
 *   clamped output, so it holds at the clamp.
 * - `ActuatorRateLimits`: limits the output's rate, and the recursion runs on that clamped output too.
 * - `Handover`: only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the
 *   origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u`
 *   clamped into the actuator limits, and the mismatch with the law's own decays by
 *   `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design
 *   refuses the option there.
 * - `InputDelay`: on a continuous plant alone, the loop's delay θ in seconds, the design's alone:
 *   the law holds no delay states. The gain is fitted and the loop certified on the plant sampled
 *   with the delay. A design without a plant, or on a discrete one, refuses it at compile time.
 * - `MeasurementFilter`: on a plant alone, the filter on the reading, in the loop. The gain is fitted on
 *   the plant's response times the filter's at ωc, so the loop crosses there through the filter, and the
 *   loop is certified with the filter's states. The sections stay where the spec places them, so the
 *   phase the filter takes at ωc comes out of the margin: add it to a lead's `.phase_boost`. A design from
 *   its spec or its gains alone refuses it at compile time.
 * - `Require`: on a plant alone, on the loop the firmware runs, the plant sampled at the law's period
 *   with the `InputDelay`'s states and the `MeasurementFilter`'s. A design from its spec or its gains
 *   alone refuses it at compile time.
 * - `OperatingPoint`: the loop's input and output where it works. The output is `u_op` plus the
 *   sections' own, and the limits are absolute. A design from its spec or its gains, or on a
 *   `TransferFunction`, has no states, so it takes `{.x = {}, .u, .y}`; a `StateSpace` takes the plant's
 *   point, and a linearization as the plant carries its own.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field or limit is out of domain, ωc is at or above the Nyquist
 *   frequency, a discrete coefficient
 *   overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `p = 2/Ts` or
 *   with a `fade_time` that is not finite and positive.
 *
 * @par Algorithm
 * The zero and the pole sit symmetrically in log frequency about ω′, which Tustin at `Ts` maps onto ωc:
 * @f[
 *   \omega' = \frac{2}{T_s}\tan\frac{\omega_c T_s}{2},\qquad
 *   \alpha = \frac{1 - \sin\varphi_{\max}}{1 + \sin\varphi_{\max}},\qquad z = \omega'\sqrt{\alpha},\qquad
 *   p = \frac{\omega'}{\sqrt{\alpha}},\qquad K = \frac{1}{\sqrt{\alpha}} .
 * @f]
 * So the lead that runs has its largest phase advance, and without a plant its gain of 1, at ωc.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), lead compensation
 * @see lag() for the lag dual; lead_lag() for a lead and a lag in series
 */
template<typename T = double, typename... Opts>
    requires(!detail::design_option<T>)
[[nodiscard]] constexpr detail::lead_lag_result_t<T, 1, Opts...> lead(const LeadSpec<T>& spec, T Ts, const Opts&... opts) {
    return detail::lead_lag_deployed<T, 1>(detail::sections_of<T>(spec, detail::placement_omega(spec.crossover, Ts)), Ts, opts...);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto lead(const LeadSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return lead(spec, T{0}, opts...);
}

/**
 * @brief Designs a lead on a discrete plant, its gain set so that the loop crosses at ωc.
 *
 * This form takes a discrete SISO `StateSpace`, whose `Ts` is the law's. The sections are placed at
 * @f$\omega' = (2/T_s)\tan(\omega_c T_s/2)@f$, which Tustin maps onto ωc, so the sampled law is
 * placed at ωc as the spec says. Its gain makes the sampled loop @f$C(z)P(z)@f$ cross the unit
 * circle at @f$z = e^{j\omega_c T_s}@f$, with the sign of the plant's low-frequency gain, or the
 * other where only that one holds the loop. The loop is certified as `design::pid`'s `LoopShape`
 * certifies it: every pole that the plant's output shows inside the unit circle, and no mode it does
 * not show growing.
 *
 * @code
 * constexpr auto kLoop = design::lead(discrete_plant, design::LeadSpec{.phase_boost = 35.0, .crossover = 200.0});
 * @endcode
 *
 * @param plant Discrete SISO plant, a `StateSpace` with its `Ts`, which is the law's.
 * @param spec LeadSpec, its type named: the crossover ωc of the sampled loop, and the rest as without a plant.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref LeadLagResult), its gain the loop's.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is continuous (this form takes a discrete one), or `Ts` is not finite and positive.
 *   Also a `MeasurementFilter` at another period, or a continuous one.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: a spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient
 *   overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last
 *   section's pole is not at `p = 2/Ts`). Also a `MeasurementFilter` with an entry that is not finite;
 *   one whose own design failed gives its status.
 * - `singular`: the plant or the filter has a pole at @f$j\omega_c@f$, or no gain there.
 * - `not_stabilizable`: neither sign of the gain holds the loop as it runs.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::LeadLagPlant<P, detail::Domain::plant> && (!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr detail::lead_lag_plant_result_t<P, 1, Opts...> lead(const P& plant, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::lead_lag_plant_form<detail::lead_spec, 1, detail::Domain::plant>(plant, detail::lead_lag_plant_scalar_t<P>{0}, spec, opts...);
}

/**
 * @brief Designs a lead at Ts on a continuous plant, its gain set so that the loop crosses at ωc.
 *
 * With Ts, the plant is continuous, a SISO `StateSpace` or `TransferFunction`. It is sampled at `Ts` by a
 * zero-order hold, with the states of an `InputDelay` and a `MeasurementFilter`, and the design is the
 * form without `Ts` on that model: the loop the firmware runs crosses the unit circle at
 * @f$z = e^{j\omega_c T_s}@f$ and is certified, so `design::loop_margins` measures the crossover asked for
 * at any `Ts`. The sections are placed at @f$\omega' = (2/T_s)\tan(\omega_c T_s/2)@f$, which Tustin maps
 * onto ωc.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kLoop = design::lead(
 *     plant, kTs, design::LeadSpec{.phase_boost = 35.0, .crossover = 200.0},
 *     design::InputDelay{kTs});
 * @endcode
 *
 * @param plant Continuous SISO plant, a `StateSpace` or a `TransferFunction`.
 * @param Ts Controller sample period [s], finite and positive.
 * @param spec LeadSpec, its type named: the crossover ωc of the loop, and the rest as without a plant.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref LeadLagResult), its gain the loop's.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is discrete (this form takes a continuous one), or `Ts` is not finite and positive.
 *   Also a `MeasurementFilter` designed at another period.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: a spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient
 *   overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last
 *   section's pole is not at `p = 2/Ts`).
 *   Also an `InputDelay` that is negative, not finite, or longer than its `N * Ts`, or a
 *   `MeasurementFilter` with an entry that is not finite; one whose own design failed gives its status.
 * - `singular`: the plant or the filter has a pole at @f$j\omega_c@f$, or no gain there.
 * - `not_stabilizable`: neither sign of the gain holds the loop as it runs.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::LeadLagPlant<P, detail::Domain::sampled>
[[nodiscard]] constexpr detail::lead_lag_plant_result_t<P, 1, Opts...>
lead(const P& plant, damp::type_identity_t<detail::lead_lag_plant_scalar_t<P>> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::lead_lag_plant_form<detail::lead_spec, 1, detail::Domain::sampled>(plant, Ts, spec, opts...);
}

/**
 * @brief Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts.
 *
 * Designs a lag compensator, which raises the loop's gain below the crossover to shrink the
 * steady-state error, and leaves the crossover where it is. It is one first-order section
 * @f$C(s) = K(s + z)/(s + p)@f$ with @f$z > p@f$, whose zero sits a margin factor below
 * @f$\omega_c@f$. Use it where a loop has the margin it needs but too little gain at low
 * frequency, and an integral's unbounded gain is not wanted. On a plant,
 * `lag(plant, kTs, LagSpec{…})`, the gain makes the loop cross the unit circle at @f$\omega_c@f$,
 * and the loop is certified as it runs. Without one, this form's gain at high frequency is 1.
 * Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. It accepts the same
 * trailing options as `design::lead_lag`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * // A first-order plant, 2/(0.5s + 1): ten times its DC gain, crossing at 20 rad/s
 * constexpr auto kPlant = TransferFunction{.num = {2.0}, .den = {0.5, 1.0}};
 * constexpr auto kLag = design::lag(kPlant, kTs, design::LagSpec{.crossover = 20.0, .dc_gain_boost = 10.0},
 *                                   design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
 * static constinit Law<kLag, float> lag; // each tick: u = lag.step(r, y);
 * @endcode
 *
 * @param spec Desired crossover frequency ωc, DC gain boost, and margin factor.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Single-section design result (@ref LeadLagResult).
 *
 * @par Options
 * - `ActuatorLimits`: clamps the output `step()` returns, and the section's recursion runs on that
 *   clamped output, so it holds at the clamp.
 * - `ActuatorRateLimits`: limits the output's rate, and the recursion runs on that clamped output too.
 * - `Handover`: only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the
 *   origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u`
 *   clamped into the actuator limits, and the mismatch with the law's own decays by
 *   `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design
 *   refuses the option there.
 * - `InputDelay`: on a continuous plant alone, the loop's delay θ in seconds, the design's alone:
 *   the law holds no delay states. The gain is fitted and the loop certified on the plant sampled
 *   with the delay. A design without a plant, or on a discrete one, refuses it at compile time.
 * - `MeasurementFilter`: on a plant alone, the filter on the reading, in the loop. The gain is fitted on
 *   the plant's response times the filter's at ωc, so the loop crosses there through the filter, and the
 *   loop is certified with the filter's states. The sections stay where the spec places them, so the
 *   phase the filter takes at ωc comes out of the margin: add it to a lead's `.phase_boost`. A design from
 *   its spec or its gains alone refuses it at compile time.
 * - `Require`: on a plant alone, on the loop the firmware runs, the plant sampled at the law's period
 *   with the `InputDelay`'s states and the `MeasurementFilter`'s. A design from its spec or its gains
 *   alone refuses it at compile time.
 * - `OperatingPoint`: the loop's input and output where it works. The output is `u_op` plus the
 *   sections' own, and the limits are absolute. A design from its spec or its gains, or on a
 *   `TransferFunction`, has no states, so it takes `{.x = {}, .u, .y}`; a `StateSpace` takes the plant's
 *   point, and a linearization as the plant carries its own.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field or limit is out of domain, ωc is at or above the Nyquist
 *   frequency, a discrete coefficient
 *   overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `p = 2/Ts` or
 *   with a `fade_time` that is not finite and positive.
 *
 * @par Algorithm
 * For the margin factor m and the DC gain boost β, about ω′, which Tustin at `Ts` maps onto ωc:
 * @f[
 *   \omega' = \frac{2}{T_s}\tan\frac{\omega_c T_s}{2},\qquad z = \frac{\omega'}{m},\qquad p = \frac{z}{\beta},\qquad K = 1 .
 * @f]
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), lag compensation
 * @see lead() for phase boost at crossover
 */
template<typename T = double, typename... Opts>
    requires(!detail::design_option<T>)
[[nodiscard]] constexpr detail::lead_lag_result_t<T, 1, Opts...> lag(const LagSpec<T>& spec, T Ts, const Opts&... opts) {
    return detail::lead_lag_deployed<T, 1>(detail::sections_of<T>(spec, detail::placement_omega(spec.crossover, Ts)), Ts, opts...);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto lag(const LagSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return lag(spec, T{0}, opts...);
}

/**
 * @brief Designs a lag on a discrete plant, its gain set so that the loop crosses at ωc.
 *
 * This form takes a discrete SISO `StateSpace`, whose `Ts` is the law's. The sections are placed at
 * @f$\omega' = (2/T_s)\tan(\omega_c T_s/2)@f$, which Tustin maps onto ωc, so the sampled law is
 * placed at ωc as the spec says. Its gain makes the sampled loop @f$C(z)P(z)@f$ cross the unit
 * circle at @f$z = e^{j\omega_c T_s}@f$, with the sign of the plant's low-frequency gain, or the
 * other where only that one holds the loop. The loop is certified as `design::pid`'s `LoopShape`
 * certifies it: every pole that the plant's output shows inside the unit circle, and no mode it does
 * not show growing.
 *
 * @code
 * constexpr auto kLoop = design::lag(discrete_plant, design::LagSpec{.crossover = 200.0, .dc_gain_boost = 10.0});
 * @endcode
 *
 * @param plant Discrete SISO plant, a `StateSpace` with its `Ts`, which is the law's.
 * @param spec LagSpec, its type named: the crossover ωc of the sampled loop, and the rest as without a plant.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref LeadLagResult), its gain the loop's.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is continuous (this form takes a discrete one), or `Ts` is not finite and positive.
 *   Also a `MeasurementFilter` at another period, or a continuous one.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: a spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient
 *   overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last
 *   section's pole is not at `p = 2/Ts`). Also a `MeasurementFilter` with an entry that is not finite;
 *   one whose own design failed gives its status.
 * - `singular`: the plant or the filter has a pole at @f$j\omega_c@f$, or no gain there.
 * - `not_stabilizable`: neither sign of the gain holds the loop as it runs.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::LeadLagPlant<P, detail::Domain::plant> && (!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr detail::lead_lag_plant_result_t<P, 1, Opts...> lag(const P& plant, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::lead_lag_plant_form<detail::lag_spec, 1, detail::Domain::plant>(plant, detail::lead_lag_plant_scalar_t<P>{0}, spec, opts...);
}

/**
 * @brief Designs a lag at Ts on a continuous plant, its gain set so that the loop crosses at ωc.
 *
 * With Ts, the plant is continuous, a SISO `StateSpace` or `TransferFunction`. It is sampled at `Ts` by a
 * zero-order hold, with the states of an `InputDelay` and a `MeasurementFilter`, and the design is the
 * form without `Ts` on that model: the loop the firmware runs crosses the unit circle at
 * @f$z = e^{j\omega_c T_s}@f$ and is certified, so `design::loop_margins` measures the crossover asked for
 * at any `Ts`. The sections are placed at @f$\omega' = (2/T_s)\tan(\omega_c T_s/2)@f$, which Tustin maps
 * onto ωc.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kLoop = design::lag(
 *     plant, kTs, design::LagSpec{.crossover = 200.0, .dc_gain_boost = 10.0},
 *     design::InputDelay{kTs});
 * @endcode
 *
 * @param plant Continuous SISO plant, a `StateSpace` or a `TransferFunction`.
 * @param Ts Controller sample period [s], finite and positive.
 * @param spec LagSpec, its type named: the crossover ωc of the loop, and the rest as without a plant.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref LeadLagResult), its gain the loop's.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is discrete (this form takes a continuous one), or `Ts` is not finite and positive.
 *   Also a `MeasurementFilter` designed at another period.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: a spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient
 *   overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last
 *   section's pole is not at `p = 2/Ts`).
 *   Also an `InputDelay` that is negative, not finite, or longer than its `N * Ts`, or a
 *   `MeasurementFilter` with an entry that is not finite; one whose own design failed gives its status.
 * - `singular`: the plant or the filter has a pole at @f$j\omega_c@f$, or no gain there.
 * - `not_stabilizable`: neither sign of the gain holds the loop as it runs.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::LeadLagPlant<P, detail::Domain::sampled>
[[nodiscard]] constexpr detail::lead_lag_plant_result_t<P, 1, Opts...>
lag(const P& plant, damp::type_identity_t<detail::lead_lag_plant_scalar_t<P>> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::lead_lag_plant_form<detail::lag_spec, 1, detail::Domain::sampled>(plant, Ts, spec, opts...);
}

/**
 * @brief Designs a lead and a lag in series at one crossover frequency, deployed at Ts.
 *
 * Designs a lead-lag compensator, which shapes a loop at one crossover: a lead for the phase margin
 * and a lag for the gain below it. Its sections are first-order and in series,
 * @f$C(s) = \prod K_i(s + z_i)/(s + p_i)@f$. A lead section (@f$z < p@f$) adds phase at the
 * crossover, which raises the phase margin and improves the transient response. A lag section
 * (@f$z > p@f$) adds gain at low frequency, which reduces the steady-state error, without
 * disturbing the crossover. On a plant, `lead_lag(plant, kTs, LeadLagSpec{…})`, the gain makes the
 * loop cross the unit circle at @f$\omega_c@f$, and the loop is certified as it runs, as
 * `design::pid`'s `LoopShape` certifies it. Use `design::lead` or `design::lag` for a single
 * section, or `design::lead_lag(LeadLagGains{…}, Ts)` for a section whose gain, zero, and pole you
 * have. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. The scalar
 * type follows `Ts`, so a braced spec needs no template argument.
 *
 * This function puts a lead and a lag in series at one crossover:
 * @f[
 *   C(s) = K_{\text{lead}}\,\frac{s + z_{\text{lead}}}{s + p_{\text{lead}}} \cdot \frac{s + z_{\text{lag}}}{s + p_{\text{lag}}} .
 * @f]
 * Section 0 is the lead and section 1 the lag. The lag is last because the runtime runs the last
 * section's recursion on the clamped output, and the lag's slow pole is the one that would wind up
 * behind a clamp.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * // A motor's angle from its voltage, 50/(s(s + 5)): the lead's phase at 20 rad/s, the lag's gain below it
 * constexpr auto kMotor = TransferFunction{.num = {50.0}, .den = {1.0, 5.0, 0.0}};
 * constexpr auto kLoop = design::lead_lag(
 *     kMotor, kTs, design::LeadLagSpec{.phase_boost = 45.0, .crossover = 20.0, .dc_gain_boost = 10.0},
 *     design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
 *
 * static constinit Law<kLoop, float> loop; // each tick: u = loop.step(r, y);
 * // Without the plant, the lead's gain at ωc is 1:
 * // design::lead_lag({.phase_boost = 45.0, .crossover = 20.0, .dc_gain_boost = 10.0}, kTs)
 * @endcode
 *
 * @param spec Lead phase boost φ, crossover frequency ωc, lag DC gain boost, and margin factor.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Two-section design result (@ref LeadLagResult), the lead and then the lag, with the initial
 *         limits and Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the output `step()` returns. The last section's recursion runs on that
 *   clamped output, so a lag's slow pole holds at the clamp instead of charging toward its DC gain.
 *   The sections before the last run on their own outputs.
 * - `ActuatorRateLimits`: limits the output's rate. The last section's recursion runs on that
 *   clamped output too.
 * - `Handover`: only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the
 *   origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u`
 *   clamped into the actuator limits, and the mismatch with the law's own decays by
 *   `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design
 *   refuses the option there.
 * - `InputDelay`: on a continuous plant alone, the loop's delay θ in seconds, the design's alone:
 *   the law holds no delay states. The gain is fitted and the loop certified on the plant sampled
 *   with the delay. Give what comes on top of the hold, which the design counts itself: `InputDelay{kTs}` for a loop ticked in a PWM interrupt. A design without a
 *   plant, or on a discrete one, refuses it at compile time.
 * - `MeasurementFilter`: on a plant alone, the filter on the reading, in the loop. The gain is fitted on
 *   the plant's response times the filter's at ωc, so the loop crosses there through the filter, and the
 *   loop is certified with the filter's states. The sections stay where the spec places them, so the
 *   phase the filter takes at ωc comes out of the margin: add it to a lead's `.phase_boost`. A design from
 *   its spec or its gains alone refuses it at compile time.
 * - `Require`: on a plant alone, on the loop the firmware runs, the plant sampled at the law's period
 *   with the `InputDelay`'s states and the `MeasurementFilter`'s. A design from its spec or its gains
 *   alone refuses it at compile time.
 * - `OperatingPoint`: the loop's input and output where it works. The output is `u_op` plus the
 *   sections' own, and the limits are absolute. A design from its spec or its gains, or on a
 *   `TransferFunction`, has no states, so it takes `{.x = {}, .u, .y}`; a `StateSpace` takes the plant's
 *   point, and a linearization as the plant carries its own.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field or limit is out of domain, ωc is at or above the Nyquist
 *   frequency, a discrete coefficient
 *   overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `p = 2/Ts` or
 *   with a `fade_time` that is not finite and positive.
 *
 * @par Algorithm
 * The sections are placed at ω′, which Tustin at `Ts` maps onto ωc. The largest phase advance of the
 * lead that runs is then at ωc, where its gain is 1. The lag's zero is the margin factor m below ω′,
 * and its DC gain is the boost β:
 * @f[
 *   \omega' = \frac{2}{T_s}\tan\frac{\omega_c T_s}{2},\qquad
 *   \alpha = \frac{1 - \sin\varphi_{\max}}{1 + \sin\varphi_{\max}},\qquad
 *   z_{\text{lead}} = \omega'\sqrt{\alpha},\qquad p_{\text{lead}} = \frac{\omega'}{\sqrt{\alpha}},\qquad
 *   K_{\text{lead}} = \frac{1}{\sqrt{\alpha}},
 * @f]
 * @f[
 *   z_{\text{lag}} = \frac{\omega'}{m},\qquad p_{\text{lag}} = \frac{z_{\text{lag}}}{\beta},\qquad
 *   K_{\text{lag}} = 1 .
 * @f]
 * `LeadLagController` runs each section by Tustin at `Ts`, as `LeadLagResult::to_state_space()` does. On a
 * plant the lead's gain is scaled by @f$1/|C(z_c)P(z_c)|@f$ at
 * @f$z_c = e^{j\omega_c T_s}@f$, with @f$P(z)@f$ the plant held over `Ts`, an `InputDelay` and a
 * `MeasurementFilter` in it, so the loop crosses at @f$\omega_c@f$.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), lead compensation
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), lag compensation
 */
template<typename T = double, typename... Opts>
    requires(!detail::design_option<T>)
[[nodiscard]] constexpr detail::lead_lag_result_t<T, 2, Opts...> lead_lag(const LeadLagSpec<T>& spec, T Ts, const Opts&... opts) {
    return detail::lead_lag_deployed<T, 2>(detail::sections_of<T>(spec, detail::placement_omega(spec.crossover, Ts)), Ts, opts...);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto lead_lag(const LeadLagSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return lead_lag(spec, T{0}, opts...);
}

/**
 * @brief Designs a lead and a lag in series on a discrete plant, its gain set so that the loop crosses at ωc.
 *
 * This form takes a discrete SISO `StateSpace`, whose `Ts` is the law's. The sections are placed at
 * @f$\omega' = (2/T_s)\tan(\omega_c T_s/2)@f$, which Tustin maps onto ωc, so the sampled law is
 * placed at ωc as the spec says. Its gain makes the sampled loop @f$C(z)P(z)@f$ cross the unit
 * circle at @f$z = e^{j\omega_c T_s}@f$, with the sign of the plant's low-frequency gain, or the
 * other where only that one holds the loop. The loop is certified as `design::pid`'s `LoopShape`
 * certifies it: every pole that the plant's output shows inside the unit circle, and no mode it does
 * not show growing.
 *
 * @code
 * constexpr auto kLoop = design::lead_lag(
 *     discrete_plant, design::LeadLagSpec{.phase_boost = 35.0, .crossover = 200.0, .dc_gain_boost = 10.0});
 * @endcode
 *
 * @param plant Discrete SISO plant, a `StateSpace` with its `Ts`, which is the law's.
 * @param spec LeadLagSpec, its type named: the crossover ωc of the sampled loop, and the rest as without a plant.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref LeadLagResult), its gain the loop's.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is continuous (this form takes a discrete one), or `Ts` is not finite and positive.
 *   Also a `MeasurementFilter` at another period, or a continuous one.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: a spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient
 *   overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last
 *   section's pole is not at `p = 2/Ts`). Also a `MeasurementFilter` with an entry that is not finite;
 *   one whose own design failed gives its status.
 * - `singular`: the plant or the filter has a pole at @f$j\omega_c@f$, or no gain there.
 * - `not_stabilizable`: neither sign of the gain holds the loop as it runs.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::LeadLagPlant<P, detail::Domain::plant> && (!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr detail::lead_lag_plant_result_t<P, 2, Opts...> lead_lag(const P& plant, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::lead_lag_plant_form<detail::lead_lag_spec, 2, detail::Domain::plant>(plant, detail::lead_lag_plant_scalar_t<P>{0}, spec, opts...);
}

/**
 * @brief Designs a lead and a lag in series at Ts on a continuous plant, its gain set so that the loop crosses at ωc.
 *
 * With Ts, the plant is continuous, a SISO `StateSpace` or `TransferFunction`. It is sampled at `Ts` by a
 * zero-order hold, with the states of an `InputDelay` and a `MeasurementFilter`, and the design is the
 * form without `Ts` on that model: the loop the firmware runs crosses the unit circle at
 * @f$z = e^{j\omega_c T_s}@f$ and is certified, so `design::loop_margins` measures the crossover asked for
 * at any `Ts`. The sections are placed at @f$\omega' = (2/T_s)\tan(\omega_c T_s/2)@f$, which Tustin maps
 * onto ωc.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kLoop = design::lead_lag(
 *     plant, kTs, design::LeadLagSpec{.phase_boost = 35.0, .crossover = 200.0, .dc_gain_boost = 10.0},
 *     design::InputDelay{kTs});
 * @endcode
 *
 * @param plant Continuous SISO plant, a `StateSpace` or a `TransferFunction`.
 * @param Ts Controller sample period [s], finite and positive.
 * @param spec LeadLagSpec, its type named: the crossover ωc of the loop, and the rest as without a plant.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref LeadLagResult), its gain the loop's.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is discrete (this form takes a continuous one), or `Ts` is not finite and positive.
 *   Also a `MeasurementFilter` designed at another period.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: a spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient
 *   overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last
 *   section's pole is not at `p = 2/Ts`).
 *   Also an `InputDelay` that is negative, not finite, or longer than its `N * Ts`, or a
 *   `MeasurementFilter` with an entry that is not finite; one whose own design failed gives its status.
 * - `singular`: the plant or the filter has a pole at @f$j\omega_c@f$, or no gain there.
 * - `not_stabilizable`: neither sign of the gain holds the loop as it runs.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::LeadLagPlant<P, detail::Domain::sampled>
[[nodiscard]] constexpr detail::lead_lag_plant_result_t<P, 2, Opts...>
lead_lag(const P& plant, damp::type_identity_t<detail::lead_lag_plant_scalar_t<P>> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::lead_lag_plant_form<detail::lead_lag_spec, 2, detail::Domain::sampled>(plant, Ts, spec, opts...);
}

/**
 * @brief Builds one first-order section from the gain, zero, and pole you have, deployed at Ts.
 *
 * This overload builds one section @f$C(s) = K(s + z)/(s + p)@f$ as given: a lead when @f$z < p@f$,
 * a lag when @f$z > p@f$, as `design::pid` takes `Parallel{…}` gains. It takes the same trailing
 * options as the other forms.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSection = design::lead_lag(design::LeadLagGains{.K = 2.0, .z = 100.0, .p = 500.0}, kTs);
 * static constinit Law<kSection, float> section; // each tick: u = section.step(r, y);
 * @endcode
 *
 * @param gains Section gain K, zero z, and pole p, for C(s) = K(s + z)/(s + p).
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Single-section design result (@ref LeadLagResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `K` is not finite or `z` or `p` is not finite and positive, a limit is not a
 *   box, a discrete coefficient overflows at `Ts`, or a `Handover` is given where `p` is not `2/Ts`
 *   or with a `fade_time` that is not finite and positive.
 */
template<typename T = double, typename... Opts>
    requires(!detail::design_option<T>)
[[nodiscard]] constexpr detail::lead_lag_result_t<T, 1, Opts...> lead_lag(const LeadLagGains<T>& gains, T Ts, const Opts&... opts) {
    return detail::lead_lag_deployed<T, 1>({detail::ZeroPoleGain<T>{.K = gains.K, .z = gains.z, .p = gains.p, .ok = true}}, Ts, opts...);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto lead_lag(const LeadLagGains<T>& gains, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return lead_lag(gains, T{0}, opts...);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs a lead-lag compensator, first-order sections in series, on the tracking error.
 *
 * Each section is @f$K(s + z)/(s + p)@f$, discretized by Tustin at the design's sample period.
 * `Law<kRes, float>` of a `constexpr` design is this type with its sections as constants of the
 * type. Use `LeadLagController` for a design made at start-up.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * static constinit LeadLagController ll{design::lead({.phase_boost = 45.0, .crossover = 100.0}, kTs).as<float>()};
 * // each tick:
 * float u = ll.step(r - y);
 * @endcode
 *
 * @par Limits and anti-windup
 * The output's move is clamped into `actuator_rate_limits()` times Ts, then the output into
 * `actuator_limits()`. The last section's recursion runs on the clamped output, so the slow pole of
 * a lag does not charge toward its DC gain behind the clamp. The sections before the last run on
 * their own outputs. Where a stage after the compensator clamps, `back_calculate(u_sat)` puts the
 * recursion on the output that went out.
 *
 * The move is from the law's share of the output applied last tick: its last output, `u_sat − u_ff`
 * after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()`
 * it is from 0.
 *
 * @par Operating point
 * A design about a point (a linearization as the plant, or an `OperatingPoint` option) gives a
 * compensator whose output is `u_op` plus its sections' own, so at rest at the point it is `u_op`. The
 * output, the limits, `track`'s u, `back_calculate`'s arguments, and `last_command()` are absolute, and
 * the last section runs on the deviation from `u_op`. The error e = r − y has no point: `y_op` cancels in
 * it, so `step(e)` and `step(r, y)` are the same tick, and `y_op` is held for `operating_point()` alone.
 *
 * @par Handover
 * A `track` preloads the last section, so the next output is the input tracked. A last section
 * with its pole at `p = 2/Ts`, at the origin of the z-plane, holds no memory to preload: with a
 * `design::Handover{.fade_time}` among the design's options, the first `step` after a `track` is
 * the input tracked, clamped into the actuator limits, and the mismatch with the law's own output
 * decays by `exp(−Ts/fade_time)` each tick, a feedforward the last section's recursion does not
 * take as its own. Without one the law holds nothing for it and adds no work to the tick.
 *
 * @par Changing gains and limits
 * Read them, change them, and set them. They take effect at the next tick, and a retune keeps each
 * section's memory:
 * @code
 * auto g = ll.gains();
 * g[0].z = 12.0f;
 * if (!ll.set_gains(g)) { } // refused: nothing changed
 * @endcode
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. The same goes for a sample period
 * that is not positive, a section out of its domain, or a limit that is not a box. At run time it
 * leaves `valid()` false, and `step()` returns 0 and holds its state.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(e), step(r, y) | one tick on the error e = r − y |
 * | track(u, e), track(u, r, y) | in place of each `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the output that went out, where a stage after the compensator clamped it |
 * | gains(), set_gains(g) | each section's K, z, and p (`design::LeadLagGains`); changes them at run time |
 * | set_gains(res) | installs another design of as many sections at the same sample period, and keeps the limits and the memory |
 * | operating_point(), set_operating_point(op) | the point the compensator works about, u_op and y_op, on a design about one; moves it at run time |
 * | actuator_limits(), actuator_rate_limits() | the limits on the output and on its rate, as the design's options |
 * | set_limits(opts...) | changes the limits given, and keeps the others |
 * | last_command(), sample_time() | the last output; the sample period |
 * | valid(), reset() | whether the compensator runs; clears the sections, the last output, and a handover's mismatch |
 *
 * @see "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the controller's recursion driven
 *      by the saturated output
 *
 * @tparam T     Scalar type (default: float)
 * @tparam NS    Sections in series (1: a lead or a lag; 2: design::lead_lag's)
 * @tparam Gains Where the sections live: in the object (void, the default), or as `Law<kRes, T>`
 *               and its `::Tunable` name it
 * @tparam Parts What the law holds beyond its sections (damp::Holds; on its own members, a Law's
 *               design says): `Holds::point`, it works about an operating point; `Holds::handover`, the output after a `track` fades from the input
 *               tracked (design::Handover)
 */
template<typename T = float, size_t NS = 1, typename Gains = void, Holds Parts = Holds::none>
class LeadLagController {
    static_assert(NS >= 1, "A lead-lag law has at least one section.");

    /** @brief The sections' storage. */
    using Store = detail::gain_store_t<
        Gains, detail::LeadLagGainSet<T, NS, detail::SisoShape{.point = detail::has(Parts, Holds::point)}, detail::part_if(detail::has(Parts, Holds::handover), detail::LeadLagParts::handover)>>;

    using GainSet = Store::Set;                                   ///< The set it holds: its type says which terms
    using Fixed = detail::fixed_limits_t<Store>;                  ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>; ///< The output's limits held, and its record

    static constexpr bool kHeld = !Store::constant;                   ///< The sections are members: set_gains changes them
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>; ///< The limits are members: set_limits changes them
    static constexpr bool kHO = GainSet::handover;                    ///< The output after a track fades from the input tracked
    static constexpr bool kPoint = Command::holds_point;              ///< The law works about an operating point

    /** @brief The handover's mismatch, where the design took a Handover. */
    using Fade = detail::maybe<
        kHO,
        detail::HandoverFade<T, T, detail::Off<detail::LeadLagSlot::lead_lag_fade_decay>>,
        detail::LeadLagSlot::lead_lag_handover>;

    template<typename, size_t, typename, Holds>
    friend class LeadLagController;

    friend struct detail::Access; // the hooks Cascade and the composites read

    /** @brief Whether the law holds a limit of the option kind @p Kind: the runtime does; a `constexpr` design's Law and its ::Tunable only where the design gives it. */
    template<typename Kind>
    static constexpr bool holds_limit = Command::template holds<Kind>;

    // ---- members ------------------------------------------------------------------------

    damp::array<detail::LeadLagStage<T>, NS> stages_{}; ///< Each section's memory, in series
    [[no_unique_address]] Store              k_{};      ///< Each section's K, z, p, T_s, and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    [[no_unique_address]] Fade               fade_{};   ///< The handover's mismatch: no storage without a Handover
    [[no_unique_address]] Command            cmd_{};    ///< The output's limits and its move's (those held), the output step() returned or track() recorded, the next move's base, and the last tick's status

    /** @brief False when built from a design it refuses (step() returns 0); always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned. */
    constexpr LeadLagController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr LeadLagController(const design::LeadLagResult<U, NS, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : LeadLagController(damp::as<T>(result)) {}

    /**
     * @brief Runs a design of `design::lead`, `design::lag`, `design::lead_lag`, or
     *        `design::lead_lag(gains, Ts)`.
     *
     * A design can be assigned too:
     * `LeadLagController<float> c = design::lead(spec, kTs).as<float>();`. One the law refuses does
     * not compile when it is constant-evaluated, and at run time leaves `valid()` false.
     */
    constexpr LeadLagController(const design::LeadLagResult<T, NS, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : cmd_(result.limits.actuator, result.limits.actuator_rate, result.Ts) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!damp::finite_positive(result.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = result.success && damp::finite_positive(result.Ts) && Command::admits(result.limits.actuator, result.limits.actuator_rate) && take(result.gains, result.Ts);
        if constexpr (kHO && kHeld) {
            k_.set.fade = detail::fade_decay(result.Ts, result.fade_time);
        }
        cmd_.start_about(result);
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a section out of its domain, or a limit that is not a box
        }
    }

    /** @brief Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit LeadLagController(const LeadLagController<U, NS, G, Parts>& o) : cmd_(o.cmd_, static_cast<T>(o.sample_time())) {
        damp::array<design::LeadLagGains<T>, NS> g{};
        for (size_t i = 0; i < NS; ++i) {
            stages_[i] = detail::LeadLagStage<T>(o.stages_[i]);
            g[i] = damp::as<T>(o.gains()[i]);
        }
        valid_ = o.valid_ && Command::admits(damp::as<T>(o.limits().actuator), damp::as<T>(o.limits().actuator_rate)) && take(g, static_cast<T>(o.sample_time()));
        if constexpr (kHO) {
            k_.set.fade = static_cast<T>(o.k_->fade);
            fade_.offset = static_cast<T>(o.fade_.offset);
            fade_.pending = o.fade_.pending;
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick on the input @p e and returns the output.
     *
     * @param e The compensator's input, usually the error r − y
     * @return The output, inside the limits; 0 on a compensator that is not `valid()`
     */
    [[nodiscard]] constexpr T step(T e) {
        if (!valid_) {
            return T{0};
        }
        return tick(e);
    }

    /** @brief Runs one tick on the reference @p r and the measurement @p y, as `step(r - y)`, the form a `Cascade` takes. */
    [[nodiscard]] constexpr T step(T r, T y) { return step(r - y); }

    /**
     * @brief Takes the place of `step(e)` while another source drives the plant, so that the next
     *        output starts from @p u.
     *
     * The sections before the last run on @p e. The last one's memory is preloaded so that a `step`
     * at the same @p e returns @p u clamped into `actuator_limits()`. @p u is recorded as the
     * output applied, so the first move is from it. A last section with its pole at `p = 2/Ts`,
     * at the origin of the z-plane, has no memory of its output to preload: the next `step` returns the law's own
     * output, or with a `design::Handover` @p u clamped into the actuator limits, the mismatch
     * fading by `exp(−Ts/fade_time)` a tick.
     *
     * @param u The output applied
     * @param e The compensator's input
     */
    constexpr void track(T u, T e) {
        if (valid_) {
            follow(u, e);
        }
    }

    /** @brief Takes the place of `step(r, y)` while another source drives the plant, as `track(u, r - y)`. */
    constexpr void track(T u, T r, T y) { track(u, r - y); }

    /**
     * @brief Records the output that went out, so that the last section does not wind up against a
     *        clamp after the compensator.
     *
     * Where `u_sat − u_ff`, the compensator's share of what was applied, is not its last output
     * (beyond rounding), the last section's recursion continues from it, and so does the next move.
     * Without a clamp nothing changes.
     *
     * @param u_sat The output that went out
     * @param u_ff  What was added to the output before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (!valid_) {
            return;
        }
        cmd_.applied(u_sat, u_ff);
        const T applied = u_sat - u_ff;
        const T last = cmd_.last();
        if (damp::abs(applied - last) > (T{4} * eps<T>() * (damp::abs(applied) + damp::abs(last)))) {
            stages_[NS - 1].u_prev = cmd_.deviation(applied);
        }
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the command in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ActuatorLimits<1, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<1, T>>(limits()); }

    /** @brief Returns the limits on the command's rate in force, per second: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ActuatorRateLimits<1, T> actuator_rate_limits() const { return detail::limit_option<design::ActuatorRateLimits<1, T>>(limits()); }

    /**
     * @brief Changes the limits given, from the next tick on, and keeps the others.
     *
     * It takes the options that the design takes, `ActuatorLimits` and `ActuatorRateLimits`: one or both,
     * in any order. An end left out is unbounded. To move one end, change it on what the getter returns:
     * `auto lim = law.actuator_limits(); lim.upper = 0.8f;`. Refused as a whole (false, nothing changed)
     * for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a
     * `Law<kRes, T>::Tunable` left out does not compile, and `::Dense` takes it. A `Law<kRes, T>`,
     * whose limits are constants of the type, has no `set_limits`.
     *
     * @param opts The limits to change
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kLimitsHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::command_limit_kinds>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /**
     * @brief Returns whether the law has a design it runs.
     *
     * False when default-constructed, and when built from a design it refuses: `step()` then
     * returns 0. `set_gains(g)` alone does not make it valid, since the sample period comes from a
     * design; `set_gains(res)` does.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the output of the last `step()`, or the one the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief Clears every section's memory, the last output, and a handover's mismatch, and keeps the gains and the limits. The next move is from 0, or from the point's u about an operating point. */
    constexpr void reset() {
        for (size_t i = 0; i < NS; ++i) {
            stages_[i].reset();
        }
        cmd_.reset();
        if constexpr (kHO) {
            fade_.clear();
        }
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns each section's K, z, and p in force: the design's, or the last ones `set_gains` took. */
    [[nodiscard]] constexpr damp::array<design::LeadLagGains<T>, NS> gains() const {
        damp::array<design::LeadLagGains<T>, NS> g{};
        for (size_t i = 0; i < NS; ++i) {
            g[i] = design::LeadLagGains<T>{.K = k_->sections[i].K, .z = k_->sections[i].z, .p = k_->sections[i].p};
        }
        return g;
    }

    /**
     * @brief Changes the sections, from the next tick on, and keeps each section's memory.
     *
     * Refused (false, nothing changed) for a K that is not finite, a z or a p that is not finite
     * and positive, or a coefficient that overflows at the sample period. A `Law<kRes, T>`, whose
     * sections are constants of the type, has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const damp::array<design::LeadLagGains<T>, NS>& g)
        requires kHeld
    {
        return take(g, k_->Ts);
    }

    /**
     * @brief Installs another design with as many sections, in any scalar, from the next tick on:
     *        its sections, and its handover's fade where the law has one.
     *
     * The limits, each section's memory, and the last output stay. A law that is not `valid()`, such
     * as one default-constructed, starts as one built from the design, with its limits and its
     * sample period.
     *
     * @return false, nothing changed, for a failed design, one at another sample period, or gains
     *         `set_gains(g)` refuses
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::LeadLagResult<U, NS, Parts>& result) {
        const auto design = damp::as<T>(result);
        if (!detail::install_redesign(*this, design)) {
            return false;
        }
        if constexpr (kHO) {
            k_.set.fade = detail::fade_decay(design.Ts, design.fade_time);
        }
        if constexpr (kPoint) {
            cmd_.set_point(detail::siso_point_of<T>(design));
        }
        return true;
    }

    /** @brief Returns the sample period Ts [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    // ---- operating point ----------------------------------------------------------------

    /**
     * @brief Returns the operating point the law works about: the loop's u_op and y_op, the design's
     *        or the last one `set_operating_point` took.
     *
     * Present on a law whose design is about a point. The plant's x there is not the law's: it reads none of it.
     */
    [[nodiscard]] constexpr design::OperatingPoint<0, 1, 1, T> operating_point() const
        requires kPoint
    {
        return cmd_.point().as_operating_point();
    }

    /**
     * @brief Moves the law to another operating point, from the next tick on.
     *
     * @p op is the plant's point, as every runtime's `set_operating_point` takes it: the law takes
     * its `.u`, 0 when left out, and its `.y`, and not its `.x`. Each section's memory and the limits stay where
     * they are, so at rest the command moves by the difference of the points' u. Refused (false,
     * nothing changed) for an entry that is not finite. Absent on a `constexpr` design's
     * `Law<kRes, T>`, whose point is a constant of the type, and on a law whose design took no point.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(kPoint && kHeld)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        const auto to = detail::siso_point_given<T>(op);
        if (to) {
            cmd_.set_point(*to);
        }
        return to.has_value();
    }

private:
    // ---- installing a design ------------------------------------------------------------

    /**
     * @brief Store @p g at the period @p Ts when every section is in its domain, keeping each
     *        section's memory; nothing changed otherwise. On a `constexpr` design's Law<kRes, T>, whose
     *        sections are the type's, whether they are.
     */
    [[nodiscard]] constexpr bool take(const damp::array<design::LeadLagGains<T>, NS>& g, T Ts) {
        if constexpr (kHeld) {
            auto set = detail::lead_lag_gain_set<GainSet::siso, GainSet::parts>(g, Ts);
            if (!set) {
                return false;
            }
            if constexpr (kHO) {
                set->fade = k_.set.fade; // the fade is the design's, not the sections'
            }
            k_.set = *set;
            return true;
        } else {
            static_cast<void>(g);
            static_cast<void>(Ts);
            return Store::ok; // checked once, when the type was formed
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /** @brief One tick on the error @p e, or a compensator's input: the command. */
    [[nodiscard]] constexpr T tick(T e) {
        const T v = into_last(e);
        auto&   last = stages_[NS - 1];
        const T own = last.raw(v, k_->sections[NS - 1].k);
        if constexpr (kPoint) {
            T u_unsat = cmd_.absolute(own);
            T faded{0};
            if constexpr (kHO) {
                faded = fade_.carried(u_unsat, k_->fade);
                u_unsat = u_unsat + faded;
            }
            const Clamped<T> u = cmd_.emit_with_side(u_unsat);
            last.e_prev = v;
            last.u_prev = (u.side == ClampSide::none) ? own : (cmd_.deviation(u.value) - faded); // its own output where no limit cut it: never to absolute units and back
            return u.value;
        } else if constexpr (kHO) {
            const T faded = fade_.carried(own, k_->fade);
            const T u = cmd_.emit(own + faded);
            last.e_prev = v;
            last.u_prev = u - faded; // the recursion's share of the output: the fade is a feedforward
            return u;
        } else {
            const T u = cmd_.emit(own);
            last.e_prev = v;
            last.u_prev = u;
            return u;
        }
    }

    /** @brief track's memory at the error @p e, or a compensator's input, and @p u the next move's base. */
    constexpr void follow(T u, T e) {
        T v = e;     // the last section's input on this tick
        T ahead = e; // and on the next one, at the same e
        for (size_t i = 0; i + 1 < NS; ++i) {
            v = stages_[i](v, k_->sections[i].k);
            ahead = stages_[i].raw(ahead, k_->sections[i].k);
        }
        stages_[NS - 1].preload(v, ahead, cmd_.deviation(cmd_.saturate(u)), k_->sections[NS - 1].k);
        cmd_.hand_over(u);
        if constexpr (kHO) {
            fade_.hand_over(cmd_.saturate(u));
        }
    }

    /** @brief The sections before the last, one tick on `e`: the last section's input. */
    [[nodiscard]] constexpr T into_last(T e) {
        T v = e;
        for (size_t i = 0; i + 1 < NS; ++i) {
            v = stages_[i](v, k_->sections[i].k);
        }
        return v;
    }

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief Returns the limits as the law stores them (detail::Access). */
    [[nodiscard]] constexpr detail::CommandLimits<T> limits() const { return cmd_.limits(); }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::CommandLimits<T>& lim)
        requires kLimitsHeld
    {
        return cmd_.set(lim.actuator, lim.actuator_rate, k_->Ts);
    }

    /** @brief Returns the limits on one tick's move, the rate limits times Ts: unbounded where the law holds none. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const { return cmd_.actuator_move(); }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar, its sections, and what it holds. */
template<typename T, size_t NS, Holds Parts>
LeadLagController(const design::LeadLagResult<T, NS, Parts>&) -> LeadLagController<T, NS, void, Parts>;

namespace detail {

/**
 * @brief A lead-lag design deploys as LeadLagController, its structure its section count.
 *        ::Tunable's set_gains keeps each section's memory.
 */
template<typename U, size_t NS, Holds Parts>
struct law_family<design::LeadLagResult<U, NS, Parts>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = LeadLagController<T, NS, Gains, Parts>; ///< The runtime on a gain store
    /** @brief The design's set, with a Handover's factor per tick. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto d = damp::as<T>(Res);
        auto           set = lead_lag_gain_set<siso_shape_of(Res), part_if(has(Parts, Holds::handover), LeadLagParts::handover)>(d.gains, d.Ts);
        if constexpr (has(Parts, Holds::handover)) {
            if (set) {
                set->fade = fade_decay(d.Ts, d.fade_time);
            }
        }
        return set;
    }
};

} // namespace detail

} // namespace damp
