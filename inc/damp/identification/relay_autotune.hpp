// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file relay_autotune.hpp
 * @brief Åström-Hägglund relay-feedback autotuner.
 *
 * Drives a plant with a hysteresis-relay element to induce a sustained limit
 * cycle, then estimates the ultimate gain Kᵤ and ultimate period Tᵤ from the
 * limit-cycle amplitude and period. The (Kᵤ, Tᵤ) pair is a design::Ultimate, the model
 * design::pid tunes with LoopShape (the phase-margin design at that point) or, with the
 * static gain Kₛ, with AMIGO.
 *
 * Relay law (with hysteresis ε around the setpoint r):
 *
 *     u[k] = u_bias + d   if (y[k] − r) < −ε
 *     u[k] = u_bias − d   if (y[k] − r) > +ε
 *     u[k] = u[k−1]       otherwise   (hysteresis hold)
 *
 * Once the limit cycle settles (full-period durations — consecutive half-period
 * pairs, so an asymmetric relay's unequal halves still converge — within
 * LimitCycle::period_tolerance of one another):
 *
 *     Tᵤ = 2 · mean(half_period)
 *     Kᵤ = 4d / (π · √(a² − ε²))             (Åström-Hägglund, 1984)
 *
 * where `a` is half the peak-to-peak excursion of y about the setpoint. With
 * ε = 0 the expression reduces to Kᵤ = 4d / (π · a).
 *
 * Example: a relay test on a plant, then the phase-margin PID at the point it found.
 * @code
 * #include "damp/backend.hpp"
 * #include "damp/identification/relay_autotune.hpp"
 * #include "damp/design/pid_design.hpp"
 *
 * using namespace damp;
 *
 * constexpr float Ts = 0.02f;
 *
 * constexpr auto test = design::relay_test(
 *     {.amplitude = 1.0f, .hysteresis = 0.05f},
 *     Ts,
 *     design::LimitCycle<float>{.warmup = 2, .measure = 6, .period_tolerance = 0.05f},
 *     design::Timeout<float>{.seconds = 30.0f});
 * static constinit RelayAutotuner<float> tuner{test}; // a failed design does not compile
 *
 * // In the control loop, replace the controller with the tuner:
 * RelayAutotuneOutput<float> out = tuner.step(y);
 * float u = out.u;
 *
 * if (out.status == RelayAutotuneStatus::Done) {
 *     // The ultimate point moved onto the unit circle at −180° + 45°: a PID, Ti = 4 Td.
 *     const auto res = design::pid(
 *         design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, Ts, design::LoopShape{.phase_margin = 45.0f});
 *
 *     if (pid.set_gains(res)) { } // pid: the loop's PIDController<float>, which resumes normal control on the new gains
 *     // With a biased relay's static gain: design::Ultimate{.Ku = out.Ku, .Tu = out.Tu, .K = out.Ks}, design::AMIGO{}
 * }
 * @endcode
 *
 * The relay test produces a single Nyquist point at the ultimate frequency, so
 * any tuning rule downstream is operating on limited information. Kᵤ from a
 * symmetric-relay limit cycle relies on the relay's first-harmonic describing
 * function `N(a) = 4d/(πa)` and is typically accurate to ~15–25% on low-order
 * plants (higher harmonics not fully filtered); Tᵤ is accurate to a few percent
 * (just a zero-crossing measurement). Set RelayTestSpec::amplitude_neg
 * different from @c amplitude (positive) for an asymmetric/biased relay that
 * also estimates static gain Kₛ, which design::AMIGO needs: `Ultimate{.Ku, .Tu, .K = out.Ks}`.
 *
 * @see "Automatic tuning of simple regulators with specifications on phase and
 *      amplitude margins" (Åström & Hägglund, 1984), Automatica 20(5).
 *      https://doi.org/10.1016/0005-1098(84)90014-1
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), Chapter 8.
 * @see "Tuning PI Controllers for Integrator/Dead Time Processes"
 *      (Tyreus & Luyben, 1992), Ind. Eng. Chem. Res. 31(11).
 *      https://doi.org/10.1021/ie00011a019
 * @see pid_design.hpp: design::pid on a design::Ultimate (Kᵤ, Tᵤ, and Kₛ for AMIGO).
 *
 * @note The relay autotuner is a closed-loop *experiment driver*, not a
 *       tracking controller, and intentionally does not satisfy
 *       SisoController. Its `step(T y)` returns a struct
 *       `{u, status, Ku, Tu}` and runs a lifecycle state machine, so it
 *       cannot drop into `Cascade<Outer, Inner>` -- it temporarily
 *       *replaces* the controller for the duration of the experiment.
 */


#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/** @brief The limits of a relay test as its runtime holds them: the box its command is clamped into, which holds both relay levels. Unbounded by default. */
template<typename T = double>
struct RelayLimits {
    Bounds<1, T> actuator{}; ///< The command's box (ActuatorLimits; unbounded by default), which holds both relay levels

    /** @brief Whether the limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid(); }

    /** @brief Returns the limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr RelayLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::RelayLimits;

} // namespace detail

/**
 * @struct RelayTestSpec
 * @brief Specifies the relay amplitudes and hysteresis for a relay-feedback experiment.
 *
 * By default (`amplitude_neg == 0`) the relay is symmetric: `u = u_bias ± amplitude`. A positive
 * `amplitude_neg` other than `amplitude` makes an asymmetric (biased) relay: the positive half uses
 * `amplitude` and the negative half `amplitude_neg`. Its mean command is not zero, so the test can
 * also estimate the static gain @f$K_s \approx \bar y / \bar u@f$ (deviations about the operating
 * point) that `AMIGO` needs. A `hysteresis` above 0 rejects measurement noise: the relay switches
 * only when `|y − setpoint| > hysteresis`.
 *
 * @tparam T Scalar type (deduced from amplitude when the type is named)
 */
template<typename T = double>
struct RelayTestSpec {
    T                        amplitude{};         ///< Positive relay half-amplitude d⁺ [units of u], finite and > 0
    damp::type_identity_t<T> hysteresis{T{0}};    ///< Switching hysteresis ε around the setpoint [units of y], finite and ≥ 0 (default 0)
    damp::type_identity_t<T> amplitude_neg{T{0}}; ///< Negative relay half-amplitude d⁻ [units of u], finite and ≥ 0; 0 (default) matches d⁺ for a symmetric relay

    /** @brief Returns d⁺, the positive half-amplitude. */
    [[nodiscard]] constexpr T d_pos() const { return amplitude; }
    /** @brief Returns d⁻, the negative half-amplitude: amplitude_neg, or amplitude for a symmetric relay. */
    [[nodiscard]] constexpr T d_neg() const { return (amplitude_neg > T{0}) ? amplitude_neg : amplitude; }
    /** @brief Returns true when the two halves differ, so that the test estimates a static gain. */
    [[nodiscard]] constexpr bool asymmetric() const { return amplitude_neg > T{0} && amplitude_neg != amplitude; }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr RelayTestSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct LimitCycle
 * @brief Configures how many half-periods a relay test discards and averages, and the period-spread
 *        tolerance used to declare the oscillation settled.
 *
 * The test discards the first `warmup` half-periods as transient, then averages the next `measure`
 * half-periods to compute `Tu`. It rounds `measure` up to an even count, so that the unequal halves
 * of an asymmetric relay pair. The limit cycle counts as settled when the spread of its full
 * periods, `(max − min) / mean`, is at most `period_tolerance`. The defaults are `warmup = 2`,
 * `measure = 6`, and `period_tolerance = 0.05`. The design refuses `measure < 2`, or a tolerance that
 * is not finite and positive, with `DesignStatus::invalid_parameter`.
 */
template<typename T = double>
struct LimitCycle {
    using option_kind = kind::LimitCycle;          ///< Design option kind
    size_t warmup{2};                              ///< Initial half-periods discarded as transient (default 2)
    size_t measure{6};                             ///< Half-periods averaged for Tᵤ, ≥ 2 (rounded up to even; default 6)
    T      period_tolerance{static_cast<T>(0.05)}; ///< Largest spread of the full periods, (max − min)/mean, that counts as settled, > 0 (default 0.05)

    /** @brief Returns the same option in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr LimitCycle<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct Timeout
 * @brief Sets the maximum duration a relay-feedback experiment may run before failing.
 *
 * If the limit cycle has not settled within `seconds`, the experiment fails:
 * `RelayAutotuner::step()` reports `RelayAutotuneStatus::Failed`. The default is 30 s. The design
 * refuses a value that is not finite and positive with `DesignStatus::invalid_parameter`.
 */
template<typename T = double>
struct Timeout {
    using option_kind = kind::Timeout; ///< Design option kind
    T seconds{T{30}};                  ///< Maximum experiment duration before failure [s], > 0 (default 30)
};

/**
 * @brief Holds a relay test's design: the relay, the experiment around it, and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] RelayTestResult {
    RelayTestSpec<T>           relay{};                                 ///< Relay amplitudes d⁺, d⁻, and hysteresis ε
    OperatingPoint<0, 1, 1, T> operating_point{};                       ///< Loop operating point: bias u_bias in .u and setpoint r in .y
    LimitCycle<T>              cycle{};                                 ///< Warm-up count, measurement count, and period-spread tolerance
    T                          timeout{T{30}};                          ///< Maximum experiment duration before failure [s]
    detail::RelayLimits<T>     limits{};                                ///< Command clamp box (from ActuatorLimits; unbounded if omitted)
    T                          Ts{0};                                   ///< Experiment tick sample period [s]
    bool                       success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus               status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr RelayTestResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/** @brief Whether both relay levels u_bias + d⁺ and u_bias − d⁻ lie in `box`: a clipped level is not the d that Kᵤ = 4d/(πa) uses. */
template<typename T>
[[nodiscard]] constexpr bool relay_levels_fit(const design::RelayTestSpec<T>& relay, T bias, const Bounds<1, T>& box) {
    return box.valid() && box.lower(0) <= bias - relay.d_neg() && bias + relay.d_pos() <= box.upper(0);
}

} // namespace detail

namespace design {

/** @brief The relay's levels under the designs' own detail: design::relay_test checks them against its box as the autotuner's set_limits does. */
namespace detail {

using ::damp::detail::relay_levels_fit;

/** @brief The options design::relay_test takes: the command's box, the operating point, the limit cycle it measures, and the timeout. */
using relay_test_options = option_set<kind::ActuatorLimits, kind::OperatingPoint, kind::LimitCycle, kind::Timeout>;

/**
 * @brief A relay test's point in its scalar @p T, from its options: the bias in .u and the setpoint in .y, each 0 when left out
 *
 * A point with an .x, or with more than one entry in .u or .y, does not compile: the loop a relay
 * test drives has one input and one output, and no state the test knows.
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr OperatingPoint<0, 1, 1, T> relay_point_of(const Opts&... opts) {
    using Point = option_t<kind::OperatingPoint, OperatingPoint<>, Opts...>;
    constexpr bool kLoop = Point::states == 0 && Point::inputs <= 1 && Point::outputs <= 1;
    static_assert(
        kLoop,
        "A relay test's point is its loop's: the bias in .u and the setpoint in .y, one entry each, OperatingPoint{.x = {}, .u = {bias}, .y = {setpoint}}, the state not given."
    );
    OperatingPoint<0, 1, 1, T> out{};
    if constexpr (kLoop) {
        const Point point = option<kind::OperatingPoint>(OperatingPoint<>{}, opts...);
        if constexpr (Point::inputs == 1) {
            out.u[0] = static_cast<T>(point.u[0]);
        }
        if constexpr (Point::outputs == 1) {
            out.y[0] = static_cast<T>(point.y[0]);
        }
    }
    return out;
}

} // namespace detail

/**
 * @brief Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks
 *        its relay, operating point, limit cycle, timeout, and actuator limits.
 *
 * Designs Åström and Hägglund's relay-feedback experiment, which finds a plant's ultimate point. A
 * relay with hysteresis drives the plant into a sustained limit cycle, and the test estimates the
 * ultimate gain `Kᵤ` and period `Tᵤ` from the cycle's amplitude and period. The pair is a
 * `design::Ultimate`, a model `design::pid` tunes on: with `LoopShape` (the phase-margin design at
 * that point) or, if you also have the static gain `Kₛ`, with `AMIGO`. Build a `RelayAutotuner` from
 * the result and run it in place of the loop's controller during the experiment.
 *
 * By default (`amplitude_neg == 0`) the relay is symmetric, `u = u_bias ± d`. With a negative
 * half-amplitude `d⁻` other than `d⁺`, the mean command is not zero and the test also estimates the
 * static gain `Kₛ` that `AMIGO` needs. The hysteresis `ε` around the setpoint rejects measurement
 * noise: the relay switches only when `|y − r|` exceeds it.
 *
 * Most loops rest away from 0: give the test the point it oscillates about, an `OperatingPoint`
 * with the setpoint in `.y` and the command that holds it there in `.u`. Give `design::pid` the
 * same point, and the PID's command and limits are absolute, as the test's are.
 * `examples/control/relay_autotune/` runs the test on a heater and hands the loop to the PID it
 * tunes.
 *
 * @code
 * constexpr double kTs = 0.02;
 * // The loop rests at y = 1.0 on a command of 0.25: the relay steps 0.2 above and below that
 * constexpr design::OperatingPoint kPoint{.x = {}, .u = {0.25}, .y = {1.0}};
 * constexpr auto kTest = design::relay_test(
 *     {.amplitude = 0.2, .hysteresis = 0.05}, kTs, kPoint, design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}});
 *
 * static constinit RelayAutotuner tuner{kTest.as<float>()}; // RelayAutotuner<float>
 *
 * // At Done: a PID on the ultimate point, about the same point
 * auto tuned(const RelayAutotuneOutput<float>& out) {
 *     return design::pid(
 *         design::Ultimate{.Ku = out.Ku, .Tu = out.Tu},
 *         static_cast<float>(kTs),
 *         design::LoopShape{.phase_margin = 45.0f},
 *         kPoint.as<float>());
 * }
 * @endcode
 *
 * @param spec The relay: its half-amplitudes d⁺ and d⁻ and its hysteresis ε.
 * @param Ts Sample period the experiment ticks at [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind: `ActuatorLimits`, `OperatingPoint`,
 *             `LimitCycle`, and `Timeout`.
 * @return Design result (@ref RelayTestResult) holding the relay spec, operating point, limit-cycle
 *         settings, timeout, actuator limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: the relay's command is clamped into them. Both relay levels, `u_bias + d⁺` and
 *   `u_bias − d⁻`, must lie inside the box or on its ends, because a clipped level is not the `d`
 *   that `Kᵤ = 4d/(πa)` uses. The autotuner's `set_limits()` moves the box at run time.
 * - `OperatingPoint`: the loop's point. Give the bias `u_bias` in `.u`, the setpoint `r` in `.y`
 *   (each 0 if left out), and no state, `.x = {}`. The relay switches to `u_bias + d⁺` when
 *   `y < r − ε` and to `u_bias − d⁻` when `y > r + ε`. A point with an `.x`, or with more than one
 *   entry in `.u` or `.y`, does not compile.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the relay, `OperatingPoint`, `LimitCycle`, or `Timeout` is out of its domain,
 *   or `ActuatorLimits` is not a box or clips a relay level.
 *
 * @par Algorithm
 * The relay has hysteresis ε around the setpoint r. Its command is u_bias + d⁺ while y − r < −ε and
 * u_bias − d⁻ while y − r > ε, and it holds its last level in between. Once the limit cycle settles,
 * Tᵤ = 2·mean(half-period) and Kᵤ = 4d/(π·√(a² − ε²)), where a is half the peak-to-peak excursion of
 * y about the setpoint. At ε = 0 this is 4d/(πa). For an asymmetric relay, d = √(d⁺·d⁻).
 *
 * Kᵤ relies on the relay's first-harmonic describing function, N(a) = 4d/(πa). It is typically
 * accurate to 15–25% on low-order plants, which do not fully filter the higher harmonics. Tᵤ is a
 * zero-crossing measurement, accurate to a few percent. The test gives a single Nyquist point, so any
 * tuning rule that uses it works on limited information.
 *
 * @see "Automatic tuning of simple regulators with specifications on phase and
 *      amplitude margins" (Åström & Hägglund, 1984), Automatica 20(5).
 *      https://doi.org/10.1016/0005-1098(84)90014-1
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), Chapter 8.
 * @see "Tuning PI Controllers for Integrator/Dead Time Processes"
 *      (Tyreus & Luyben, 1992), Ind. Eng. Chem. Res. 31(11).
 *      https://doi.org/10.1021/ie00011a019
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr RelayTestResult<T> relay_test(const RelayTestSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::check_siso_options<detail::relay_test_options, Opts...>();
    using Result = RelayTestResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const auto         cycle = detail::option<kind::LimitCycle>(LimitCycle<T>{}, opts...);
    const T            timeout = static_cast<T>(detail::option<kind::Timeout>(Timeout<T>{}, opts...).seconds);
    const Bounds<1, T> box = detail::siso_actuator_limits_of<T>(opts...);
    Result             out{
        .relay = spec,
        .operating_point = detail::relay_point_of<T>(opts...),
        .cycle = {cycle.warmup, cycle.measure, static_cast<T>(cycle.period_tolerance)},
        .timeout = timeout,
        .limits = {box},
        .Ts = Ts,
    };
    const bool relay_ok = damp::finite_positive(spec.amplitude) && damp::finite_non_negative(spec.amplitude_neg) && damp::finite_non_negative(spec.hysteresis);
    const bool point_ok = damp::isfinite(out.operating_point.y[0]) && damp::isfinite(out.operating_point.u[0]);
    const bool cycle_ok = out.cycle.measure >= size_t{2} && damp::finite_positive(out.cycle.period_tolerance) && damp::finite_positive(timeout);
    if (!relay_ok || !point_ok || !cycle_ok || !detail::relay_levels_fit(spec, out.operating_point.u[0], box)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto relay_test(const RelayTestSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return relay_test(spec, T{0}, opts...);
}

} // namespace design

/** @brief Names the state of a relay test. */
enum class [[nodiscard]] RelayAutotuneStatus : uint8_t {
    Idle,      ///< Not started: no sample yet
    Warmup,    ///< Discarding the first half-periods, the transient
    Measuring, ///< Measuring half-periods until they settle
    Done,      ///< The limit cycle settled: Kᵤ and Tᵤ are measured
    Failed,    ///< The design failed, a reading was not finite, the timeout passed, or the cycle's amplitude is not above the hysteresis
};

/**
 * @brief Holds what one tick of a RelayAutotuner returns: the command to apply, and the result once there is one.
 */
template<typename T = float>
struct RelayAutotuneOutput {
    T                   u{T{0}};                           ///< Command to apply to the plant [units of u]
    RelayAutotuneStatus status{RelayAutotuneStatus::Idle}; ///< State of the test
    T                   Ku{T{0}};                          ///< Ultimate gain Kᵤ [units of u per unit of y]; valid once Done
    T                   Tu{T{0}};                          ///< Ultimate period Tᵤ [s]; valid once Done
    T                   Ks{T{0}};                          ///< Static gain Kₛ [units of y per unit of u], of use with an asymmetric relay only; valid once Done
};

/**
 * @brief Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives.
 *
 * Run it in place of the loop's controller for the duration of the test. Call `step(y)` every tick and
 * apply the command it returns. `step` returns a `RelayAutotuneOutput`: the command `.u`, the
 * `.status`, and once the test is done, the ultimate gain `.Ku`, the ultimate period `.Tu`, and the
 * static gain `.Ks`. The status is `Idle` before the first step, goes through `Warmup` and
 * `Measuring`, and ends at `Done` or `Failed`. At `Done`, `.Ku` and `.Tu` are the plant's ultimate
 * point, a `design::Ultimate` that `design::pid` tunes on: install its result with the PID's
 * `set_gains(res)` and go back to the PID. Until you do, the relay goes on switching. At `Failed` the
 * command is the bias. A reading that is not finite fails the test at once, so a lost sensor stops the
 * relay. `reset()` starts the test again.
 *
 * @code
 * constexpr double kTs = 0.02;
 * constexpr auto kTest = design::relay_test({.amplitude = 1.0, .hysteresis = 0.05}, kTs);
 * static constinit RelayAutotuner tuner{kTest.as<float>()}; // RelayAutotuner<float>
 * static constinit PIDController<float> pid{};             // no gains until the test gives them
 *
 * // Each tick, y about the setpoint the test ran at (0 here): the relay until the test is done, then the PID it tuned
 * float control(float y) {
 *     if (pid.valid()) {
 *         return pid.step(0.0f, y);
 *     }
 *     const auto out = tuner.step(y);
 *     if (out.status == RelayAutotuneStatus::Done) {
 *         const auto res = design::pid(
 *             design::Ultimate{.Ku = out.Ku, .Tu = out.Tu},
 *             static_cast<float>(kTs),
 *             design::LoopShape{.phase_margin = 45.0f});
 *         if (!pid.set_gains(res)) {
 *             tuner.reset(); // refused: test again
 *         }
 *     } else if (out.status == RelayAutotuneStatus::Failed) {
 *         tuner.reset();
 *     }
 *     return out.u;
 * }
 * @endcode
 *
 * A test about an `OperatingPoint` gives the same point to `design::pid`, whose PID then runs on
 * absolute readings and commands (`design::relay_test`'s example, and `examples/control/relay_autotune/`).
 *
 * With an asymmetric relay it also measures the static gain, `.Ks`, which `design::AMIGO` needs. A
 * failed design does not compile when constant-evaluated. At run time its status is `Failed` from the
 * start.
 *
 * It drives a test and has no reference, so it is not a `SisoController` and does not go inside a
 * `Cascade`.
 *
 * @tparam T Scalar type (float for embedded deployment)
 *
 * @see "Automatic tuning of simple regulators with specifications on phase and
 *      amplitude margins" (Åström & Hägglund, 1984), Automatica 20(5).
 *      https://doi.org/10.1016/0005-1098(84)90014-1
 */
template<typename T = float>
class RelayAutotuner {
    // ---- members ------------------------------------------------------------------------

    design::RelayTestSpec<T> relay_{};             ///< d⁺, ε, and d⁻
    T                        setpoint_{T{0}};      ///< r
    T                        bias_{T{0}};          ///< u_bias
    design::LimitCycle<T>    cycle_{};             ///< Half-periods discarded and measured, and the spread
    T                        timeout_{T{30}};      ///< [s] The experiment fails past this
    detail::RelayLimits<T>   limits_{};            ///< The command's box
    T                        Ts_{T{0}};            ///< [s] The tick's period
    bool                     valid_design_{false}; ///< Built from a successful design

    // the test's progress
    RelayAutotuneStatus status_{RelayAutotuneStatus::Idle};
    T                   elapsed_{T{0}};
    T                   time_since_last_crossing_{T{0}};
    T                   relay_sign_{T{1}};

    // the half-periods counted: discarded, then measured
    size_t warmup_count_{0};
    size_t measure_count_{0};

    // the half-periods measured, and the shortest and longest full periods
    T period_sum_{T{0}};
    T period_min_{damp::numeric_limits<T>::max()};
    T period_max_{T{0}};
    T previous_half_{T{0}};

    // the output's extremes: over the window, and over the half-period under way
    T peak_pos_{-damp::numeric_limits<T>::max()};
    T peak_neg_{damp::numeric_limits<T>::max()};
    T cycle_peak_pos_{-damp::numeric_limits<T>::max()};
    T cycle_peak_neg_{damp::numeric_limits<T>::max()};

    // the sums of the command's and the output's deviations over the window, for Kₛ
    T      sum_u_{T{0}};
    T      sum_y_{T{0}};
    size_t n_avg_{0};

    // the results
    T Ku_{T{0}};
    T Tu_{T{0}};
    T Ks_{T{0}};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a tuner with no design to run, to assign one to before its first step(). */
    constexpr RelayAutotuner() = default;

    /** @brief Constructs the tuner from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr RelayAutotuner(const design::RelayTestResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : RelayAutotuner(damp::as<T>(result)) {}

    /** @brief Constructs the tuner from its design: a failed one does not compile when constant-evaluated, and at run time status() is Failed. */
    constexpr RelayAutotuner(const design::RelayTestResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : relay_(design.relay),
          setpoint_(design.operating_point.y[0]),
          bias_(design.operating_point.u[0]),
          cycle_(design.cycle),
          timeout_(design.timeout),
          limits_(design.limits),
          Ts_(design.Ts),
          valid_design_(design.success && damp::finite_positive(design.Ts)),
          status_(valid_design_ ? RelayAutotuneStatus::Idle : RelayAutotuneStatus::Failed) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Advances the test one sample, and returns the command to apply with the status and the results.
     * @param y Plant output measured this tick
     * @return The command `.u`, the status, and the measured Kᵤ, Tᵤ, and Kₛ, valid once Done
     */
    [[nodiscard]] constexpr RelayAutotuneOutput<T> step(T y) {
        if (status_ != RelayAutotuneStatus::Done && !damp::isfinite(y)) {
            status_ = RelayAutotuneStatus::Failed; // the relay cannot switch on it, and its means would hold it
        }
        if (status_ == RelayAutotuneStatus::Failed) {
            return RelayAutotuneOutput<T>{saturate(bias_), status_, Ku_, Tu_};
        }

        const T err = y - setpoint_;

        if (status_ == RelayAutotuneStatus::Idle) {
            status_ = (cycle_.warmup > 0) ? RelayAutotuneStatus::Warmup
                                          : RelayAutotuneStatus::Measuring;
            // Kick the plant toward the setpoint on the first sample.
            relay_sign_ = (err >= T{0}) ? T{-1} : T{1};
            cycle_peak_pos_ = y;
            cycle_peak_neg_ = y;
        }

        if (y > cycle_peak_pos_) {
            cycle_peak_pos_ = y;
        }
        if (y < cycle_peak_neg_) {
            cycle_peak_neg_ = y;
        }

        // Hysteresis-relay decision: flip only when |err| exceeds ε.
        T desired_sign = relay_sign_;
        if (err > relay_.hysteresis) {
            desired_sign = T{-1};
        } else if (err < -relay_.hysteresis) {
            desired_sign = T{1};
        }

        const bool switched = (desired_sign != relay_sign_);
        relay_sign_ = desired_sign;

        if (switched && status_ != RelayAutotuneStatus::Done) {
            on_half_period_complete(time_since_last_crossing_, y);
            time_since_last_crossing_ = T{0};
        }

        time_since_last_crossing_ += Ts_;
        elapsed_ += Ts_;

        if (status_ != RelayAutotuneStatus::Done && elapsed_ > timeout_) {
            status_ = RelayAutotuneStatus::Failed;
        }

        const T u = saturate(bias_ + relay_half_amplitude());
        if (status_ == RelayAutotuneStatus::Measuring) {
            sum_u_ += (u - bias_);
            sum_y_ += (y - setpoint_);
            ++n_avg_;
        }

        return RelayAutotuneOutput<T>{
            u,
            status_,
            Ku_,
            Tu_,
            Ks_,
        };
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Starts the test again, all its data discarded; the status is Idle, or Failed on a failed design. */
    constexpr void reset() {
        status_ = valid_design_ ? RelayAutotuneStatus::Idle : RelayAutotuneStatus::Failed;
        elapsed_ = T{0};
        time_since_last_crossing_ = T{0};
        relay_sign_ = T{1};
        warmup_count_ = 0;
        measure_count_ = 0;
        period_sum_ = T{0};
        period_min_ = damp::numeric_limits<T>::max();
        period_max_ = T{0};
        previous_half_ = T{0};
        peak_pos_ = -damp::numeric_limits<T>::max();
        peak_neg_ = damp::numeric_limits<T>::max();
        cycle_peak_pos_ = -damp::numeric_limits<T>::max();
        cycle_peak_neg_ = damp::numeric_limits<T>::max();
        sum_u_ = T{0};
        sum_y_ = T{0};
        n_avg_ = 0;
        Ku_ = T{0};
        Tu_ = T{0};
        Ks_ = T{0};
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the command in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ActuatorLimits<1, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<1, T>>(limits()); }

    /**
     * @brief Changes the limits on the command, from the next step.
     *
     * It takes `ActuatorLimits`, as the design does. An end left out is unbounded. Refused (false, nothing
     * changed) for limits that are not a box, or that clip a relay level, which would no longer be the d that
     * Kᵤ is computed from.
     *
     * @param opts The new limits
     * @note One context owns the test: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::option_set<design::kind::ActuatorLimits>>(*this, opts...);
    }

    // ---- status and results -------------------------------------------------------------

    /** @brief Returns the state of the test: `Idle`, `Warmup`, `Measuring`, `Done`, or `Failed`. */
    constexpr RelayAutotuneStatus status() const { return status_; }
    /** @brief Returns the ultimate gain Kᵤ [units of u per unit of y]; valid once Done. */
    [[nodiscard]] constexpr T Ku() const { return Ku_; }
    /** @brief Returns the ultimate period Tᵤ [s]; valid once Done. */
    [[nodiscard]] constexpr T Tu() const { return Tu_; }
    /** @brief Returns the static gain Kₛ [units of y per unit of u], of use with an asymmetric relay only; valid once Done. */
    [[nodiscard]] constexpr T Ks() const { return Ks_; }

private:
    // ---- the limits it holds ------------------------------------------------------------

    friend struct detail::Access; // set_limits, on the limits as stored

    /** @brief Returns the limits as the test stores them (detail::Access). */
    [[nodiscard]] constexpr detail::RelayLimits<T> limits() const { return limits_; }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::RelayLimits<T>& lim) {
        if (!detail::relay_levels_fit(relay_, bias_, lim.actuator)) {
            return false;
        }
        limits_ = lim;
        return true;
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief @p u clamped into the command's box. */
    constexpr T saturate(T u) const { return limits_.actuator.saturate(u); }

    /** @brief Returns the signed half-amplitude for the current relay_sign_ (+ → d⁺, − → −d⁻). */
    [[nodiscard]] constexpr T relay_half_amplitude() const {
        if (relay_sign_ >= T{0}) {
            return relay_.d_pos();
        }
        return -relay_.d_neg();
    }

    /** @brief Returns the effective d for describing-function Ku (geometric mean of half-amplitudes). */
    [[nodiscard]] constexpr T effective_d() const {
        return damp::sqrt(relay_.d_pos() * relay_.d_neg());
    }

    /** @brief Counts a half-period that ended at the output @p y: a warm-up one, or a measured one, which may complete the window or restart it. */
    constexpr void on_half_period_complete(T half_period, T y) {
        if (status_ == RelayAutotuneStatus::Warmup) {
            ++warmup_count_;
            if (warmup_count_ >= cycle_.warmup) {
                begin_measuring(y);
            } else {
                // Continue warmup; reset per-half-period peaks for the next swing.
                cycle_peak_pos_ = y;
                cycle_peak_neg_ = y;
            }
            return;
        }

        if (status_ == RelayAutotuneStatus::Measuring) {
            if (cycle_peak_pos_ > peak_pos_) {
                peak_pos_ = cycle_peak_pos_;
            }
            if (cycle_peak_neg_ < peak_neg_) {
                peak_neg_ = cycle_peak_neg_;
            }

            period_sum_ += half_period;
            ++measure_count_;
            // Spread is judged on full periods (half-period pairs): an asymmetric
            // relay's positive and negative halves differ by design.
            if (measure_count_ % 2 == 0) {
                const T full_period = previous_half_ + half_period;
                if (full_period < period_min_) {
                    period_min_ = full_period;
                }
                if (full_period > period_max_) {
                    period_max_ = full_period;
                }
            }
            previous_half_ = half_period;

            cycle_peak_pos_ = y;
            cycle_peak_neg_ = y;

            if (measure_count_ >= cycle_.measure && measure_count_ % 2 == 0) {
                const T mean_half = period_sum_ / static_cast<T>(measure_count_);
                const T spread = (period_max_ - period_min_) / (T{2} * mean_half);
                if (spread <= cycle_.period_tolerance) {
                    finalize(mean_half);
                } else {
                    // Window did not settle; restart accumulation. The
                    // max_duration safety net catches stuck experiments.
                    begin_measuring(y);
                }
            }
        }
    }

    /** @brief Starts a measuring window at the output @p y, its sums and extremes cleared. */
    constexpr void begin_measuring(T y) {
        status_ = RelayAutotuneStatus::Measuring;
        measure_count_ = 0;
        period_sum_ = T{0};
        period_min_ = damp::numeric_limits<T>::max();
        period_max_ = T{0};
        previous_half_ = T{0};
        peak_pos_ = -damp::numeric_limits<T>::max();
        peak_neg_ = damp::numeric_limits<T>::max();
        cycle_peak_pos_ = y;
        cycle_peak_neg_ = y;
        sum_u_ = T{0};
        sum_y_ = T{0};
        n_avg_ = 0;
    }

    /** @brief Tᵤ, Kᵤ, and Kₛ from a settled window whose mean half-period is @p half_period_mean: Done, or Failed when the amplitude is within the hysteresis. */
    constexpr void finalize(T half_period_mean) {
        Tu_ = T{2} * half_period_mean;
        const T a = (peak_pos_ - peak_neg_) / T{2};
        const T hyst = relay_.hysteresis;
        // Use (a − ε)(a + ε) rather than a² − ε² so the cancellation-prone
        // subtraction never sits under the square root directly.
        const T arg = (a - hyst) * (a + hyst);
        if (arg <= T{0}) {
            status_ = RelayAutotuneStatus::Failed;
            return;
        }
        Ku_ = (T{4} * effective_d()) / (damp::numbers::pi_v<T> * damp::sqrt(arg));
        // Static gain from mean deviations over the measure window (asymmetric).
        if (n_avg_ > 0) {
            const T y_bar = sum_y_ / static_cast<T>(n_avg_);
            const T u_bar = sum_u_ / static_cast<T>(n_avg_);
            // Process static gain y/u from the biased cycle (needs ū ≠ 0, i.e.
            // an asymmetric relay; relative to the relay amplitude).
            if (damp::abs(u_bar) > eps<T>() * effective_d()) {
                Ks_ = y_bar / u_bar;
            } else {
                Ks_ = T{0};
            }
        }
        status_ = RelayAutotuneStatus::Done;
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
RelayAutotuner(const design::RelayTestResult<T>&) -> RelayAutotuner<T>;

} // namespace damp
