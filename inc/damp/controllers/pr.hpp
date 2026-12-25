// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pr.hpp
 * @brief Designs and runs the proportional-resonant law: design::pr(spec, Ts, opts...) →
 *        design::PRResult → PRController, one resonance or a bank of them at harmonics of a
 *        fundamental.
 *
 * @defgroup pr_controller Proportional-Resonant Controller
 * @brief Proportional-resonant control of AC references and disturbances, at one frequency or at
 *        a sparse set of harmonics (design::Harmonics)
 *
 * PR controllers provide infinite gain at a specific resonant frequency, achieving zero
 * steady-state error for sinusoidal references. They are the AC equivalent of PI controllers for
 * DC references.
 *
 * Common applications:
 * - Grid-tied inverter current control
 * - Active power filter harmonic compensation (a bank: Harmonics{{1, 5, 7, 11, 13}})
 * - Rotating reference frame alternatives (no Park transform needed)
 * - Motor torque-ripple cancellation
 *
 * Transfer function (non-ideal PR, @f$\omega_c > 0@f$):
 * @f[
 *   C(s) = K_p + \frac{2 K_i \omega_c\, s}{s^2 + 2 \omega_c s + \omega_0^2}
 * @f]
 * where @f$K_p@f$ is the proportional gain, @f$K_i@f$ the resonant (integral) gain,
 * @f$\omega_0@f$ the resonant frequency (e.g. @f$2\pi\cdot 50@f$ for a 50 Hz grid), and
 * @f$\omega_c@f$ the resonant-term bandwidth.
 *
 * Ideal PR (@f$\omega_c = 0@f$):
 * @f[
 *   C(s) = K_p + \frac{K_i s}{s^2 + \omega_0^2}
 * @f]
 * Infinite gain exactly at @f$\omega_0@f$; fragile to grid-frequency drift, so non-ideal PR with
 * a few rad/s of @f$\omega_c@f$ is preferred in practice.
 *
 * A bank, `design::pr(spec, Ts, design::Harmonics{{1, 5, 7}})`, adds one resonant term per
 * harmonic h, of gain @f$K_i/h@f$ at @f$h\omega_0@f$, with the proportional term once:
 * @f$C(s) = K_p + \sum_h R_h(s)@f$. It targets a specific, sparse set of harmonics with
 * independent resonators. Repetitive control (controllers/repetitive.hpp) rejects every harmonic
 * of a period with one delay loop instead.
 *
 * MATLAB® equivalent (non-ideal):
 * @code{.m}
 *   s = tf('s');
 *   C = Kp + 2*Ki*wc*s / (s^2 + 2*wc*s + w0^2);
 * @endcode
 *
 * @see "Proportional-resonant controllers and filters for grid-connected voltage-source
 *      converters" (Teodorescu, Blaabjerg, Liserre & Loh, 2006), IEE Proc. Electric Power
 *      Applications 153(5), doi:10.1049/ip-epa:20060008
 * @see "Stationary frame current regulation of PWM inverters with zero steady-state error"
 *      (Zmood & Holmes, 2003), IEEE Trans. Power Electronics 18(3), doi:10.1109/TPEL.2003.810852
 * @see filters/spectral.hpp (Goertzel, HarmonicAnalyzer) for detecting which harmonics to target
 */


#include "damp/backend.hpp"
#include "damp/controllers/detail/handover_fade.hpp"
#include "damp/controllers/detail/pr_resonator.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export
#include "damp/design/actuator_limits.hpp"          // IWYU pragma: export
#include "damp/design/anti_windup.hpp"              // IWYU pragma: export
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/detail/siso_point.hpp"
#include "damp/design/handover.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/parts.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (PRController<float, 1, void, Holds::handover>)
#include "damp/law.hpp"   // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/** @brief The limits a PR's set_limits takes. */
using pr_limit_kinds = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::IntegralLimits>;

/**
 * @brief The limits of a PR law as it holds them: on its command, on the command's rate in u's units per
 *        second, and on the resonant terms' sum, its integral term, which enters u with unit gain, so in
 *        u's units.
 *
 * Unbounded by default. PRController reads them as the options ActuatorLimits, ActuatorRateLimits, and
 * IntegralLimits. A resonant term oscillates about 0 and has no constant part, so its box holds 0.
 */
template<typename T = double>
struct PRLimits {
    Bounds<1, T> actuator{};      ///< The command u [lower, upper]
    Bounds<1, T> actuator_rate{}; ///< The command's rate [lower, upper], in u's units per second
    Bounds<1, T> resonant{};      ///< The resonant terms' sum, in u's units [lower ≤ 0 ≤ upper]

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PRLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Each is a box (every end finite, no lower end above its upper one), and the resonant one holds 0. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid() && resonant.valid() && resonant.contains(T{0}); }
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::PRLimits;

} // namespace detail

/**
 * @struct PRSpec
 * @brief Sets a proportional-resonant controller's proportional gain, resonant gain, resonant
 *        frequency, and bandwidth.
 *
 * Give all four numbers: `design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, Ts)`. With
 * `design::Harmonics` among the options they describe the fundamental: the harmonic of order
 * @f$h@f$ gets the gain @f$K_i / h@f$ at @f$h\omega_0@f$, and `Kp` is applied once. How the resonant
 * terms respond to a clamp is not part of the linear law. An `AntiWindup` option sets it, as on
 * `design::pid`, and the result's `PRGains` holds its tracking time beside these four gains.
 *
 * @tparam T Scalar type (deduced from Kp, or from Ts where `design::pr` takes the spec in bare braces)
 */
template<typename T = double>
struct PRSpec {
    static_assert(damp::is_floating_point_v<T>, "PRSpec's gains are floating-point: PRSpec{.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}.");
    T                        Kp{};        ///< Proportional gain Kp, finite
    damp::type_identity_t<T> Ki{};        ///< Resonant (integral) gain Kᵢ at ω₀, finite
    damp::type_identity_t<T> frequency{}; ///< Resonant frequency ω₀/2π [Hz], > 0, the fundamental's in a bank: 50 for a 50 Hz grid
    damp::type_identity_t<T> bandwidth{}; ///< Resonant bandwidth ωc [rad/s], ≥ 0; 0 is the ideal PR, and 5–15 rad/s is typical of a non-ideal one
};

/**
 * @struct PRGains
 * @brief Holds a proportional-resonant law's gains, frequency, and tracking time, which
 *        `PRController` retunes at run time.
 *
 * design::pr fills it from its PRSpec and the tracking time of an AntiWindup among its options (0
 * without one), as design::pid fills PIDGains from Parallel or Standard and its options. With
 * design::Harmonics the gains are the fundamental's: each harmonic h gets Kᵢ/h at h·ω₀
 * (@ref harmonic), and Kp is applied once.
 */
template<typename T = double>
struct PRGains {
    T Kp{};        ///< Proportional gain (finite)
    T Ki{};        ///< Resonant (integral) gain (finite): the resonant term's gain at ω₀
    T frequency{}; ///< [Hz] Resonant frequency ω₀/2π, the fundamental's in a bank, e.g. 50 for a 50 Hz grid (> 0)
    T bandwidth{}; ///< [rad/s] Resonant-term bandwidth (≥ 0); 0 = ideal PR, 5–15 rad/s typical non-ideal

    /**
     * @brief Sets the back-calculation tracking time T_t [s] (≥ 0; AntiWindup::tracking_time): ΔR =
     *        min(Ts/T_t, 1)(u_sat − (u + u_ff)); 0: the resonant terms hold against a clamp.
     */
    T tracking_time{};

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PRGains<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Returns the resonant term at the harmonic @p h of ω₀: Kᵢ/h at h·ω₀, no proportional term (the zero law for h = 0). */
    [[nodiscard]] constexpr PRGains harmonic(size_t h) const {
        if (h == 0) {
            return PRGains{};
        }
        const T order = static_cast<T>(h);
        return PRGains{.Kp = T{0}, .Ki = Ki / order, .frequency = frequency * order, .bandwidth = bandwidth, .tracking_time = tracking_time};
    }

    /**
     * @brief Continuous-time transfer function C(s) = Kp + R(s), highest power of s first
     *
     * Non-ideal (ω_c > 0): num = {Kp, 2ω_c(Kp + Kᵢ), Kp·ω₀²}, den = {1, 2ω_c, ω₀²}.
     * Ideal (ω_c = 0): num = {Kp, Kᵢ, Kp·ω₀²}, den = {1, 0, ω₀²}.
     */
    [[nodiscard]] constexpr TransferFunction<3, 3, T> to_continuous_transfer_function() const {
        const T w0 = T{2} * damp::numbers::pi_v<T> * frequency;
        const T w0_sq = w0 * w0;
        if (bandwidth > T{0}) {
            return TransferFunction<3, 3, T>{
                .num = {Kp, T{2} * bandwidth * (Kp + Ki), Kp * w0_sq},
                .den = {T{1}, T{2} * bandwidth, w0_sq},
            };
        }
        return TransferFunction<3, 3, T>{
            .num = {Kp, Ki, Kp * w0_sq},
            .den = {T{1}, T{0}, w0_sq},
        };
    }

    /**
     * @brief Continuous-time state-space of C(s) (2nd order SISO)
     *
     * Controllable canonical form; D = Kp carries the proportional feedthrough. The resonant C
     * row is [0, 2Kᵢω_c] (non-ideal) or [0, Kᵢ] (ideal).
     */
    [[nodiscard]] constexpr StateSpace<2, 1, 1, T> to_continuous_state_space() const {
        const T w0 = T{2} * damp::numbers::pi_v<T> * frequency;
        const T w0_sq = w0 * w0;
        const T c_res = (bandwidth > T{0}) ? (T{2} * Ki * bandwidth) : Ki;
        return StateSpace{
            .A = Matrix<2, 2, T>{{T{0}, T{1}}, {-w0_sq, -T{2} * bandwidth}},
            .B = Matrix<2, 1, T>{{T{0}}, {T{1}}},
            .C = Matrix<1, 2, T>{{T{0}, c_res}},
            .D = Matrix<1, 1, T>{{Kp}},
        };
    }
};

/**
 * @struct Harmonics
 * @brief Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}`.
 *
 * Each listed order @f$h@f$ gets one resonant term, of gain @f$K_i / h@f$ at @f$h\omega_0@f$. The
 * proportional term is applied once. Without this option the controller has one resonance, at
 * @f$\omega_0@f$.
 *
 * List each order once, in increasing order, with the fundamental 1 first when it is among them. A
 * clamp's excess is taken from the resonators in that order, and two resonators at one frequency
 * would double its gain. The design refuses with `DesignStatus::invalid_parameter` an order of 0
 * (DC is not a resonant target), an order listed twice or below the one before it, and a resonance
 * at or above Nyquist. The length is deduced from the list: `Harmonics{1, 5, 7}` or
 * `Harmonics{{1, 5, 7}}`.
 *
 * Use a bank to target a few specific harmonics with independent resonators. Use
 * `design::repetitive` to reject every harmonic of a period with one delay loop.
 *
 * @tparam N Number of listed harmonic orders (≥ 1; an empty list does not compile)
 */
template<size_t N>
struct Harmonics {
    static_assert(N >= 1, "Harmonics lists at least one order: Harmonics{{1, 5, 7}}.");
    static constexpr size_t listed = N;  ///< Number of listed harmonic orders (resonators)
    using option_kind = kind::Harmonics; ///< Design option kind
    size_t orders[N]{};                  ///< Strictly increasing harmonic orders h ≥ 1 (1 is the fundamental)
};

/** @brief Harmonics{1, 5, 7}: N from the orders, as Poles{…} takes its count. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
Harmonics(I, Rest...) -> Harmonics<1 + sizeof...(Rest)>;
/** @brief Harmonics{{1, 5, 7}} and Harmonics{.orders = {1, 5, 7}}: N from the braces. */
template<size_t N>
Harmonics(size_t (&&)[N]) -> Harmonics<N>;

/**
 * @struct PRResult
 * @brief Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics
 *        it resonates at, the limits the law starts with, and Ts.
 *
 * Produced by design::pr. The runtime, PRController, discretizes each resonant term by Tustin at
 * its pre-warped frequency (@ref to_state_space is the same model).
 *
 * A design about an operating point (`Holds::point`) holds the loop's u_op and y_op, and one with a
 * design::Handover (`Holds::handover`) its fade time; without them the result holds nothing for them.
 *
 * @tparam T     Scalar
 * @tparam NH    Resonators (1 without design::Harmonics)
 * @tparam Parts What the design holds beyond its gains and limits (damp::Holds): its operating point, its Handover's fade time
 */
template<typename T = double, size_t NH = 1, Holds Parts = Holds::none>
struct [[nodiscard]] PRResult {
    static_assert(NH >= 1, "A PR law has at least one resonator.");
    static constexpr size_t resonators = NH;                                 ///< The resonant terms
    static constexpr bool   kHandover = detail::has(Parts, Holds::handover); ///< The design took a Handover
    static constexpr bool   kPoint = detail::has(Parts, Holds::point);       ///< The design is about an operating point
    using Point = detail::maybe<kPoint, OperatingPoint<0, 1, 1, T>, detail::SisoSlot::siso_design_point>;
    using FadeTime = detail::maybe<kHandover, T, detail::PrSlot::pr_design_fade>;

    PRGains<T>                     gains{};                             ///< Fundamental gains Kp, Kᵢ, ω₀, and ωc, plus anti-windup tracking time T_t
    damp::array<size_t, NH>        harmonics{};                         ///< Harmonic order h of each resonator, with gain Kᵢ/h at h·ω₀ ({1} without Harmonics)
    detail::PRLimits<T>            limits{};                            ///< Initial limits on the command, its rate, and the sum of the resonant terms
    T                              Ts{};                                ///< Fixed-rate tick sample period [s]
    bool                           success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                   status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed
    [[no_unique_address]] FadeTime fade_time{};                         ///< [s] Handover::fade_time, on a design that took a Handover

    /** @brief The loop's input and output at the operating point, u_op and y_op, on a design about one (an OperatingPoint option) */
    [[no_unique_address]] Point operating_point{};

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr PRResult<U, NH, Parts> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Returns the continuous law of resonator @p i: its harmonic's resonant term, and Kp on the first. */
    [[nodiscard]] constexpr PRGains<T> resonator(size_t i) const {
        PRGains<T> g = gains.harmonic(harmonics[i]);
        g.Kp = (i == 0) ? gains.Kp : T{0};
        return g;
    }

    /**
     * @brief Returns the continuous-time state-space model of the law, Kp + Σ R_h(s): the
     *        resonators in parallel.
     *
     * State dimension 2·NH, resonator i in states 2i and 2i + 1. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<2 * NH, 1, 1, T> to_continuous_state_space() const {
        if (!success) {
            return {};
        }
        return bank<NH - 1>([this](size_t i) { return resonator(i).to_continuous_state_space(); });
    }

    /**
     * @brief Returns the continuous-time transfer function of the law: closed form for one
     *        resonator, of @ref to_continuous_state_space for a bank. A failed design has the
     *        numerator 0.
     */
    [[nodiscard]] constexpr TransferFunction<(2 * NH) + 1, (2 * NH) + 1, T> to_continuous_transfer_function() const {
        if constexpr (NH == 1) {
            if (success) {
                return resonator(0).to_continuous_transfer_function();
            }
        }
        return ::damp::to_transfer_function(to_continuous_state_space());
    }

    /**
     * @brief The law as a discrete state-space block from [r; y] to u, what design::close_loop and the
     *        margins close on the plant
     *
     * The runtime's tick on r − y, discretized the way @ref PRController does: each resonator is
     * rebuilt at its pre-warped frequency @f$\omega' = (2/T_s)\tan(\omega T_s/2)@f$ and mapped with
     * @f$s = (2/T_s)(z-1)/(z+1)@f$, so each digital resonance sits exactly on its ω. The limits are
     * not part of it. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<2 * NH, 2, 1, T> to_state_space() const {
        if (!success) {
            return {.Ts = Ts};
        }
        return detail::error_law(bank<NH - 1>([this](size_t i) {
            PRGains<T> warped = resonator(i);
            warped.frequency = detail::pr_prewarped_frequency(warped.frequency, Ts);
            return *discretize(warped.to_continuous_state_space(), Ts, DiscretizationMethod::Tustin);
        }));
    }

private:
    /** @brief The resonators 0 … I of @p section in parallel. */
    template<size_t I, typename Section>
    [[nodiscard]] static constexpr StateSpace<2 * (I + 1), 1, 1, T> bank(const Section& section) {
        if constexpr (I == 0) {
            return section(0);
        } else {
            return *::damp::parallel(bank<I - 1>(section), section(I));
        }
    }
};

namespace detail {

/** @brief The options design::pr takes. An IntegralAction is an LQ design's: check_siso_options refuses it with its own message. */
using pr_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::IntegralLimits, kind::AntiWindup, kind::Harmonics, kind::Handover, kind::OperatingPoint>;

/** @brief The resonators a PR design's options give: as many as a Harmonics lists, else 1. */
template<typename... Opts>
inline constexpr size_t pr_resonators = (option_count<kind::Harmonics, Opts...> > 0) ? listed_by<kind::Harmonics, Opts...> : size_t{1};

/** @brief The harmonic orders among `opts`: a Harmonics' list, else the fundamental alone. */
template<size_t NH, typename... Opts>
[[nodiscard]] constexpr damp::array<size_t, NH> pr_harmonics_of(const Opts&... opts) {
    damp::array<size_t, NH> out{};
    if constexpr (option_count<kind::Harmonics, Opts...> > 0) {
        const auto given = the<kind::Harmonics>(opts...);
        for (size_t i = 0; i < NH; ++i) {
            out[i] = given.orders[i];
        }
    } else {
        (static_cast<void>(opts), ...);
        out[0] = 1;
    }
    return out;
}

} // namespace detail

/**
 * @brief Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts.
 *
 * Designs a proportional-resonant (PR) controller, the AC counterpart of a PI. Use it for a sine at a
 * known frequency, such as a grid current in a stationary frame, where a PI would need the signal
 * turned to DC by a Park transform first. It has a proportional term and a resonant term. With @f$\omega_c = 0@f$ the resonant term's gain is
 * infinite at @f$\omega_0@f$, so a sinusoidal reference or disturbance at that frequency leaves no
 * steady-state error. With a `design::Harmonics` option the controller is a bank, with one resonant
 * term per listed harmonic of @f$\omega_0@f$. Deploy as `Law<kRes, T>` or construct a
 * `PRController` from the result.
 *
 * Give all four numbers of the spec. The scalar type follows `Ts`, so a braced spec needs no
 * template argument: `design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, kTs)`. The ideal
 * PR, @f$\omega_c = 0@f$, has its infinite gain only at @f$\omega_0@f$ and is fragile to a drift in
 * the grid's frequency. In practice, prefer a non-ideal PR with a few rad/s of @f$\omega_c@f$.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * // 50 Hz grid current controller at 10 kHz, clamped to the bus, unwinding over 2 ms
 * constexpr auto kCurrent = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, kTs,
 *                                      design::ActuatorLimits{.lower = -400.0, .upper = 400.0},
 *                                      design::AntiWindup{.tracking_time = 2e-3});
 * static constinit Law<kCurrent, float> current; // each tick: v = current.step(i_ref, i_meas);
 * // Fundamental plus 5th and 7th line harmonics, Kᵢ/h at h·ω₀
 * constexpr auto kBank = design::pr({.Kp = 0.5, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, kTs,
 *                                   design::Harmonics{{1, 5, 7}});
 * @endcode
 *
 * @param spec Proportional gain Kp, resonant gain Kᵢ, resonant frequency [Hz], and bandwidth ωc [rad/s].
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PRResult) holding the gains (with the AntiWindup's tracking time, or
 *         0 without one), harmonic orders, initial limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the command `step()` returns, and the resonators hold against that
 *   clamp.
 * - `ActuatorRateLimits`: limits the command's rate, and the resonators hold against that clamp too.
 * - `IntegralLimits`: clamps the resonant terms' sum. The limits must contain 0, because a resonant
 *   term has no constant part. A bound the oscillation reaches clips it, so set it beyond the
 *   amplitude the law needs in steady state: it guards against the resonators winding up in an open
 *   loop or a fault.
 * - `AntiWindup`: acts on the resonant terms. Its tracking time is `PRGains::tracking_time`, which
 *   `set_gains()` retunes.
 * - `Harmonics`: gives one resonator per listed order (`PRResult::harmonics`), and the spec's gains
 *   are the fundamental's.
 * - `Handover`: after a `track(u, r, y)`, the first command is `u` clamped into the actuator
 *   limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. A
 *   resonator holds no constant, so without it a constant `u` comes back short by about
 *   @f$(\omega_0 T_s)^2 u@f$. With a `u` at the resonance, the first command is the last sample
 *   tracked, and the fade takes the step to the next one.
 * - `OperatingPoint`: the loop's input and output where it works, `{.x = {}, .u, .y}`. The resonators
 *   hold no constant, so `u_op` passes beside them, and the command's limits are absolute. The
 *   `IntegralLimits` bound the resonators' sum alone, without `u_op`.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a gain or tracking time is out of domain, a `Harmonics` order is 0,
 *   orders are duplicated or not strictly increasing, a resonant frequency reaches or exceeds the
 *   Nyquist limit `π/Ts`, a resonator coefficient overflows at `Ts`, a limit is not a box, the
 *   resonant limits do not contain 0, or a `Handover`'s `fade_time` is not finite and positive. A
 *   refused design has zero gains.
 *
 * @par Algorithm
 * Each resonant section is
 * @f[
 *   R(s) = \frac{2 K_i \omega_c\, s}{s^2 + 2 \omega_c s + \omega_0^2} \quad (\omega_c > 0),\qquad
 *   R(s) = \frac{K_i s}{s^2 + \omega_0^2} \quad (\omega_c = 0),
 * @f]
 * and a harmonic bank forms @f$C(s) = K_p + \sum_h R_h(s)@f$ with gain @f$K_i/h@f$ at
 * @f$h\omega_0@f$. The runtime discretizes each resonator by Tustin at its pre-warped frequency
 * @f$\omega' = (2/T_s)\tan(\omega T_s/2)@f$, so each digital resonance is exactly at its
 * @f$\omega@f$.
 *
 * @note Compare with MATLAB®'s transfer-function form of the non-ideal law: `s = tf('s')` and
 *       `C = Kp + 2 * Ki * wc * s / (s^2 + 2 * wc * s + w0^2)`.
 * @see "Proportional-resonant controllers and filters for grid-connected voltage-source
 *      converters" (Teodorescu, Blaabjerg, Liserre & Loh, 2006), IEE Proc. Electric Power
 *      Applications 153(5), doi:10.1049/ip-epa:20060008
 * @see "Stationary frame current regulation of PWM inverters with zero steady-state error"
 *      (Zmood & Holmes, 2003), IEEE Trans. Power Electronics 18(3), doi:10.1109/TPEL.2003.810852
 */
template<typename T = double, typename... Opts>
    requires(!detail::design_option<T>)
constexpr PRResult<T, detail::pr_resonators<Opts...>, detail::siso_parts<Opts...>> pr(const PRSpec<T>& spec, T Ts, const Opts&... opts) {
    constexpr bool kRequired = !detail::asks_no_margins<Opts...>;
    static_assert(
        !kRequired,
        "A PR law from its spec is not tuned on a plant, so there is no loop for a Require to check: measure its loop on the plant with "
        "design::loop_margins(plant, res), and refuse it there."
    );
    if constexpr (!kRequired) {
        detail::check_siso_options<detail::pr_options, Opts...>(); // the rest, once a Require is refused with its own message
        static_cast<void>(detail::check_loop_point<Opts...>());
    }
    using Result = PRResult<T, detail::pr_resonators<Opts...>, detail::siso_parts<Opts...>>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }

    Result out{
        .gains = {.Kp = spec.Kp, .Ki = spec.Ki, .frequency = spec.frequency, .bandwidth = spec.bandwidth, .tracking_time = detail::tracking_time_of<T>(opts...)},
        .harmonics = detail::pr_harmonics_of<Result::resonators>(opts...),
        .limits = {.actuator = detail::siso_actuator_limits_of<T>(opts...), .actuator_rate = detail::siso_actuator_rate_limits_of<T>(opts...), .resonant = detail::siso_integral_limits_of<T>(opts...)},
        .Ts = Ts,
    };
    if constexpr (Result::kHandover) {
        out.fade_time = static_cast<T>(detail::the<kind::Handover>(opts...).fade_time); // finite_positive in T too: a double that underflows a float is refused
        if (!damp::finite_positive(out.fade_time)) {
            return detail::refused<Result>(DesignStatus::invalid_parameter);
        }
    }
    const PRGains<T>& g = out.gains;
    if (!detail::take_loop_point(out, opts...) || !out.limits.valid() || !detail::pr_bank_coefficients(g.Kp, g.Ki, g.frequency, g.bandwidth, g.tracking_time, Ts, out.harmonics)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    detail::set_status(out, DesignStatus::ok);
    return out;
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto pr(const PRSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return pr(spec, T{0}, opts...);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without
 *        steady-state error.
 *
 * A proportional path runs beside one resonant section per resonance. `NH = 1` is the PR law at
 * `ω₀`. A bank (`design::Harmonics`) runs one resonator per harmonic `h`, of gain `Ki/h` at `h·ω₀`.
 * `Law<kRes, float>` of a `constexpr` design is this type with its gains as constants of the type.
 * Use `PRController` for a design made at start-up. `set_gains` and `set_frequency`, to follow the
 * grid, need gains held as members: a `PRController`, or the `Law`'s `::Tunable`.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * static constinit PRController pr{design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, kTs).as<float>()};
 * // each tick:
 * float u = pr.step(i_ref, i_meas);
 * @endcode
 *
 * @par Limits and anti-windup
 * The sum of the resonant terms is clamped into `integral_limits()` (`IntegralLimits`), then
 * the command's move into `actuator_rate_limits()` times Ts, then the command into
 * `actuator_limits()`.
 *
 * Against the last two clamps, and one reported with `back_calculate`, the resonators give back
 * what the tick added to their outputs, in the order listed, until the command meets the clamp
 * (conditional integration). With a tracking time they unwind instead, by
 * `min(Ts/tracking_time, 1)` of what the clamp cut off (back-calculation), past 0 where the proportional
 * part alone is past the limit.
 *
 * The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff`
 * after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()`
 * it is from 0.
 *
 * @par Handover
 * With a `design::Handover{.fade_time}` among the design's options, the first `step` after a
 * `track` is the input tracked, clamped into the actuator limits, and the mismatch with the law's
 * own command decays by `exp(−Ts/fade_time)` each tick. The resonators take it as a feedforward,
 * not as a clamp. Without one the law holds nothing for it and adds no work to the tick.
 *
 * @par Operating point
 * A design about a point (an `OperatingPoint` option) gives a law whose command is `u_op` plus the proportional and resonant terms, so at
 * rest at the point it is `u_op`. The command, the limits on it, `track`'s u, `back_calculate`'s arguments, and
 * `last_command()` are absolute. The error e = r − y has no point: `y_op` cancels in it, so the law holds
 * `y_op` for `operating_point()` alone. `step(e)` and `step(r, y)` are the same tick. `resonant()` and its limits
 * are the resonators' sum, without `u_op`.
 *
 * @par Changing gains, frequency, and limits
 * They take effect at the next tick. A retune keeps each resonator's output and its increment, so
 * the command does not jump. Each setter returns false and changes nothing for a value out of its
 * domain:
 * @code
 * if (!pr.set_frequency(pll.frequency())) { } // a PLL's estimate, in Hz: refused at or above Nyquist
 * if (!pr.set_limits(design::ActuatorLimits{.lower = -v_bus, .upper = v_bus})) { } // the other limits stay
 * @endcode
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. The same goes for a sample period
 * that is not positive, a gain out of its domain, a limit that is not a box, or resonant limits
 * that do not hold 0. At run time it leaves `valid()` false, and `step()` returns 0.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(e), step(r, y) | one tick on the error e = r − y |
 * | track(u, e), track(u, r, y) | in place of each `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the law clamped the command |
 * | gains(), set_gains(g) | the gains in force (`design::PRGains`); changes them at run time |
 * | set_frequency(f) | changes the resonant frequency [Hz] alone |
 * | set_gains(res) | installs another design of `design::pr` at the same harmonics and sample period, and keeps the limits and the memory |
 * | actuator_limits(), actuator_rate_limits(), integral_limits() | the limits on the command, on its rate, and on the resonant terms' sum |
 * | set_limits(opts...) | changes the limits given, and keeps the others |
 * | resonant(), harmonics() | the sum of the resonant terms in the last command; the order of each resonator |
 * | last_command(), sample_time() | the last command; the sample period |
 * | saturated() | whether the last command is at a limit, on a law without an `ActuatorRateLimits` |
 * | operating_point(), set_operating_point(op) | the point the law works about, u_op and y_op, on a design about one; moves it at run time |
 * | valid(), reset() | whether the law runs; clears the resonators, the last command, and a handover's mismatch |
 *
 * @par Algorithm
 * Each resonator is
 * @f[
 *   R(s) = \frac{2 K_i \omega_c s}{s^2 + 2\omega_c s + \omega_0^2}\;\;(\omega_c > 0),\qquad
 *   R(s) = \frac{K_i s}{s^2 + \omega_0^2}\;\;(\omega_c = 0),
 * @f]
 * discretized by Tustin, @f$s = (2/T_s)(z-1)/(z+1)@f$, at its pre-warped frequency. The peak of the
 * discrete resonator then lies exactly on the resonance, which keeps the steady-state error at 0
 * there. Without the pre-warping it would lie off it, most of all for a high harmonic or a slow
 * sample rate.
 *
 * @tparam T     Scalar type (default: float)
 * @tparam NH    Resonators (1: the PR law at ω₀)
 * @tparam Gains Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and
 *               its `::Tunable` name it
 * @tparam Parts What the law holds beyond its gains (damp::Holds; on its own members, a Law's design
 *               says): `Holds::point`, it works about an operating point; `Holds::handover`, the command after a `track` fades from the input tracked
 *               (design::Handover)
 */
template<typename T = float, size_t NH = 1, typename Gains = void, Holds Parts = Holds::none>
class PRController {
    static_assert(NH >= 1, "A PR law has at least one resonator.");

    /** @brief The gains' storage. */
    using Store = detail::gain_store_t<
        Gains,
        detail::PRGainSet<
            T, NH, detail::PRParts::tracking | detail::PRParts::resonant_limit | detail::part_if(detail::has(Parts, Holds::handover), detail::PRParts::handover),
            detail::SisoShape{.point = detail::has(Parts, Holds::point)}>>;

    using GainSet = Store::Set;                                   ///< The set it holds: its type says which terms
    using Fixed = detail::fixed_limits_t<Store>;                  ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>; ///< The command's limits held, and its record

    static constexpr bool kHeld = !Store::constant;                   ///< The gains are members: set_gains changes them
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>; ///< The limits are members: set_limits changes them
    static constexpr bool kTracking = GainSet::tracking;              ///< A tracking time is held: the runtime's, or a design's with T_t > 0
    static constexpr bool kResonantLimit = GainSet::resonant_limit;   ///< A limit on the resonant terms' sum is held
    static constexpr bool kHO = GainSet::handover;                    ///< The command after a track fades from the input tracked
    static constexpr bool kPoint = Command::holds_point;              ///< The law works about an operating point

    /** @brief The resonant terms' limit, where held as a member. */
    using ResonantLimit = detail::maybe<kResonantLimit && kLimitsHeld, Bounds<1, T>, detail::PrSlot::pr_resonant_limit>;

    /** @brief The handover's mismatch, where the design took a Handover. */
    using Fade = detail::maybe<kHO, detail::HandoverFade<T, T, detail::Off<detail::PrSlot::pr_fade_decay>>, detail::PrSlot::pr_handover>;

    template<typename, size_t, typename, Holds>
    friend class PRController;

    friend struct detail::Access; // the hooks the composites read

    /** @brief Whether the law holds a limit of the option kind @p Kind: the runtime does; a `constexpr` design's Law and its ::Tunable only where the design gives it. */
    template<typename Kind>
    static constexpr bool holds_limit = Command::template holds<Kind> || (damp::is_same_v<Kind, design::kind::IntegralLimits> && kResonantLimit);

    // ---- members ------------------------------------------------------------------------

    damp::array<detail::PRResonator<T>, NH> res_{};     ///< One resonant section's memory per harmonic
    [[no_unique_address]] Store             k_{};       ///< The gains, harmonics, T_s, and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    [[no_unique_address]] ResonantLimit     res_lim_{}; ///< The resonant terms' sum's limits, in u's units (IntegralLimits; unbounded by default): none where the design leaves them out
    [[no_unique_address]] Fade              fade_{};    ///< The handover's mismatch: no storage without a Handover
    [[no_unique_address]] Command           cmd_{};     ///< The command's limits and its move's (those held), the last command step() returned or track() recorded, the next move's base, and the last tick's status

    /** @brief False when built from a design it refuses (step() returns 0); always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned. */
    constexpr PRController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr PRController(const design::PRResult<U, NH, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : PRController(damp::as<T>(result)) {}

    /**
     * @brief Runs a design of `design::pr`, with its gains, its harmonics, its limits, and its
     *        sample period.
     *
     * A design can be assigned too: `PRController<float> pr = design::pr(spec, kTs).as<float>();`.
     * One the law refuses does not compile when it is constant-evaluated, and at run time leaves
     * `valid()` false.
     */
    constexpr PRController(const design::PRResult<T, NH, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : res_lim_(detail::held_or_off<ResonantLimit>(result.limits.resonant)),
          cmd_(result.limits.actuator, result.limits.actuator_rate, result.Ts) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!damp::finite_positive(result.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = result.success && damp::finite_positive(result.Ts) && admits(result.limits) && take(result.gains, result.Ts, result.harmonics);
        if constexpr (kHO && kHeld) {
            k_.set.fade = detail::fade_decay(result.Ts, result.fade_time);
        }
        cmd_.start_about(result);
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a gain out of its domain, a limit that is not a box, or resonant limits without 0
        }
    }

    /** @brief Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit PRController(const PRController<U, NH, G, Parts>& o)
        : res_lim_(detail::held_or_off<ResonantLimit>(damp::as<T>(o.limits().resonant))),
          cmd_(o.cmd_, static_cast<T>(o.sample_time())) {
        for (size_t i = 0; i < NH; ++i) {
            res_[i] = detail::PRResonator<T>(o.res_[i]);
        }
        valid_ = o.valid_ && admits(damp::as<T>(o.limits())) && take(damp::as<T>(o.gains()), static_cast<T>(o.sample_time()), o.harmonics());
        if constexpr (kHO) {
            k_.set.fade = static_cast<T>(o.k_->fade);
            fade_.offset = static_cast<T>(o.fade_.offset);
            fade_.pending = o.fade_.pending;
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick on the error @p e and returns the command.
     *
     * @param e The error, r − y
     * @return The command, `Kp·e` plus the resonant terms, inside the limits; 0 on a law that is
     *         not `valid()`
     */
    [[nodiscard]] constexpr T step(T e) {
        if (!valid_) {
            return T{0};
        }
        return tick(e);
    }

    /** @brief Runs one tick on the reference @p r and the measurement @p y, as `step(r - y)`. */
    [[nodiscard]] constexpr T step(T r, T y) { return step(r - y); }

    /**
     * @brief Takes the place of `step(e)` while another source drives the plant, so that the
     *        resonators continue from @p u.
     *
     * The resonators run on @p e. Then the first one's output is shifted so that this tick's
     * command, `Kp·e` plus the resonant terms, is @p u clamped into the actuator limits. The
     * resonant limits clamp that memory last, and leave the command short of @p u by what they
     * took. @p u is recorded as the command applied, so the first move is from it. With `Ki = 0`
     * the law is a P and has nothing to preload.
     *
     * This is not a preload of the next command, as a PID's is: a resonator cannot hold a constant,
     * since it has zeros at `z = ±1`. The next `step` continues from the memory. For a @p u at the
     * resonance it returns that sine's next sample. For a constant @p u the first `step` falls
     * short of it by @f$\kappa\,(u - K_p e)@f$ with @f$\kappa \approx (\omega_0 T_s)^2@f$, then the
     * resonance rings down at @f$\omega_c@f$. With a `design::Handover` the first `step` is @p u
     * clamped into the actuator limits instead, and the mismatch fades by `exp(−Ts/fade_time)` a tick.
     *
     * @param u The input applied to the plant
     * @param e The error, r − y
     */
    constexpr void track(T u, T e) {
        if (valid_) {
            follow(u, e);
        }
    }

    /** @brief Takes the place of `step(r, y)` while another source drives the plant, as `track(u, r - y)`. */
    constexpr void track(T u, T r, T y) { track(u, r - y); }

    /**
     * @brief Records the input the plant received, so that the resonators do not wind up against a
     *        clamp after the law.
     *
     * Call it in the same tick as `step()`, after the stage that clamps. The clamp cut off
     * `u_sat − (u + u_ff)`, with u the command `step()` returned. Each resonator gives back what
     * the last tick added to its output, as far as that excess goes. With a tracking time,
     * `min(Ts/tracking_time, 1)` of the excess is added to the resonators' outputs instead, which
     * pulls the next command back toward the one the clamp lets through. The next move is from
     * `u_sat − u_ff`.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the law's command before the clamp (default 0)
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (valid_) {
            cmd_.applied(u_sat, u_ff);
            wind_back(u_sat - (cmd_.last() + u_ff));
        }
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the command in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ActuatorLimits<1, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<1, T>>(limits()); }

    /** @brief Returns the limits on the command's rate in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ActuatorRateLimits<1, T> actuator_rate_limits() const { return detail::limit_option<design::ActuatorRateLimits<1, T>>(limits()); }

    /** @brief Returns the limits on the resonant terms' sum in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::IntegralLimits<1, T> integral_limits() const { return detail::limit_option<design::IntegralLimits<1, T>>(limits()); }

    /**
     * @brief Changes the limits given, from the next tick on, and keeps the others.
     *
     * It takes `ActuatorLimits`, `ActuatorRateLimits`, and `IntegralLimits`: one or more, in any order.
     * `IntegralLimits` bounds the sum of the resonant terms, which is clamped into its new limits at
     * once: a guard against the resonators winding up, set beyond the amplitude that the law needs in
     * steady state. An end left out is unbounded. To move one end, change it on what the getter returns:
     * `auto lim = pr.actuator_limits(); lim.upper = 0.8f;`. Refused as a whole (false, nothing changed)
     * for an end that is NaN or ±Inf, a lower end above its upper one, or `IntegralLimits` that do not
     * hold 0. A limit that the design of a `Law<kRes, T>::Tunable` left out does not compile, and `::Dense`
     * takes it. A `Law<kRes, T>`, whose limits are constants of the type, has no
     * `set_limits`.
     *
     * @param opts The limits to change
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kLimitsHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::pr_limit_kinds>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /**
     * @brief Returns whether the law has a design it runs.
     *
     * False when default-constructed, and when built from a design it refuses: `step()` then
     * returns 0. `set_gains(g)` alone does not make it valid, since the sample period and the
     * resonators come from a design; `set_gains(res)` does.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the command of the last `step()`, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /**
     * @brief Returns whether the last command is at an end of `actuator_limits()`. A `back_calculate` does not change it, and after a `track` it says so of the input tracked.
     *
     * Absent on a law that holds an `ActuatorRateLimits`, as every `::Dense` one does: it does not keep where its last move started.
     */
    [[nodiscard]] constexpr bool saturated() const
        requires(!Command::holds_actuator_rate)
    {
        return cmd_.saturated();
    }

    /** @brief Clears the resonators, the last command, and a handover's mismatch, and keeps the gains and the limits. The next move is from 0. */
    constexpr void reset() {
        for (size_t i = 0; i < NH; ++i) {
            res_[i].reset();
        }
        cmd_.reset();
        if constexpr (kHO) {
            fade_.clear();
        }
    }

    /** @brief Returns the sum of the resonant terms in the last command, in u's units. */
    [[nodiscard]] constexpr T resonant() const {
        T sum{0};
        for (size_t i = 0; i < NH; ++i) {
            sum += res_[i].last_output();
        }
        return sum;
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the gains in force: the design's, or the last ones `set_gains` or `set_frequency` took. */
    [[nodiscard]] constexpr design::PRGains<T> gains() const {
        design::PRGains<T> g{.Kp = k_->Kp, .Ki = k_->Ki, .frequency = k_->frequency, .bandwidth = k_->bandwidth, .tracking_time = T{0}};
        if constexpr (kTracking) {
            g.tracking_time = k_->track.tracking_time;
        }
        return g;
    }

    /**
     * @brief Changes the gains, from the next tick on.
     *
     * Each resonator keeps its output and its increment, so the command does not jump. Refused
     * (false, nothing changed) for a `Kp` or a `Ki` that is not finite, a `bandwidth` or a `tracking_time`
     * that is below 0 or not finite, a `frequency` that is not finite and positive or that puts a
     * resonance at or above Nyquist, or a coefficient that overflows. A `Law<kRes, T>::Tunable`
     * also refuses a tracking time on a design without one. A `Law<kRes, T>`, whose gains are
     * constants of the type, has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::PRGains<T>& g)
        requires kHeld
    {
        return take(g, k_->Ts, k_->harmonics);
    }

    /**
     * @brief Moves the resonance to @p frequency [Hz], for a grid frequency that drifts.
     *
     * In a bank every harmonic moves with it. It is `set_gains` with `frequency` alone changed.
     * Refused (false, nothing changed) for a @p frequency that is not finite and positive, or one that puts a
     * resonance at or above Nyquist: the bank is retuned whole or not at all.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     *
     * @param frequency The new resonant frequency [Hz], a bank's fundamental, such as a PLL's `frequency()`
     * @return Whether the bank was retuned
     */
    [[nodiscard]] constexpr bool set_frequency(T frequency)
        requires kHeld
    {
        design::PRGains<T> g = gains();
        g.frequency = frequency;
        return take(g, k_->Ts, k_->harmonics);
    }

    /** @brief Returns the order h of each resonator, of gain `Ki/h` at `h·ω₀`. */
    [[nodiscard]] constexpr const damp::array<size_t, NH>& harmonics() const { return k_->harmonics; }

    /**
     * @brief Installs another design of `design::pr` at the same harmonics, in any scalar, from the
     *        next tick on: its gains, and its handover's fade where the law has one.
     *
     * The limits, each resonator's output and increment, and the last command stay, so the command
     * does not jump. A law that is not `valid()`, such as one default-constructed, starts as one
     * built from the design, with its limits and its sample period.
     *
     * @return false, nothing changed, for a failed design, one at other harmonics or another sample
     *         period, or gains `set_gains(g)` refuses
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::PRResult<U, NH, Parts>& result) {
        const auto design = damp::as<T>(result);
        if ((valid_ && !same_harmonics(design.harmonics)) || !detail::install_redesign(*this, design)) {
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
     * its `.u`, 0 when left out, and its `.y`, and not its `.x`. The resonators and the limits stay where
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
     * @brief Store @p g at the period @p Ts for the harmonics @p orders when every resonator's
     *        coefficients are in their domain, keeping each resonator's state; nothing changed
     *        otherwise. On a `constexpr` design's Law<kRes, T>, whose gains are the type's, whether they are.
     */
    [[nodiscard]] constexpr bool take(const design::PRGains<T>& g, T Ts, const damp::array<size_t, NH>& orders) {
        if constexpr (kHeld) {
            auto set = detail::pr_gain_set<GainSet::parts, GainSet::siso>(g.Kp, g.Ki, g.frequency, g.bandwidth, g.tracking_time, Ts, orders);
            if (!set) {
                return false;
            }
            if constexpr (kHO) {
                set->fade = k_.set.fade; // the fade is the design's, not the gains'
            }
            k_.set = *set;
            return true;
        } else {
            static_cast<void>(g);
            static_cast<void>(Ts);
            static_cast<void>(orders);
            return Store::ok; // checked once, when the type was formed: no trigonometry at start-up
        }
    }

    /** @brief Whether @p orders are the harmonics the bank resonates at: another list is another structure. */
    [[nodiscard]] constexpr bool same_harmonics(const damp::array<size_t, NH>& orders) const {
        bool same = true;
        for (size_t i = 0; i < NH; ++i) {
            same = same && orders[i] == k_->harmonics[i];
        }
        return same;
    }

    /**
     * @brief Whether the limits @p lim fit the law: each a box, the resonant one holding 0, and none
     *        bounding something where its structure leaves the limit out (a `constexpr` design's Law)
     */
    [[nodiscard]] static constexpr bool admits(const detail::PRLimits<T>& lim) {
        return lim.valid() && Command::admits(lim.actuator, lim.actuator_rate) && (kResonantLimit || !detail::bounds_anything(lim.resonant));
    }

    // ---- the tick -----------------------------------------------------------------------

    /** @brief One tick on the error @p e, or a compensator's input: the command. */
    [[nodiscard]] constexpr T tick(T e) {
        T u = k_->Kp * e;
        for (size_t i = 0; i < NH; ++i) {
            u += res_[i](e, k_->res[i]);
        }
        u += bound_resonant();
        if constexpr (kPoint) {
            u = cmd_.absolute(u);
        }
        if constexpr (kHO) {
            u = u + fade_.carried(u, k_->fade); // a feedforward to the resonators, not a clamp
        }
        if constexpr (kPoint) {
            const Clamped<T> out = cmd_.emit_with_side(u);
            wind_back((out.side == ClampSide::none) ? T{0} : (out.value - u)); // no excess where no limit cut it: the sum with u_op rounds
            return out.value;
        } else {
            const T out = cmd_.emit(u);
            wind_back(out - u);
            return out;
        }
    }

    /** @brief track's memory at the error @p e, or a compensator's input, and @p u the next move's base. */
    constexpr void follow(T u, T e) {
        T v = k_->Kp * e;
        for (size_t i = 0; i < NH; ++i) {
            v += res_[i](e, k_->res[i]);
        }
        if (k_->Ki != T{0}) {
            res_[0].shift_last_output(cmd_.deviation(cmd_.saturate(u)) - v);
            static_cast<void>(bound_resonant());
        }
        cmd_.hand_over(u);
        if constexpr (kHO) {
            fade_.hand_over(cmd_.saturate(u));
        }
    }

    /**
     * @brief Take a clamp's @p excess (u_sat − u_unsat) back from the resonators in turn, each from
     *        what is left: hold (tracking_time = 0, and always on a law designed without one) or a
     *        share min(T_s/T_t, 1); then the resonant limits, which win, as a PID's integral limits do
     */
    constexpr void wind_back(T excess) {
        for (size_t i = 0; i < NH; ++i) {
            if constexpr (kTracking) {
                if (k_->track.tracking_time != T{0}) {
                    const T shift = k_->track.unwind * excess;
                    res_[i].unwind(shift);
                    excess -= shift;
                    continue;
                }
            }
            excess -= res_[i].hold_against_clamp(excess);
        }
        static_cast<void>(bound_resonant());
    }

    /**
     * @brief Clamp the resonant terms' sum into its limits: the resonators give back what the
     *        tick added, in the order listed, as against the command's clamp, and the first one what
     *        is left, so the sum lands on the limit
     *
     * Each tick, back-calculation and track ends with the sum inside the limits, so what moved it
     * out since covers the excess, and the first resonator takes the rest only when set_limits
     * moves the limits past the sum, or a rounding's worth. The sum enters u with unit gain, as a
     * PID's I term does.
     *
     * @return How far the sum moved: 0 inside the limits
     */
    constexpr T bound_resonant() {
        if constexpr (!kResonantLimit) {
            return T{0}; // the design bounds nothing: no code
        } else {
            const T            sum = resonant();
            const Bounds<1, T> lim = resonant_limits();
            if (lim.contains(sum)) {
                return T{0};
            }
            const T excess = lim.saturate(sum) - sum;
            T       left = excess;
            for (size_t i = 0; i < NH; ++i) {
                left -= res_[i].hold_against_clamp(left);
            }
            res_[0].unwind(left);
            return excess;
        }
    }

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief Returns the limits as the law stores them (detail::Access). */
    [[nodiscard]] constexpr detail::PRLimits<T> limits() const {
        return {.actuator = cmd_.actuator(), .actuator_rate = cmd_.actuator_rate(), .resonant = resonant_limits()};
    }

    /** @brief Puts @p lim in force, and the resonant terms' sum into its box, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::PRLimits<T>& lim)
        requires kLimitsHeld
    {
        if (!admits(lim) || !cmd_.set(lim.actuator, lim.actuator_rate, k_->Ts)) {
            return false;
        }
        if constexpr (kResonantLimit) {
            res_lim_ = Bounds<1, T>(lim.resonant);
            static_cast<void>(bound_resonant());
        }
        return true;
    }

    /** @brief Returns the limits on one tick's move, the rate limits times Ts: unbounded where the law holds none. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const { return cmd_.actuator_move(); }

    /** @brief The resonant terms' sum's limits: the member, a `constexpr` design's Law's constants, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<1, T> resonant_limits() const {
        if constexpr (!kResonantLimit) {
            return Bounds<1, T>{};
        } else if constexpr (kLimitsHeld) {
            return res_lim_;
        } else {
            return Fixed::resonant;
        }
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar, its resonators, and what it holds. */
template<typename T, size_t NH, Holds Parts>
PRController(const design::PRResult<T, NH, Parts>&) -> PRController<T, NH, void, Parts>;

namespace detail {

/**
 * @brief A PR design deploys as PRController. The structure is the design's: the bank's size and its
 *        harmonics, and its tracking time, none at T_t = 0, where the resonators hold against a
 *        clamp alone. ::Tunable's set_gains and set_frequency (a grid-frequency estimate) retune
 *        the bank whole or not at all, refusing a T_t > 0 there; ::Dense takes one.
 */
template<typename U, size_t NH, Holds Parts>
struct law_family<design::PRResult<U, NH, Parts>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = PRController<T, NH, Gains, Parts>; ///< The runtime on a gain store
    /** @brief The design's set, with a Handover's factor per tick. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto    d = damp::as<T>(Res);
        constexpr PRParts kParts = part_if(Res.gains.tracking_time != U{0}, PRParts::tracking) | part_if(bounds_anything(Res.limits.resonant), PRParts::resonant_limit)
                                 | part_if(has(Parts, Holds::handover), PRParts::handover);
        auto              set = pr_gain_set<kParts, siso_shape_of(Res)>(d.gains.Kp, d.gains.Ki, d.gains.frequency, d.gains.bandwidth, d.gains.tracking_time, d.Ts, d.harmonics);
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
