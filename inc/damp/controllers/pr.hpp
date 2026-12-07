// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pr.hpp
 * @brief The proportional-resonant law: design::pr(spec, Ts, opts...) → design::PRResult →
 *        PRController, one resonance or a bank of them at harmonics of a fundamental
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
 * @f$\omega_0@f$ the resonant frequency (e.g. @f$2\pi\cdot 50@f$ for a 50 Hz grid) and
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
 * @see R. Teodorescu et al., "Proportional-resonant controllers and filters for
 *      grid-connected voltage-source converters," IEE Proc. Electr. Power Appl.,
 *      2006. DOI: 10.1049/ip-epa:20060008
 * @see D. N. Zmood and D. G. Holmes, "Stationary frame current regulation of PWM
 *      inverters with zero steady-state error," IEEE Trans. Power Electron.,
 *      2003. DOI: 10.1109/TPEL.2003.810852
 * @see filters/spectral.hpp (Goertzel, HarmonicAnalyzer) for detecting which harmonics to target
 */


#include "damp/backend.hpp"
#include "damp/controllers/detail/pr_resonator.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/controllers/law.hpp"                 // IWYU pragma: export
#include "damp/design/anti_windup.hpp"              // IWYU pragma: export
#include "damp/design/detail/siso_input_limits.hpp"
#include "damp/design/input_limits.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct PRSpec
 * @brief The linear law design::pr takes: the proportional gain, the resonant gain, the resonance
 *        and its bandwidth
 *
 * The caller names every number: `design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = w, .wc = 10.0}, Ts)`.
 * With design::Harmonics among the options they describe the fundamental: each harmonic h gets
 * Kᵢ/h at h·ω₀, and Kp is applied once. How the resonant terms meet a clamp is not part of the
 * linear law: it is an AntiWindup among the options, as on design::pid, and the result's PRGains
 * holds its tracking time beside these four.
 *
 * @tparam T The scalar (deduced from Kp, or from Ts in `design::pr({…}, Ts)`)
 */
template<typename T = double>
struct PRSpec {
    static_assert(damp::is_floating_point_v<T>, "PRSpec's gains are floating-point: PRSpec{.Kp = 1.0, .Ki = 200.0, .w0 = 314.0, .wc = 10.0}.");
    T                        Kp{}; ///< The proportional gain Kp, finite
    damp::type_identity_t<T> Ki{}; ///< The resonant (integral) gain Kᵢ, finite: the resonant term's gain at ω₀
    damp::type_identity_t<T> w0{}; ///< The resonant frequency ω₀ [rad/s], > 0, the fundamental's in a bank: 2π·50 for a 50 Hz grid
    damp::type_identity_t<T> wc{}; ///< The resonant term's bandwidth ωc [rad/s], ≥ 0; 0 is the ideal PR, 5–15 rad/s a typical non-ideal one
};

/**
 * @struct PRGains
 * @brief The gains, frequency and tracking time of a proportional-resonant law: what the result
 *        holds and the runtime retunes (PRController::gains, PRController::set_gains)
 *
 * design::pr fills it from its PRSpec and the tracking time of an AntiWindup among its options (0
 * without one), as design::pid fills PIDGains from Parallel or Standard and its options. With
 * design::Harmonics the gains are the fundamental's: each harmonic h gets Kᵢ/h at h·ω₀
 * (@ref harmonic), and Kp is applied once.
 */
template<typename T = double>
struct PRGains {
    T Kp{};            ///< Proportional gain (finite)
    T Ki{};            ///< Resonant (integral) gain (finite): the resonant term's gain at ω₀
    T w0{};            ///< [rad/s] Resonant frequency, the fundamental's in a bank, e.g. 2π·50 for a 50 Hz grid (> 0)
    T wc{};            ///< [rad/s] Resonant-term bandwidth (≥ 0); 0 = ideal PR, 5–15 rad/s typical non-ideal
    T tracking_time{}; ///< [s] Back-calculation tracking time T_t (≥ 0; AntiWindup::tracking_time): ΔR = min(Ts/T_t, 1)(u_sat − (u + u_ff)); 0: the resonant terms hold against a clamp

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PRGains<U> as() const {
        return PRGains<U>{static_cast<U>(Kp), static_cast<U>(Ki), static_cast<U>(w0), static_cast<U>(wc), static_cast<U>(tracking_time)};
    }

    /** @brief The resonant term at the harmonic @p h of ω₀: Kᵢ/h at h·ω₀, no proportional term (the zero law for h = 0). */
    [[nodiscard]] constexpr PRGains harmonic(size_t h) const {
        if (h == 0) {
            return PRGains{};
        }
        const T order = static_cast<T>(h);
        return PRGains{.Kp = T{0}, .Ki = Ki / order, .w0 = w0 * order, .wc = wc, .tracking_time = tracking_time};
    }

    /**
     * @brief Continuous-time transfer function C(s) = Kp + R(s), highest power of s first
     *
     * Non-ideal (ω_c > 0): num = {Kp, 2ω_c(Kp + Kᵢ), Kp·ω₀²}, den = {1, 2ω_c, ω₀²}.
     * Ideal (ω_c = 0): num = {Kp, Kᵢ, Kp·ω₀²}, den = {1, 0, ω₀²}.
     */
    [[nodiscard]] constexpr TransferFunction<3, 3, T> to_tf() const {
        if (wc > T{0}) {
            return TransferFunction<3, 3, T>{
                .num = {Kp, T{2} * wc * (Kp + Ki), Kp * w0 * w0},
                .den = {T{1}, T{2} * wc, w0 * w0},
            };
        }
        return TransferFunction<3, 3, T>{
            .num = {Kp, Ki, Kp * w0 * w0},
            .den = {T{1}, T{0}, w0 * w0},
        };
    }

    /**
     * @brief Continuous-time state-space of C(s) (2nd order SISO)
     *
     * Controllable canonical form; D = Kp carries the proportional feedthrough. The resonant C
     * row is [0, 2Kᵢω_c] (non-ideal) or [0, Kᵢ] (ideal).
     */
    [[nodiscard]] constexpr StateSpace<2, 1, 1, T> to_ss() const {
        const T c_res = (wc > T{0}) ? (T{2} * Ki * wc) : Ki;
        return StateSpace{
            .A = Matrix<2, 2, T>{{T{0}, T{1}}, {-w0 * w0, -T{2} * wc}},
            .B = Matrix<2, 1, T>{{T{0}}, {T{1}}},
            .C = Matrix<1, 2, T>{{T{0}, c_res}},
            .D = Matrix<1, 1, T>{{Kp}},
        };
    }
};

/**
 * @struct Harmonics
 * @brief The harmonics of ω₀ a PR law resonates at, one resonator per order: `Harmonics{1, 5, 7}`.
 *
 * One resonant term per order h listed, of gain Kᵢ/h at h·ω₀; the law's proportional term is
 * applied once. Left out, the law has one resonance, at ω₀. The orders are a set, listed in
 * increasing order, the fundamental 1 first when it is among them: a back-calculation takes a
 * clamp's excess from the resonators in that order. An order of 0 (DC is not a resonant target),
 * one listed twice or below the one before it (two resonators at one frequency double its gain),
 * or a resonance at or above Nyquist is refused with DesignStatus::invalid_parameter. Its length is
 * deduced from the list, `Harmonics{1, 5, 7}` (or `Harmonics{{1, 5, 7}}`, @ref orders in its braces).
 *
 * A bank targets a specific, sparse set of harmonics with independent resonators. Repetitive
 * control (design::repetitive) rejects every harmonic of a period with one delay loop instead.
 *
 * @tparam N The resonators: the orders listed (≥ 1: an empty list does not compile)
 */
template<size_t N>
struct Harmonics {
    static_assert(N >= 1, "Harmonics lists at least one order: Harmonics{{1, 5, 7}}.");
    static constexpr size_t listed = N;  ///< The orders listed: the law's resonators
    using option_kind = kind::Harmonics; ///< Its kind of design option
    size_t orders[N]{};                  ///< The harmonic orders h ≥ 1, each once and in increasing order; the fundamental is 1
};

/** @brief Harmonics{1, 5, 7}: N from the orders, as Poles{…} takes its count. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
Harmonics(I, Rest...) -> Harmonics<1 + sizeof...(Rest)>;
/** @brief Harmonics{{1, 5, 7}} and Harmonics{.orders = {1, 5, 7}}: N from the braces. */
template<size_t N>
Harmonics(size_t (&&)[N]) -> Harmonics<N>;

/**
 * @struct PRLimits
 * @brief The limits of a PR law: on its command, on the command's move and on its resonant terms
 *
 * Unbounded by default. design::pr sets the ones a law starts with from its options (InputLimits,
 * InputRateLimits, AntiWindup::limits), and the law reads and changes them at run time with
 * PRController::limits and PRController::set_limits.
 *
 * @p resonant bounds the resonant terms' sum, PRController::resonant, which enters u with unit
 * gain, so it is in u's units, as PIDLimits::integral bounds a PID's I term. A resonant term
 * oscillates about 0 and has no constant part, so the box holds 0. A bound the oscillation reaches
 * clips it, as a clamp on the command does: it is a guard against the resonators winding up (an
 * open loop, a fault), set beyond the amplitude the law needs in steady state.
 */
template<typename T = double>
struct PRLimits {
    Bounds<1, T> input{};      ///< The command u [lower, upper]
    Bounds<1, T> input_rate{}; ///< The command's rate [lower, upper], in u's units per second
    Bounds<1, T> resonant{};   ///< The resonant terms' sum, in u's units [lower ≤ 0 ≤ upper]

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PRLimits<U> as() const {
        return PRLimits<U>{.input = input.template as<U>(), .input_rate = input_rate.template as<U>(), .resonant = resonant.template as<U>()};
    }

    /** @brief Each is a box (every end finite, no lower end above its upper one), and the resonant one holds 0. */
    [[nodiscard]] constexpr bool valid() const { return input.valid() && input_rate.valid() && resonant.valid() && resonant.contains(T{0}); }
};

/**
 * @struct PRResult
 * @brief A proportional-resonant design deployed at a sample period: the gains, the harmonics it
 *        resonates at, the limits the law starts with, and T_s
 *
 * Produced by design::pr. The runtime, PRController, discretizes each resonant term by Tustin at
 * its pre-warped frequency (@ref to_discrete_ss is the same model).
 *
 * @tparam T  Scalar
 * @tparam NH Resonators (1 without design::Harmonics)
 */
template<typename T = double, size_t NH = 1>
struct [[nodiscard]] PRResult {
    static_assert(NH >= 1, "A PR law has at least one resonator.");
    static constexpr size_t resonators = NH; ///< The resonant terms

    PRGains<T>              gains{};                             ///< The gains Kp, Kᵢ, ω₀ and ωc, the fundamental's in a bank, and the tracking time T_t
    damp::array<size_t, NH> harmonics{};                         ///< The order h of each resonator, Kᵢ/h at h·ω₀ ({1} without Harmonics)
    PRLimits<T>             limits{};                            ///< The limits the law starts with: on the command, on its move and on the resonant terms' sum
    T                       Ts{};                                ///< The sample period of the fixed-rate tick [s]
    bool                    success{false};                      ///< status == DesignStatus::ok
    DesignStatus            status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PRResult<U, NH> as() const {
        return PRResult<U, NH>{gains.template as<U>(), harmonics, limits.template as<U>(), static_cast<U>(Ts), success, status};
    }

    /** @brief The continuous law of resonator @p i: its harmonic's resonant term, and Kp on the first. */
    [[nodiscard]] constexpr PRGains<T> resonator(size_t i) const {
        PRGains<T> g = gains.harmonic(harmonics[i]);
        g.Kp = (i == 0) ? gains.Kp : T{0};
        return g;
    }

    /**
     * @brief Continuous-time state-space of the law, Kp + Σ R_h(s): the resonators in parallel
     *
     * State dimension 2·NH, resonator i in states 2i and 2i + 1. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<2 * NH, 1, 1, T> to_ss() const {
        if (!success) {
            return {};
        }
        return bank<NH - 1>([this](size_t i) { return resonator(i).to_ss(); });
    }

    /** @brief Continuous-time transfer function of the law: closed form for one resonator, of @ref to_ss for a bank. */
    [[nodiscard]] constexpr TransferFunction<(2 * NH) + 1, (2 * NH) + 1, T> to_tf() const {
        if constexpr (NH == 1) {
            return success ? resonator(0).to_tf() : TransferFunction<3, 3, T>{};
        } else {
            return ::damp::to_transfer_function(to_ss());
        }
    }

    /**
     * @brief Discrete-time state-space of the PRController runtime (Tustin, each ω pre-warped)
     *
     * Discretizes the way @ref PRController does: each resonator is rebuilt at its pre-warped
     * frequency @f$\omega' = (2/T_s)\tan(\omega T_s/2)@f$ and mapped with
     * @f$s = (2/T_s)(z-1)/(z+1)@f$, so each digital resonance sits exactly on its ω and the
     * model's response equals the runtime's tick for tick. For another discretization use
     * `discretize(to_ss(), Ts, method)`. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<2 * NH, 1, 1, T> to_discrete_ss() const {
        if (!success) {
            return {};
        }
        return bank<NH - 1>([this](size_t i) {
            PRGains<T> warped = resonator(i);
            warped.w0 = detail::pr_prewarped_w0(warped.w0, Ts);
            return *discretize(warped.to_ss(), Ts, DiscretizationMethod::Tustin);
        });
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
using pr_options = option_set<kind::InputLimits, kind::InputRateLimits, kind::AntiWindup, kind::Harmonics>;

/** @brief The resonators a PR design's options give: as many as a Harmonics lists, else 1. */
template<typename... Opts>
inline constexpr size_t pr_resonators = (option_count<kind::Harmonics, Opts...> > 0) ? listed_by<kind::Harmonics, Opts...> : size_t{1};

/** @brief The harmonic orders among @p opts: a Harmonics' list, else the fundamental alone. */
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
 * @brief A proportional-resonant law from its gains and resonance, deployed at Ts.
 *
 * The proportional-resonant law: a proportional term, and a resonant term with infinite gain at
 * ω₀, for zero steady-state error on a sinusoidal reference or disturbance at that frequency. It is
 * the AC counterpart of a PI on a DC one. With a Harmonics among the options the law is a bank,
 * one resonant term per harmonic of ω₀. The design deploys as `Law<kRes, T>`, or as a
 * PRController built from the result.
 *
 * The spec names every number. The scalar follows Ts, so a braced spec needs no template argument:
 * `design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = w, .wc = 10.0}, kTs)`. The ideal PR,
 * @f$\omega_c = 0@f$, has infinite gain exactly at ω₀ and is fragile to a drift in the grid's
 * frequency, so a non-ideal PR with a few rad/s of @f$\omega_c@f$ is preferred in practice.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * // 50 Hz grid current regulator at 10 kHz, clamped to the bus, unwinding over 2 ms
 * constexpr auto kCurrent = design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 10.0}, kTs,
 *                                      design::InputLimits{.lower = {-400.0}, .upper = {400.0}},
 *                                      design::AntiWindup{.tracking_time = 2e-3});
 * // The fundamental and the 5th and 7th line harmonics, Kᵢ/h at h·ω₀
 * constexpr auto kBank = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 5.0}, kTs,
 *                                   design::Harmonics{{1, 5, 7}});
 * @endcode
 *
 * @param spec The linear law: Kp and Kᵢ finite, ω₀ > 0 and ωc ≥ 0, both in rad/s.
 * @param Ts The law's sample period [s], finite and positive.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref PRResult with the gains, the harmonics it resonates at, the limits
 *         the law starts with and Ts. Its gains are the spec's, with the AntiWindup's tracking time
 *         (0 without one).
 *
 * @par Options
 * - `InputLimits`: the command step returns is clamped into them, and the resonators hold against
 *   that clamp.
 * - `InputRateLimits`: a clamp on the command's move. Each tick the command is clamped into
 *   u_prev + [lower, upper]·Ts and the InputLimits, u_prev being the law's last command,
 *   back_calculate's u_sat − u_ff or track's u. The resonators hold against that clamp as against
 *   the InputLimits'.
 * - `AntiWindup`: the memory is the resonant terms. Its tracking time is the law's
 *   PRGains::tracking_time, which set_gains retunes, and its .limits clamp the resonant terms' sum
 *   (PRLimits::resonant). Those limits must hold 0, as a resonant term has no constant part. A
 *   bound the oscillation reaches clips it, so set it beyond the amplitude the law needs in steady
 *   state: it is a guard against the resonators winding up (an open loop, a fault).
 * - `Harmonics`: the result has one resonator per order listed (PRResult::harmonics), and the
 *   spec's gains are the fundamental's.
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive.
 * - `invalid_parameter`: a gain out of its domain, a tracking time below 0 or not finite, a
 *   Harmonics order of 0, orders listed twice or out of increasing order, a resonance at or above
 *   Nyquist π/Ts, a resonator coefficient that overflows at Ts, a limit that is not a box, or
 *   resonant limits that do not hold 0. A refused design has zero gains.
 *
 * @par Algorithm
 * Each resonant term is
 * @f[
 *   R(s) = \frac{2 K_i \omega_c\, s}{s^2 + 2 \omega_c s + \omega_0^2} \quad (\omega_c > 0),\qquad
 *   R(s) = \frac{K_i s}{s^2 + \omega_0^2} \quad (\omega_c = 0),
 * @f]
 * and a bank is @f$C(s) = K_p + \sum_h R_h(s)@f$, harmonic h of gain @f$K_i/h@f$ at @f$h\omega_0@f$.
 * The runtime discretizes each resonant term by Tustin at its pre-warped frequency
 * @f$\omega' = (2/T_s)\tan(\omega T_s/2)@f$, so each digital resonance sits exactly on its ω.
 *
 * @note Compare with MATLAB®'s tf form of the non-ideal law, `s = tf('s');` and
 *       `C = Kp + 2 * Ki * wc * s / (s^2 + 2 * wc * s + w0^2);`.
 * @see R. Teodorescu et al., "Proportional-resonant controllers and filters for
 *      grid-connected voltage-source converters," IEE Proc. Electr. Power Appl.,
 *      2006. DOI: 10.1049/ip-epa:20060008
 * @see D. N. Zmood and D. G. Holmes, "Stationary frame current regulation of PWM
 *      inverters with zero steady-state error," IEEE Trans. Power Electron.,
 *      2003. DOI: 10.1109/TPEL.2003.810852
 */
template<typename T = double, typename... Opts>
[[nodiscard]] constexpr PRResult<T, detail::pr_resonators<Opts...>> pr(const PRSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::check_siso_options<detail::pr_options, Opts...>();
    using Result = PRResult<T, detail::pr_resonators<Opts...>>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const AntiWindup<T> windup = detail::anti_windup_of<T>(opts...); // T_t = 0 and unbounded without one

    Result out{
        .gains = {.Kp = spec.Kp, .Ki = spec.Ki, .w0 = spec.w0, .wc = spec.wc, .tracking_time = windup.tracking_time},
        .harmonics = detail::pr_harmonics_of<Result::resonators>(opts...),
        .limits = {.input = detail::siso_input_limits_of<T>(opts...), .input_rate = detail::siso_input_rate_limits_of<T>(opts...), .resonant = windup.limits},
        .Ts = Ts,
    };
    const PRGains<T>& g = out.gains;
    if (!out.limits.valid() || !detail::pr_bank_coefficients(g.Kp, g.Ki, g.w0, g.wc, g.tracking_time, Ts, out.harmonics)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    detail::set_status(out, DesignStatus::ok);
    return out;
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Proportional-resonant runtime: Kp·e plus NH resonant terms, its gains, frequency and
 *        limits settable at run time
 *
 * A proportional path plus a Tustin-discretized resonant section per resonance (detail::PRResonator),
 * each at its pre-warped frequency so the bilinear map lands the digital peak exactly on it,
 * preserving zero steady-state error there (the unwarped map places the peak at the
 * bilinear-warped frequency, worst for high harmonics / low fs). NH = 1 is the PR law at ω₀; a bank
 * (design::Harmonics) runs one resonator per harmonic h, of gain Kᵢ/h at h·ω₀.
 *
 * Non-ideal (@f$\omega_c > 0@f$): @f$R(s) = 2 K_i \omega_c s/(s^2 + 2\omega_c s + \omega_0^2)@f$.
 * Ideal (@f$\omega_c = 0@f$): @f$R(s) = K_i s/(s^2 + \omega_0^2)@f$.
 * Both use @f$s = (2/T_s)(z-1)/(z+1)@f$.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(e), step(r, y) | one tick at the design's T_s on the error e = r − y |
 * | track(u, e), track(u, r, y) | in place of each step while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | a clamp after the law: the input the plant received |
 * | gains(), set_gains(g), set_frequency(w0) | the gains in force (design::PRGains); change them, or ω₀ alone, at run time |
 * | limits(), set_limits(lim) | the command's, its move's and the resonant terms' limits (design::PRLimits); change them at run time |
 * | resonant(), harmonics(), sample_time() | the resonant terms' sum in the last command; the orders; T_s |
 * | last_command(), valid(), reset() | the last command; whether the design ran; clear the resonators |
 *
 * A failed design, a T_s that is not positive, a gain out of its domain, a limit that is not a box
 * or resonant limits that do not hold 0 are refused at construction: ill-formed under constant
 * evaluation (`constinit` deploy); at run time it leaves the controller invalid (valid() false,
 * output 0).
 *
 * The command's move from the last one is clamped into limits().input_rate·T_s, then the command
 * into limits().input. Against those clamps, and one reported with back_calculate, the resonators give
 * back what the tick added to their outputs, in the order listed, until the command meets the clamp
 * (conditional integration, tracking_time = 0), or unwind by back-calculation with the tracking time
 * T_t, a share min(T_s/T_t, 1) of the excess: never more in all than the clamp cut off. The move is
 * from the law's share of the input applied last tick: its last command, u_sat − u_ff after a
 * back_calculate, or the u a track handed over from (0 after construction and reset).
 *
 * The resonant terms' sum is clamped into limits().resonant (AntiWindup::limits; unbounded by
 * default) before the command is formed, as a PID's I term is into its integral limits: the
 * resonators give back what the tick added, in the order listed, and the first one what is left,
 * so the sum lands on the limit. It stays there after a back-calculation, a track and a
 * set_limits, which clamps it at once.
 *
 * Gains, ω₀ and limits are tunable at run time and take effect at the next tick; each setter
 * refuses a value out of its domain and changes nothing. A retune keeps each resonator's output
 * and its increment, so the command does not jump:
 * @code
 * if (!pr.set_frequency(w_grid)) { } // a PLL's estimate: refused at or above Nyquist, nothing changed
 * auto lim = pr.limits();
 * lim.input = {.lower = -v_bus, .upper = v_bus};
 * if (!pr.set_limits(lim)) { }
 * @endcode
 *
 * @code
 * constexpr double kTs = 1e-4;
 * static constinit PRController<float> pr{design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 10.0}, kTs)};
 * float u = pr.step(i_ref, i_meas); // (r, y) form
 * @endcode
 *
 * @tparam T     Scalar type (default: float)
 * @tparam NH    Resonators (1: the PR law at ω₀)
 * @tparam Gains Where the gains live: void, the default, for members (detail::PRGainSet, settable), or the
 *               constants of a `constexpr` design's Law<kRes, T> (detail::ConstantPRGains)
 */
template<typename T = float, size_t NH = 1, typename Gains = void>
class PRController {
    static_assert(NH >= 1, "A PR law has at least one resonator.");
    using GainSet = damp::conditional_t<damp::is_same_v<Gains, void>, detail::PRGainSet<T, NH>, Gains>;                   ///< The gains' storage
    static constexpr bool kHeld = !GainSet::constant;                                                                     ///< The gains are members: set_gains changes them
    static constexpr bool kTracking = GainSet::tracking;                                                                  ///< A tracking time is held: the runtime's, or a design's with T_t > 0
    static constexpr bool kResonantLimit = GainSet::resonant_limit;                                                       ///< A limit on the resonant terms' sum is held
    using Fixed = detail::fixed_limits_t<GainSet>;                                                                        ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;                                                     ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>;                                                         ///< The command's limits held, and its record
    using ResonantLimit = detail::maybe<kResonantLimit && kLimitsHeld, Bounds<1, T>, detail::OffSlot::pr_resonant_limit>; ///< The resonant terms' limit, where held as a member

    template<typename, size_t, typename>
    friend class PRController;

public:
    constexpr PRController() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr PRController(const design::PRResult<U, NH>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : PRController(result.template as<T>()) {}

    /** @brief From a design result. Non-explicit for assign-from-design: `PRController<float> pr = design::pr(spec, Ts).as<float>();` */
    constexpr PRController(const design::PRResult<T, NH>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : cmd_(result.limits.input, result.limits.input_rate, result.Ts),
          res_lim_(detail::held_or_off<ResonantLimit>(result.limits.resonant)) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!damp::finite_positive(result.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = result.success && damp::finite_positive(result.Ts) && admits(result.limits) && take(result.gains, result.Ts, result.harmonics);
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a gain out of its domain, a limit that is not a box, or resonant limits without 0
        }
    }

    /** @brief The same law, with its live state, in another scalar (or off a Law<kRes, T>'s gains, onto members). */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit PRController(const PRController<U, NH, G>& o)
        : cmd_(o.cmd_, static_cast<T>(o.sample_time())),
          res_lim_(detail::held_or_off<ResonantLimit>(o.limits().resonant.template as<T>())) {
        for (size_t i = 0; i < NH; ++i) {
            res_[i] = detail::PRResonator<T>(o.res_[i]);
        }
        valid_ = o.valid_ && admits(o.limits().template as<T>()) && take(o.gains().template as<T>(), static_cast<T>(o.sample_time()), o.harmonics());
    }

    /** @brief False when default-constructed (no design: its T_s and resonators are a design's, so set_gains alone does not make it run) and when built from a design it refuses: step() returns 0. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief One tick on the error @p e = r − y: Kp·e plus the resonant terms, their sum clamped into
     *        limits().resonant, the command's move into limits().input_rate·T_s, then the command into
     *        limits().input (0 if invalid)
     */
    [[nodiscard]] constexpr T step(T e) {
        if (!valid_) {
            return T{0};
        }
        T u = k_.Kp * e;
        for (size_t i = 0; i < NH; ++i) {
            u += res_[i](e, k_.res[i]);
        }
        u += bound_resonant();
        const T out = cmd_.emit(u);
        wind_back(out - u);
        return out;
    }

    /** @brief One tick on the reference @p r and the measurement @p y: step(r − y). */
    [[nodiscard]] constexpr T step(T r, T y) { return step(r - y); }

    /**
     * @brief In place of step(@p e) while another source drives the plant: the memory that holds @p u, the input applied
     *
     * The resonators run on e, so their input memory is current, then the first one's output is
     * shifted so that this tick's command, Kp·e plus the resonant terms, is u clamped into the input
     * limits: the resonant memory is the applied input's history less the proportional term. The
     * resonant limits then clamp that memory, which leaves the command short of u by what they took,
     * as a PID's integral limits do. @p u is recorded as the command applied, so a back_calculate of
     * it finds no excess, and the first step's move is from it.
     *
     * A resonator holds no constant (it has zeros at z = ±1), so this is not a preload of the next
     * command: the step after a track continues from that memory. For a u at the resonance, the
     * resonator's own oscillation, it is the input's next sample; for a constant u it is u short
     * by κ·(u − Kp·e) on the first step, κ = 4β²/(1 + 2α + β²) ≈ (ω₀T_s)², then the resonance rings
     * down at ω_c. With Kᵢ = 0 the law is a P and there is nothing to preload.
     */
    constexpr void track(T u, T e) {
        if (!valid_) {
            return;
        }
        T v = k_.Kp * e;
        for (size_t i = 0; i < NH; ++i) {
            v += res_[i](e, k_.res[i]);
        }
        if (k_.Ki != T{0}) {
            res_[0].shift_last_output(cmd_.saturate(u) - v);
            static_cast<void>(bound_resonant());
        }
        cmd_.hand_over(u);
    }

    /** @brief In place of step(@p r, @p y): track(@p u, @p r − @p y). */
    constexpr void track(T u, T r, T y) { track(u, r - y); }

    /**
     * @brief Anti-windup after a downstream clamp: the resonant terms hold against the excess
     *        u_sat − (u + u_ff), or with a tracking time unwind by min(T_s/T_t, 1) of it
     *
     * Call after the stage that clamps the summed command, in the same tick as step(): @p u_sat is
     * what the plant received, @p u_ff whatever was added to this law's command before the clamp, u
     * the command step() returned (@ref last_command). With tracking_time = 0 each resonator gives
     * back what the last tick added to its output, as far as the clamp cut the command off, and no
     * further, as against limits().input. With tracking_time > 0, a damped unwind: the excess times
     * min(T_s/T_t, 1) is added to the most recent resonant output, so the next tick's resonant
     * contribution is pulled back toward the realizable command. No Kᵢ factor: the resonant output
     * is already in command units, so T_t is a time [s], as the PID laws' tracking_time is. It takes
     * at most the whole excess per tick: past that it would overshoot, and past twice it diverges.
     * The move limit's next box is about u_sat − u_ff, the law's share of what went out.
     *
     * @param u_sat Command actually applied after downstream clamping.
     * @param u_ff  Feedforward added to this law's command before the clamp (default 0).
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (valid_) {
            wind_back(u_sat - (cmd_.last() + u_ff));
        }
        cmd_.applied(u_sat, u_ff);
    }

    /** @brief The command the last step() returned, or the input the last track() recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief Clear the resonators' memory and the last command, the next move's base 0; keeps the gains and the limits. */
    constexpr void reset() {
        for (size_t i = 0; i < NH; ++i) {
            res_[i].reset();
        }
        cmd_.reset();
    }

    /** @brief The gains in force: the design's, or the last set_gains or set_frequency. */
    [[nodiscard]] constexpr design::PRGains<T> gains() const {
        design::PRGains<T> g{.Kp = k_.Kp, .Ki = k_.Ki, .w0 = k_.w0, .wc = k_.wc, .tracking_time = T{0}};
        if constexpr (kTracking) {
            g.tracking_time = k_.track.tracking_time;
        }
        return g;
    }

    /**
     * @brief Change the gains at run time; the next tick uses them
     *
     * Recomputes every resonator's coefficients at sample_time() and keeps its output and
     * increment, so the command does not jump. Refused (false, nothing changed) for a Kp or Kᵢ that
     * is not finite, an ω_c or a tracking time below 0 or not finite, a tracking time other than 0
     * on a `constexpr` design's Law designed without one, an ω₀ that is not finite and positive or
     * that puts a resonance at or above Nyquist, or a coefficient that overflows. A `constexpr`
     * design's Law<kRes, T>, whose gains are the type's, has none.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::PRGains<T>& g)
        requires kHeld
    {
        return take(g, k_.Ts, k_.orders);
    }

    /**
     * @brief Move the resonance (in a bank, the fundamental and every harmonic with it) to @p w0
     *        [rad/s]: grid-frequency adaptation
     *
     * set_gains with ω₀ alone changed. Refused (false, nothing changed) for an @p w0 that is not
     * finite and positive, or one that would put a resonance at or above Nyquist: the bank is
     * retuned whole or not at all.
     */
    [[nodiscard]] constexpr bool set_frequency(T w0)
        requires kHeld
    {
        design::PRGains<T> g = gains();
        g.w0 = w0;
        return take(g, k_.Ts, k_.orders);
    }

    /** @brief The limits in force: the design's, or the last set_limits. */
    [[nodiscard]] constexpr design::PRLimits<T> limits() const {
        return {.input = cmd_.input(), .input_rate = cmd_.input_rate(), .resonant = resonant_limits()};
    }

    /**
     * @brief Change the limits at run time; the next tick clamps into them
     *
     * The resonant terms' sum is clamped into the new resonant limits at once. Refused (false,
     * nothing changed) when an end is NaN or ±Inf, a lower end is above its upper one, the
     * resonant limits do not hold 0, or, on a `constexpr` design's ::Tunable, a limit its design left
     * out bounds something (`::Dense` takes any). Absent on a `constexpr` design's Law, whose
     * limits are constants of the type, as its gains are.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::PRLimits<T>& lim)
        requires kLimitsHeld
    {
        if (!admits(lim) || !cmd_.set(lim.input, lim.input_rate, k_.Ts)) {
            return false;
        }
        if constexpr (kResonantLimit) {
            res_lim_ = Bounds<1, T>(lim.resonant);
            static_cast<void>(bound_resonant());
        }
        return true;
    }

    /** @brief Whether the law holds a limit on its command: the runtime does; a `constexpr` design's Law only where its design gives an InputLimits. */
    static constexpr bool holds_input_limit = Command::holds_input;

    /** @brief Whether the law holds a limit on its command's move: the runtime does; a `constexpr` design's Law only where its design gives an InputRateLimits. */
    static constexpr bool holds_move_limit = Command::holds_input_rate;

    /** @brief The limits on one tick's move at sample_time(): limits().input_rate·T_s, formed when the limit was set (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> input_move() const { return cmd_.input_move(); }


    /** @brief The resonant terms' sum in the last command (u's units): the resonators' most recent outputs. */
    [[nodiscard]] constexpr T resonant() const {
        T sum{0};
        for (size_t i = 0; i < NH; ++i) {
            sum += res_[i].last_output();
        }
        return sum;
    }

    /** @brief The harmonic order of each resonator, Kᵢ/h at h·ω₀. */
    [[nodiscard]] constexpr const damp::array<size_t, NH>& harmonics() const { return k_.orders; }

    /** @brief [s] The tick's sample period T_s. */
    [[nodiscard]] constexpr T sample_time() const { return k_.Ts; }

private:
    /**
     * @brief Store @p g at the period @p Ts for the harmonics @p orders when every resonator's
     *        coefficients are in their domain, keeping each resonator's state; nothing changed
     *        otherwise. On a `constexpr` design's Law<kRes, T>, whose gains are the type's, whether they are.
     */
    [[nodiscard]] constexpr bool take(const design::PRGains<T>& g, T Ts, const damp::array<size_t, NH>& orders) {
        if constexpr (kHeld) {
            const auto set = detail::pr_gain_set<kTracking, kResonantLimit, GainSet::siso>(g.Kp, g.Ki, g.w0, g.wc, g.tracking_time, Ts, orders);
            if (!set) {
                return false;
            }
            k_ = *set;
            return true;
        } else {
            static_cast<void>(g);
            static_cast<void>(Ts);
            static_cast<void>(orders);
            return GainSet::ok; // checked once, when the type was formed: no trigonometry at start-up
        }
    }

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

    /**
     * @brief Whether the limits @p lim fit the law: each a box, the resonant one holding 0, and none
     *        bounding something where its structure leaves the limit out (a `constexpr` design's Law)
     */
    [[nodiscard]] static constexpr bool admits(const design::PRLimits<T>& lim) {
        return lim.valid() && Command::admits(lim.input, lim.input_rate) && (kResonantLimit || !detail::bounds_anything(lim.resonant));
    }

    /**
     * @brief Take a clamp's @p excess (u_sat − u_asked) back from the resonators in turn, each from
     *        what is left: hold (tracking_time = 0, and always on a law designed without one) or a
     *        share min(T_s/T_t, 1); then the resonant limits, which win, as a PID's integral limits do
     */
    constexpr void wind_back(T excess) {
        for (size_t i = 0; i < NH; ++i) {
            if constexpr (kTracking) {
                if (k_.track.tracking_time != T{0}) {
                    const T shift = k_.track.unwind * excess;
                    res_[i].shift_last_output(shift);
                    excess -= shift;
                    continue;
                }
            }
            excess -= res_[i].hold_against_clamp(excess);
        }
        static_cast<void>(bound_resonant());
    }

    /**
     * @brief Clamp the resonant terms' sum into limits().resonant: the resonators give back what the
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
            res_[0].shift_last_output(left);
            return excess;
        }
    }

    damp::array<detail::PRResonator<T>, NH>                       res_{};        ///< One resonant section's memory per harmonic
    [[no_unique_address]] GainSet                                 k_{};          ///< The gains, harmonics, T_s and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    Command                                                       cmd_{};        ///< The command's limits and its move's (those held), the last command step() returned or track() recorded, and the next move's base
    [[no_unique_address]] ResonantLimit                           res_lim_{};    ///< The resonant terms' sum's limits, in u's units (AntiWindup::limits; unbounded by default): none where the design leaves them out
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false}; ///< False when built from a design it refuses (step() returns 0); always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar and resonators. */
template<typename T, size_t NH>
PRController(const design::PRResult<T, NH>&) -> PRController<T, NH>;

namespace detail {

/** @brief Whether @p R is a PR design result. */
template<typename R>
inline constexpr bool is_pr_result = false;

/** @brief design::pr's result. */
template<typename U, size_t NH>
inline constexpr bool is_pr_result<design::PRResult<U, NH>> = true;

/** @brief A PR design (design::pr). */
template<const auto& Res>
concept pr_design = is_pr_result<design_t<Res>>;

} // namespace detail

/**
 * @brief Law<kRes, T> of a PR design made at start-up: refused where it is constructed, with a message
 *        that names `Law<kRes, T>::Dense`, the runtime it runs as
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires detail::pr_design<Res>
struct Law<Res, T> : detail::StartUpLaw<Res, PRController<T, detail::design_t<Res>::resonators>> {};

/**
 * @brief Law<kRes, T> of a `constexpr` PR design: the PRController of its resonators, its gains
 *        and limits constants of the type
 *
 * The structure is the design's, the bank's size and its harmonics, and its tracking time: a design
 * with T_t = 0 holds none, and its resonators hold against a clamp alone. Kp, Kᵢ, the tracking
 * time's share min(T_s/T_t, 1), T_s, the harmonics, every resonator's b̄₀, c₂ and κ and the limits
 * are constants of the type (detail::ConstantPRGains, detail::ConstantSisoLimits), in flash and
 * folded into the tick: no set_gains, set_frequency or set_limits. A failed design, or one whose
 * gains its runtime refuses at T_s, does not compile wherever the Law is declared. Nothing is
 * assigned to it. Beside it:
 * - `Law<kRes, T>::Tunable`: the same bank with its gains and limits members: set_gains or
 *   set_frequency (a grid-frequency estimate) retune the bank at run time, whole or not at all,
 *   refusing a T_t > 0 on a design with T_t = 0, and set_limits moves the limits it gives.
 * - `Law<kRes, T>::Dense`: PRController of the design's resonators, every gain held: a tracking
 *   time added at run time, a member a redesign assigns, `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires(detail::pr_design<Res> && detail::constant_design<Res>)
struct Law<Res, T> : detail::ConstantLaw<Res, PRController<T, detail::design_t<Res>::resonators, detail::ConstantPRGains<Res, T>>> {
    static constexpr size_t NH = detail::design_t<Res>::resonators;                                                                                                                                                                                                                          ///< The resonators
    using Tunable = detail::TunableLaw<Res, PRController<T, detail::design_t<Res>::resonators, detail::PRGainSet<T, detail::design_t<Res>::resonators, detail::ConstantPRGains<Res, T>::tracking, detail::ConstantPRGains<Res, T>::resonant_limit, detail::ConstantPRGains<Res, T>::siso>>>; ///< The same structure, its values members: set_gains and set_limits within it
    using Dense = PRController<T, NH>;                                                                                                                                                                                                                                                       ///< The runtime with every gain held: the type of a member a redesign assigns

    static_assert(detail::constant_design_runs<Res.success, Res.status, (Res.Ts > 0)>());
    static_assert(detail::ConstantPRGains<Res, T>::ok, "Law<kRes, T>: a gain of the PR design is outside its domain, or a resonance is at or above Nyquist or a coefficient overflows at its Ts");
    static_assert(Res.limits.valid(), "Law<kRes, T>: a limit of the PR design is not a box (an end NaN or Inf, or a lower end above its upper one), or its resonant limits do not hold 0");

    using detail::ConstantLaw<Res, PRController<T, detail::design_t<Res>::resonators, detail::ConstantPRGains<Res, T>>>::operator=;
};

} // namespace damp
