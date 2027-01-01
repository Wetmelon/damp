// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file multi_sine.hpp
 * @brief Generates a sum of sines (design::multi_sine, design::schroeder_multi_sine, and their generator MultiSine).
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace design {

/**
 * @struct Tone
 * @brief Sets the amplitude, frequency, and phase of one sine in a multi-sine.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct Tone {
    T amplitude{T{0}}; ///< Peak of the sine [units of u], finite and ≥ 0 (default 0)
    T frequency{T{0}}; ///< Frequency [Hz], finite and ≥ 0 (default 0)
    T phase{T{0}};     ///< Phase at time 0 [deg], finite (default 0)

    /** @brief Returns the same tone in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr Tone<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct MultiSineSpec
 * @brief Sets the tones of a multi-sine: the amplitude, frequency, and phase of each.
 *
 * Each entry of `tones` is a `design::Tone{.amplitude, .frequency, .phase}`: an amplitude ≥ 0 in the
 * command's units, a frequency ≥ 0 in Hz, and a phase at time 0 in degrees. At least one amplitude must
 * be above 0. `design::with_schroeder_phases` sets the phases for a low peak.
 *
 * The number of tones comes from the braces:
 * `MultiSineSpec{.tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 0.5, .frequency = 20.0}}}`
 * is a `MultiSineSpec<2, double>`. Tones spelled `design::Tone{…}` give their scalar too.
 *
 * @tparam NTones Number of tones (≥ 1)
 * @tparam T      Scalar type
 */
template<size_t NTones, typename T = double>
struct MultiSineSpec {
    static_assert(NTones >= 1, "MultiSineSpec lists at least one tone: MultiSineSpec{.tones = {{.amplitude = 1.0, .frequency = 10.0}}}.");

    Tone<T> tones[NTones]{}; ///< The tones, NTones of them

    /** @brief Returns true when every tone is in its range and at least one has an amplitude above 0. */
    [[nodiscard]] constexpr bool valid() const {
        bool has_energy = false;
        for (size_t i = 0; i < NTones; ++i) {
            const auto& tone = tones[i];
            if (!damp::finite_non_negative(tone.amplitude)) {
                return false;
            }
            if (!damp::finite_non_negative(tone.frequency)) {
                return false;
            }
            if (!damp::isfinite(tone.phase)) {
                return false;
            }
            if (tone.amplitude > T{0}) {
                has_energy = true;
            }
        }
        return has_energy;
    }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MultiSineSpec<NTones, U> as() const {
        MultiSineSpec<NTones, U> out{};
        for (size_t i = 0; i < NTones; ++i) {
            out.tones[i] = damp::as<U>(tones[i]);
        }
        return out;
    }
};

/**
 * @struct MultiSineResult
 * @brief Holds the design of a multi-sine: its spec, its period, and whether and why it failed.
 *
 * @tparam NTones Number of tones
 * @tparam T      Scalar type
 */
template<size_t NTones, typename T = double>
struct [[nodiscard]] MultiSineResult {
    MultiSineSpec<NTones, T> spec{};                                  ///< The spec it runs
    bool                     success{false};                          ///< True when status == DesignStatus::ok
    T                        Ts{0};                                   ///< Sample period of step() [s]; 0 is for step(t) alone
    DesignStatus             status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr MultiSineResult<NTones, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a multi-sine from its table of tones, at the sample period Ts.
 *
 * Designs a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose. Use it to
 * excite a plant at several frequencies at once: the parallel bank of a `FrequencyResponseEstimator`
 * then measures the response at all of them in one block. Deploy the result as
 * `MultiSine excitation{res.as<float>()}`, and call `step()` once per tick. The signal does not end.
 *
 * The signal is about 0: add it to the command that holds the plant at its operating point,
 * `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.
 *
 * Give the same spec and `Ts` to `design::frequency_response_estimator`, and it measures the response
 * at every tone over whole periods of the signal. Put the tones on the harmonics of one frequency, each
 * period a whole number of samples, so that the signal's period is short: the harmonics of 10 Hz at
 * 1 kHz repeat every 100 samples.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::MultiSineSpec kTones{
 *     .tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 0.5, .frequency = 20.0}}};
 *
 * constexpr auto kSines = design::multi_sine(kTones, kTs);
 * static constinit MultiSine excitation{kSines.as<float>()}; // MultiSine<2, float>
 * // each tick: u = u_op + excitation.step();
 * @endcode
 *
 * @tparam NTones Number of tones
 * @tparam T      Scalar type
 * @param spec The tones.
 * @param Ts     Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`.
 * @return Design result (@ref MultiSineResult) holding the spec, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is negative or not finite.
 * - `invalid_parameter`: a tone's amplitude or frequency is negative or not finite, a phase is not
 *   finite, no tone has an amplitude above 0, or, when `Ts` is above 0, a frequency is not below the
 *   Nyquist frequency 1/(2·Ts).
 *
 * @par Algorithm
 * The signal is
 * @f[
 *   u(t) = \sum_i A_i \sin(2\pi f_i t + \varphi_i).
 * @f]
 *
 * @note Compare with MATLAB®'s idinput with the type 'sine', a sum of sines on a grid of frequencies.
 */
template<size_t NTones, typename T = double>
constexpr MultiSineResult<NTones, T>
multi_sine(const MultiSineSpec<NTones, T>& spec, T Ts = T{0}) {
    bool below_nyquist = true;
    for (size_t i = 0; i < NTones; ++i) {
        below_nyquist = below_nyquist && (T{2} * spec.tones[i].frequency * Ts < T{1});
    }
    MultiSineResult<NTones, T> result{.spec = spec, .Ts = Ts};
    return detail::set_status(result, detail::checked_status(damp::finite_non_negative(Ts), spec.valid() && below_nyquist));
}

/**
 * @brief Returns a multi-sine's spec with the phase of each tone set by Schroeder's rule.
 *
 * Sets the phases of a multi-sine's tones by Schroeder's rule, which keeps the peak of the sum low. It
 * keeps the amplitudes and the frequencies and replaces every phase. The rule is made for tones of
 * equal amplitude at the harmonics of one frequency, in order. With other tables it is a heuristic.
 * `design::schroeder_multi_sine` applies it and designs the signal in one call.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::MultiSineSpec kTones{
 *     .tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 1.0, .frequency = 20.0}}};
 *
 * constexpr auto kSines = design::multi_sine(design::with_schroeder_phases(kTones), kTs);
 * @endcode
 *
 * @tparam NTones Number of tones
 * @tparam T      Scalar type
 * @param spec The tones, their phases ignored.
 * @return The spec (@ref MultiSineSpec) with the new phases.
 *
 * @par Algorithm
 * In the order of the table, the tone @f$n = 1, \dots, N@f$ gets the phase
 * @f[
 *   \varphi_n = -180^\circ\,\frac{n\,(n - 1)}{N},
 * @f]
 * so the first tone's is 0.
 *
 * @see "Synthesis of low-peak-factor signals and binary sequences with low autocorrelation"
 *      (Schroeder, 1970), IEEE Trans. Inf. Theory
 */
template<size_t NTones, typename T = double>
[[nodiscard]] constexpr MultiSineSpec<NTones, T>
with_schroeder_phases(MultiSineSpec<NTones, T> spec) {
    const T inv_n = T{1} / static_cast<T>(NTones);
    for (size_t k = 0; k < NTones; ++k) {
        const T kk = static_cast<T>(k);
        // n = k+1: φ = −180° n (n−1) / N = −180° (k+1) k / N
        spec.tones[k].phase = -T{180} * (kk + T{1}) * kk * inv_n;
    }
    return spec;
}

/**
 * @brief Designs a multi-sine from its table of tones with Schroeder's phases, at the sample period Ts.
 *
 * Designs a multi-sine whose phases follow Schroeder's rule, which keeps the peak of the sum low. It is
 * `multi_sine(with_schroeder_phases(spec), Ts)`: the phases you give are replaced. Deploy the result
 * as `MultiSine excitation{res.as<float>()}`, and call `step()` once per tick. The signal does not end.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::MultiSineSpec kTones{
 *     .tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 1.0, .frequency = 20.0}}};
 *
 * constexpr auto kSines = design::schroeder_multi_sine(kTones, kTs);
 * static constinit MultiSine excitation{kSines.as<float>()}; // MultiSine<2, float>
 * // each tick: u = u_op + excitation.step();
 * @endcode
 *
 * @tparam NTones Number of tones
 * @tparam T      Scalar type
 * @param spec The tones, their phases ignored.
 * @param Ts     Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`.
 * @return Design result (@ref MultiSineResult) holding the spec with the phases set, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is negative or not finite.
 * - `invalid_parameter`: a tone's amplitude or frequency is negative or not finite, no tone has an
 *   amplitude above 0, or, when `Ts` is above 0, a frequency is not below the Nyquist frequency
 *   1/(2·Ts).
 *
 * @see design::with_schroeder_phases, which gives the rule
 * @see "Synthesis of low-peak-factor signals and binary sequences with low autocorrelation"
 *      (Schroeder, 1970), IEEE Trans. Inf. Theory
 */
template<size_t NTones, typename T = double>
constexpr MultiSineResult<NTones, T>
schroeder_multi_sine(const MultiSineSpec<NTones, T>& spec, T Ts = T{0}) {
    return multi_sine(with_schroeder_phases(spec), Ts);
}

} // namespace design

/**
 * @ingroup identification
 * @brief Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose.
 *
 * Call `step()` once per tick. The signal does not end, so `done()` is false and you decide when to
 * stop. `step(t)` evaluates the signal at a time you give and does not move the internal time. Prefer
 * `step()` on a long run: it keeps each tone's phase within one turn, where the argument of `step(t)`
 * grows with the time.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::MultiSineSpec kTones{
 *     .tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 0.5, .frequency = 20.0}}};
 *
 * constexpr auto kSines = design::multi_sine(kTones, kTs);
 * static constinit MultiSine excitation{kSines.as<float>()}; // MultiSine<2, float>
 * // each tick: u = u_op + excitation.step();
 * @endcode
 *
 * @tparam NTones Number of tones
 * @tparam T      Scalar type (float for embedded deployment)
 */
template<size_t NTones, typename T = float>
class MultiSine {
public:
    /** @brief Constructs a generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr MultiSine() = default;

    /** @brief Constructs the generator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr MultiSine(const design::MultiSineResult<NTones, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : MultiSine(damp::as<T>(result)) {}

    /** @brief Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time step() returns 0 and done() is true. */
    constexpr MultiSine(const design::MultiSineResult<NTones, T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(result.success) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed result does not compile
        }
        for (size_t i = 0; i < NTones; ++i) {
            const auto& tone = result.spec.tones[i];
            amplitude_[i] = tone.amplitude;
            omega_[i] = T{2} * damp::numbers::pi_v<T> * tone.frequency;
            start_[i] = damp::wrap_pi(damp::deg2rad(tone.phase));
            step_[i] = damp::wrap_pi(omega_[i] * result.Ts);
        }
        reset();
    }

    /**
     * @brief Returns the sum of the tones at the time @p t, and does not move the internal time.
     * @param t Time [s]; a negative one reads as 0
     */
    [[nodiscard]] constexpr T step(T t) const {
        if (!valid_) {
            return T{0};
        }

        const T tc = damp::max(t, T{0});
        T       y = T{0};
        for (size_t i = 0; i < NTones; ++i) {
            y += amplitude_[i] * damp::sin((omega_[i] * tc) + start_[i]);
        }
        return y;
    }

    /** @brief Returns the sum of the tones at the internal time, and advances that time by Ts. */
    [[nodiscard]] constexpr T step() {
        if (!valid_) {
            return T{0};
        }
        // Each tone keeps its own phase, advanced by 2π·f·Ts per call and wrapped to [−π, π), so the
        // sine's argument stays bounded however long the generator runs. The advance is itself in
        // [−π, π), less than a turn: one compare and one add of 2π wrap it (detail::wrap_once).
        T y = T{0};
        for (size_t i = 0; i < NTones; ++i) {
            y += amplitude_[i] * damp::sin(phase_[i]);
            phase_[i] = detail::wrap_once(phase_[i] + step_[i], -damp::numbers::pi_v<T>, damp::numbers::pi_v<T>);
        }
        return y;
    }

    /** @brief Returns false at any time @p t, since the signal does not end; true for a failed design. */
    [[nodiscard]] constexpr bool done(T t) const {
        (void)t;
        return !valid_;
    }

    /** @brief Returns false, since the signal does not end; true for a failed design. */
    [[nodiscard]] constexpr bool done() const {
        return !valid_;
    }

    /** @brief Restarts every tone from its phase at time 0. */
    constexpr void reset() {
        phase_ = start_;
    }

private:
    damp::array<T, NTones> amplitude_{};  ///< Peak of each tone [units of u]
    damp::array<T, NTones> omega_{};      ///< Each tone's 2π·f [rad/s]
    damp::array<T, NTones> start_{};      ///< Tone phases at time 0, in [−π, π) [rad]
    damp::array<T, NTones> phase_{};      ///< Tone phases at the next step() [rad]
    damp::array<T, NTones> step_{};       ///< Phase advance per step(), 2π·f·Ts wrapped [rad]
    bool                   valid_{false}; ///< Built from a successful design
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NTones, typename T>
MultiSine(const design::MultiSineResult<NTones, T>&) -> MultiSine<NTones, T>;

} // namespace damp
