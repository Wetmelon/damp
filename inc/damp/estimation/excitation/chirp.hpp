// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file chirp.hpp
 * @brief Generates a sine swept from one frequency to another (design::chirp and its generator Chirp).
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps

namespace damp {
namespace design {

/** @brief Selects how a chirp's frequency moves from its start to its end. */
enum class ChirpMode : uint8_t {
    Linear, ///< The frequency changes linearly with time
    Log,    ///< The frequency changes by a constant ratio per unit of time
};

/**
 * @struct ChirpSpec
 * @brief Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law.
 *
 * An end frequency below the start sweeps down. With `ChirpMode::Linear` the frequency changes by the
 * same number of Hz each second. With `ChirpMode::Log` it changes by the same ratio each second, so
 * every octave takes the same time, and both frequencies must be above 0.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ChirpSpec {
    T         amplitude{T{1}};         ///< Peak of the sine [units of u], finite and > 0 (default 1)
    T         start_frequency{T{1}};   ///< Frequency at time 0 [Hz], finite and ≥ 0, > 0 for ChirpMode::Log (default 1)
    T         end_frequency{T{10}};    ///< Frequency at duration [Hz], finite and ≥ 0, > 0 for ChirpMode::Log (default 10)
    T         duration{T{1}};          ///< Time the sweep takes [s], finite and > 0 (default 1)
    ChirpMode mode{ChirpMode::Linear}; ///< Sweep law: ChirpMode::Linear (default) or ChirpMode::Log

    /** @brief Returns true when every field is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::finite_positive(amplitude)) {
            return false;
        }
        if (!damp::finite_positive(duration)) {
            return false;
        }
        if (!damp::finite_non_negative(start_frequency)) {
            return false;
        }
        if (!damp::finite_non_negative(end_frequency)) {
            return false;
        }
        if (mode == ChirpMode::Log) {
            if (start_frequency <= T{0} || end_frequency <= T{0}) {
                return false;
            }
        }
        return true;
    }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ChirpSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ChirpResult
 * @brief Holds the design of a chirp: its spec, its period, and whether and why it failed.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] ChirpResult {
    ChirpSpec<T> spec{};                                  ///< The spec it runs
    bool         success{false};                          ///< True when status == DesignStatus::ok
    T            Ts{0};                                   ///< Sample period of step() [s]; 0 is for step(t) alone
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr ChirpResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts.
 *
 * Designs a chirp, a sine whose frequency sweeps from one value to another over a set time. Use it to
 * excite a plant over a band of frequencies while you identify it, with a `FirstOrderPlantEstimator`
 * for example. To measure a frequency response, excite the plant with a `design::stepped_sine` or a
 * `design::multi_sine` instead, whose spec designs a `FrequencyResponseEstimator`. The sweep is linear
 * or logarithmic in time. Deploy the result as
 * `Chirp excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.
 *
 * The signal is about 0: add it to the command that holds the plant at its operating point,
 * `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kChirp = design::chirp({.amplitude = 0.5, .start_frequency = 1.0, .end_frequency = 100.0, .duration = 10.0}, kTs);
 * static constinit Chirp excitation{kChirp.as<float>()}; // Chirp<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @param spec Amplitude, start and end frequencies, duration, and sweep law.
 * @param Ts     Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`.
 * @return Design result (@ref ChirpResult) holding the spec, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is negative or not finite.
 * - `invalid_parameter`: `amplitude` or `duration` is not finite and positive, or a frequency is
 *   negative or not finite, is 0 with `ChirpMode::Log`, or, when `Ts` is above 0, is not below the
 *   Nyquist frequency 1/(2·Ts).
 *
 * @par Algorithm
 * The signal is @f$u(t) = A \sin\varphi(t)@f$ for @f$0 \le t < T@f$ and 0 after that. With the start
 * frequency @f$f_0@f$ and the end frequency @f$f_1@f$, the phase of the linear sweep is
 * @f[
 *   \varphi(t) = 2\pi\left(f_0 t + \frac{f_1 - f_0}{2T}\,t^2\right),
 * @f]
 * and that of the logarithmic sweep is
 * @f[
 *   \varphi(t) = \frac{2\pi f_0}{\beta}\left(e^{\beta t} - 1\right), \qquad
 *   \beta = \frac{\ln(f_1/f_0)}{T}.
 * @f]
 */
template<typename T = double>
constexpr ChirpResult<T>
chirp(const ChirpSpec<T>& spec, T Ts = T{0}) {
    const bool     below_nyquist = (T{2} * spec.start_frequency * Ts < T{1}) && (T{2} * spec.end_frequency * Ts < T{1});
    ChirpResult<T> result{.spec = spec, .Ts = Ts};
    return detail::set_status(result, detail::checked_status(damp::finite_non_negative(Ts), spec.valid() && below_nyquist));
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Generates a chirp, a sine whose frequency sweeps from one value to another over a set time.
 *
 * Call `step()` once per tick: it returns the chirp's value until the sweep is over, then 0. `step(t)`
 * evaluates the signal at a time you give and does not move the internal time. The sweep's
 * coefficients are computed when the generator is built, so a sample divides by nothing.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kChirp = design::chirp({.amplitude = 0.5, .start_frequency = 1.0, .end_frequency = 100.0, .duration = 10.0}, kTs);
 * static constinit Chirp excitation{kChirp.as<float>()}; // Chirp<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @tparam T Scalar type (float for embedded deployment)
 */
template<typename T = float>
class Chirp {
public:
    /** @brief Constructs a generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr Chirp() = default;

    /** @brief Constructs the generator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr Chirp(const design::ChirpResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Chirp(damp::as<T>(result)) {}

    /** @brief Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time step() returns 0 and done() is true. */
    constexpr Chirp(const design::ChirpResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : amplitude_(design.spec.amplitude), duration_(design.spec.duration), Ts_(design.Ts), valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (valid_) {
            sweep(design.spec);
        }
    }

    /**
     * @brief Returns the chirp's value at the time @p t, and does not move the internal time.
     * @param t Time [s]; a negative one reads as 0
     * @return The chirp's value, or 0 from duration on
     */
    [[nodiscard]] constexpr T step(T t) const {
        if (!valid_ || done(t)) {
            return T{0};
        }

        const T tc = damp::max(t, T{0});
        const T phase = log_ ? (rate_ * (damp::exp(curve_ * tc) - T{1})) : (tc * (rate_ + (curve_ * tc)));
        return amplitude_ * damp::sin(phase);
    }

    /** @brief Returns the chirp's value at the internal time, and advances that time by Ts. */
    [[nodiscard]] constexpr T step() {
        const T out = step(time());
        if (Ts_ > T{0} && !done()) {
            ++k_;
        }
        return out;
    }

    /** @brief Returns true when the sweep is over at the time @p t [s], t ≥ duration, and for a failed design. */
    [[nodiscard]] constexpr bool done(T t) const {
        if (!valid_) {
            return true;
        }
        return t >= duration_;
    }

    /** @brief Returns true when the sweep is over at the internal time, and for a failed design. */
    [[nodiscard]] constexpr bool done() const {
        return done(time());
    }

    /** @brief Restarts the chirp from time 0. */
    constexpr void reset() {
        k_ = 0;
    }

    /** @brief Returns the internal time in seconds, k·Ts after k samples (a count, not a running sum of Ts). */
    [[nodiscard]] constexpr T time() const {
        return static_cast<T>(k_) * Ts_;
    }

private:
    /**
     * @brief Returns the phase's coefficients for @p spec, formed once
     *
     * Linear: φ(t) = 2π(f₀t + ½kt²), k = (f₁ − f₀)/T, held as t·(rate + curve·t) with rate = 2πf₀
     * and curve = πk. Log: f(t) = f₀e^{βt}, β = ln(f₁/f₀)/T, so φ(t) = 2πf₀(e^{βt} − 1)/β, held as
     * rate·(e^{curve·t} − 1) with rate = 2πf₀/β and curve = β. The dimensionless ln(f₁/f₀) is tested
     * (not β, which carries 1/s): within round-off of 0 the sweep is a constant tone, the linear form
     * with curve = 0.
     */
    constexpr void sweep(const design::ChirpSpec<T>& spec) {
        const T two_pi = T{2} * damp::numbers::pi_v<T>;
        if (spec.mode == design::ChirpMode::Linear) {
            rate_ = two_pi * spec.start_frequency;
            curve_ = damp::numbers::pi_v<T> * ((spec.end_frequency - spec.start_frequency) / spec.duration);
            return;
        }
        const T log_ratio = damp::log(spec.end_frequency / spec.start_frequency);
        if (damp::abs(log_ratio) <= eps<T>()) {
            rate_ = two_pi * spec.start_frequency;
            return;
        }
        const T beta = log_ratio / spec.duration;
        rate_ = two_pi * (spec.start_frequency / beta);
        curve_ = beta;
        log_ = true;
    }

    T      amplitude_{T{0}}; ///< The amplitude A
    T      duration_{T{0}};  ///< [s] The sweep's duration T
    T      rate_{T{0}};      ///< Linear: 2πf₀ [rad/s]; log: 2πf₀/β [rad]
    T      curve_{T{0}};     ///< Linear: πk [rad/s²]; log: β [1/s]
    T      Ts_{T{0}};        ///< [s] The period of step()
    size_t k_{0};            ///< Samples emitted by step()
    bool   log_{false};      ///< The log sweep's form, rate·(e^{curve·t} − 1)
    bool   valid_{false};    ///< Built from a successful design
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
Chirp(const design::ChirpResult<T>&) -> Chirp<T>;

} // namespace damp
