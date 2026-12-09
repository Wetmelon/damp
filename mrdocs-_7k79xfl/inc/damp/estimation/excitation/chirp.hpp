// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file chirp.hpp
 * @brief Chirp excitation — design payload and runtime generator
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps

namespace damp {
namespace design {

/**
 * @brief Chirp sweep law.
 */
enum class ChirpMode : uint8_t {
    Linear, ///< Frequency increases linearly in time.
    Log,    ///< Frequency increases exponentially (constant ratio per unit time).
};

/**
 * @struct ChirpConfig
 * @brief Configuration for a sine chirp excitation.
 *
 * Defines `u(t) = amplitude * sin(phi(t))` with linear or logarithmic sweep.
 *
 * @tparam T Scalar type.
 */
template<typename T = double>
struct ChirpConfig {
    T         amplitude{T{1}};         ///< Signal amplitude (> 0)
    T         f_start_hz{T{1}};        ///< Start frequency in Hz (>= 0; > 0 for log mode)
    T         f_end_hz{T{10}};         ///< End frequency in Hz (>= 0; > 0 for log mode)
    T         duration_s{T{1}};        ///< Sweep duration in seconds (> 0)
    ChirpMode mode{ChirpMode::Linear}; ///< Sweep law (linear or logarithmic)

    /**
     * @brief Validate chirp configuration.
     * @return true if all parameters are finite and physically valid.
     */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::finite_positive(amplitude)) {
            return false;
        }
        if (!damp::finite_positive(duration_s)) {
            return false;
        }
        if (!damp::finite_non_negative(f_start_hz)) {
            return false;
        }
        if (!damp::finite_non_negative(f_end_hz)) {
            return false;
        }
        if (mode == ChirpMode::Log) {
            if (f_start_hz <= T{0} || f_end_hz <= T{0}) {
                return false;
            }
        }
        return true;
    }
};

/**
 * @struct ChirpResult
 * @brief Chirp design payload.
 *
 * Carries a validated chirp configuration into the runtime generator. Use
 * `.as<float>()` for embedded deployment after host-side design in double.
 *
 * @tparam T Scalar type.
 */
template<typename T = double>
struct [[nodiscard]] ChirpResult {
    ChirpConfig<T> config{};                                ///< Validated chirp configuration
    bool           success{false};                          ///< status == DesignStatus::ok
    T              Ts{0};                                   ///< [s]Sample period of the internal step() clock (0 = absolute-time step(t) only)
    DesignStatus   status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Convert design payload to another scalar type.
     * @tparam U Target scalar type.
     * @return ChirpResult\<U\> converted element-wise.
     */
    template<typename U>
    [[nodiscard]] constexpr ChirpResult<U> as() const {
        return ChirpResult<U>{
            ChirpConfig<U>{
                static_cast<U>(config.amplitude),
                static_cast<U>(config.f_start_hz),
                static_cast<U>(config.f_end_hz),
                static_cast<U>(config.duration_s),
                config.mode,
            },
            success,
            static_cast<U>(Ts),
            status,
        };
    }
};

/**
 * @brief Build a chirp design payload from a configuration.
 *
 * @param config Chirp configuration.
 * @param Ts     [s]Sample period of the runtime's step() clock (0 = absolute-time step(t) only; < 0 refused)
 * @return ChirpResult with `status` ok (and `success`) for a valid configuration (else invalid_parameter), a valid Ts (else invalid_sample_time), and (for Ts > 0) both
 *         sweep ends below the Nyquist frequency 1/(2·Ts).
 */
template<typename T = double>
[[nodiscard]] constexpr ChirpResult<T>
chirp(const ChirpConfig<T>& config, T Ts = T{0}) {
    const bool     below_nyquist = (T{2} * config.f_start_hz * Ts < T{1}) && (T{2} * config.f_end_hz * Ts < T{1});
    ChirpResult<T> result{.config = config, .Ts = Ts};
    return detail::set_status(result, detail::checked_status(damp::finite_non_negative(Ts), config.valid() && below_nyquist));
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Linear or logarithmic chirp runtime generator.
 *
 * Generates a bounded-time sinusoid with either linear or logarithmic
 * instantaneous frequency sweep. Supports absolute-time evaluation (`step(t)`)
 * and internal-sample-clock evaluation (`step()`). The sweep's coefficients (its rate, f₁/f₀ and
 * the log sweep's β) are formed from the design when the generator is built: a sample divides by
 * nothing.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
class Chirp {
public:
    constexpr Chirp() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr Chirp(const design::ChirpResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Chirp(result.template as<T>()) {}

    /**
     * @brief Construct from a chirp design payload.
     * @param design Validated design payload.
     */
    constexpr Chirp(const design::ChirpResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : amplitude_(design.config.amplitude), duration_(design.config.duration_s), Ts_(design.Ts), valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (valid_) {
            sweep(design.config);
        }
    }

    /**
     * @brief Evaluate chirp at absolute time.
     * @param t Time in seconds.
     * @return Excitation value at `t` (a negative t evaluates at 0), or 0 once `t >= duration_s`.
     */
    [[nodiscard]] constexpr T step(T t) const {
        if (!valid_ || done(t)) {
            return T{0};
        }

        const T tc = damp::max(t, T{0});
        const T phase = log_ ? (rate_ * (damp::exp(curve_ * tc) - T{1})) : (tc * (rate_ + (curve_ * tc)));
        return amplitude_ * damp::sin(phase);
    }

    /**
     * @brief Evaluate chirp at internal time and advance by `Ts`.
     * @return Excitation value at current internal time.
     */
    [[nodiscard]] constexpr T step() {
        const T out = step(time());
        if (Ts_ > T{0} && !done()) {
            ++k_;
        }
        return out;
    }

    /**
     * @brief Query whether the chirp duration has elapsed.
     * @param t Time in seconds.
     * @return true if generator is invalid or `t >= duration_s`.
     */
    [[nodiscard]] constexpr bool done(T t) const {
        if (!valid_) {
            return true;
        }
        return t >= duration_;
    }

    /**
     * @brief Query whether internal time has reached completion.
     * @return true if internal time has elapsed.
     */
    [[nodiscard]] constexpr bool done() const {
        return done(time());
    }

    /**
     * @brief Reset internal time to zero.
     */
    constexpr void reset() {
        k_ = 0;
    }

    /**
     * @brief Read current internal time.
     * @return Internal time in seconds, k·Ts after k samples (a count, not a running sum of Ts).
     */
    [[nodiscard]] constexpr T time() const {
        return static_cast<T>(k_) * Ts_;
    }

private:
    /**
     * @brief The phase's coefficients for @p config, formed once
     *
     * Linear: φ(t) = 2π(f₀t + ½kt²), k = (f₁ − f₀)/T, held as t·(rate + curve·t) with rate = 2πf₀
     * and curve = πk. Log: f(t) = f₀e^{βt}, β = ln(f₁/f₀)/T, so φ(t) = 2πf₀(e^{βt} − 1)/β, held as
     * rate·(e^{curve·t} − 1) with rate = 2πf₀/β and curve = β. The dimensionless ln(f₁/f₀) is tested
     * (not β, which carries 1/s): within round-off of 0 the sweep is a constant tone, the linear form
     * with curve = 0.
     */
    constexpr void sweep(const design::ChirpConfig<T>& config) {
        const T two_pi = T{2} * damp::numbers::pi_v<T>;
        if (config.mode == design::ChirpMode::Linear) {
            rate_ = two_pi * config.f_start_hz;
            curve_ = damp::numbers::pi_v<T> * ((config.f_end_hz - config.f_start_hz) / config.duration_s);
            return;
        }
        const T log_ratio = damp::log(config.f_end_hz / config.f_start_hz);
        if (damp::abs(log_ratio) <= eps<T>()) {
            rate_ = two_pi * config.f_start_hz;
            return;
        }
        const T beta = log_ratio / config.duration_s;
        rate_ = two_pi * (config.f_start_hz / beta);
        curve_ = beta;
        log_ = true;
    }

    T      amplitude_{T{0}}; ///< The amplitude A
    T      duration_{T{0}};  ///< [s]The sweep's duration T
    T      rate_{T{0}};      ///< Linear: 2πf₀ [rad/s]; log: 2πf₀/β [rad]
    T      curve_{T{0}};     ///< Linear: πk [rad/s²]; log: β [1/s]
    T      Ts_{T{0}};
    size_t k_{0};       ///< Samples emitted by step()
    bool   log_{false}; ///< The log sweep's form, rate·(e^{curve·t} − 1)
    bool   valid_{false};
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
Chirp(const design::ChirpResult<T>&) -> Chirp<T>;

} // namespace damp
