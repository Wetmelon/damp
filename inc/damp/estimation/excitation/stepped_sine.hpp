// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file stepped_sine.hpp
 * @brief Stepped-sine excitation: design::stepped_sine and its generator SteppedSine
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace design {

/**
 * @struct SteppedSineConfig
 * @brief Sets a stepped sine's table of frequencies, its amplitude, and how many cycles of each it runs.
 *
 * The generator runs `cycles_per_freq` periods of each frequency in `frequencies_hz`, in the order of
 * the table, at the same amplitude.
 *
 * @tparam NFreq Number of frequencies
 * @tparam T     Scalar type
 */
template<size_t NFreq, typename T = double>
struct SteppedSineConfig {
    damp::array<T, NFreq> frequencies_hz{};    ///< The frequencies in the order they run [Hz], NFreq of them, each finite and > 0
    T                     amplitude{T{1}};     ///< Peak of the sine [units of u], finite and ≥ 0 (default 1)
    size_t                cycles_per_freq{10}; ///< Periods run at each frequency, ≥ 1 (default 10)
    T                     phase_rad{T{0}};     ///< Phase each frequency starts at [rad], finite (default 0)

    /** @brief True when every field is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        if constexpr (NFreq == 0) {
            return false;
        }
        if (!damp::finite_non_negative(amplitude)) {
            return false;
        }
        if (cycles_per_freq == 0) {
            return false;
        }
        if (!damp::isfinite(phase_rad)) {
            return false;
        }
        for (size_t i = 0; i < NFreq; ++i) {
            if (!damp::finite_positive(frequencies_hz[i])) {
                return false;
            }
        }
        return true;
    }

    /** @brief The same configuration in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SteppedSineConfig<NFreq, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct SteppedSineResult
 * @brief Design result for a stepped sine: its configuration, its period, and whether and why it failed. SteppedSine runs it.
 *
 * @tparam NFreq Number of frequencies
 * @tparam T     Scalar type
 */
template<size_t NFreq, typename T = double>
struct [[nodiscard]] SteppedSineResult {
    SteppedSineConfig<NFreq, T> config{};                                ///< The configuration, as given
    bool                        success{false};                          ///< True when status == DesignStatus::ok
    T                           Ts{0};                                   ///< Sample period of step() [s]
    DesignStatus                status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SteppedSineResult<NFreq, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a stepped sine from its table of frequencies, its amplitude, and its cycles per frequency, at the sample period Ts.
 *
 * Designs a stepped sine, which runs a sine at one frequency after another from a table. Use it to
 * measure a plant's frequency response one frequency at a time, with `begin_bin()` and `push()` of a
 * `FrequencyResponseEstimator`. Deploy the result as `SteppedSine excitation{res.as<float>()}`, and
 * call `step()` once per tick until `done()`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::SteppedSineConfig<3> kTable{.frequencies_hz = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 30};
 * constexpr auto kSine = design::stepped_sine(kTable, kTs);
 * static constinit SteppedSine excitation{kSine.as<float>()}; // SteppedSine<3, float>
 * // each tick, until excitation.done(): u = excitation.step();
 * @endcode
 *
 * @tparam NFreq Number of frequencies
 * @tparam T     Scalar type
 * @param config Frequencies, amplitude, cycles per frequency, and start phase.
 * @param Ts     Sample period of `step()` [s], finite and positive.
 * @return Design result (@ref SteppedSineResult) holding the configuration, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a frequency is not finite and positive or is not below the Nyquist frequency
 *   1/(2·Ts), `amplitude` is negative or not finite, `cycles_per_freq` is 0, or `phase_rad` is not
 *   finite.
 *
 * @par Algorithm
 * At each frequency @f$f_i@f$ the signal is @f$u(t) = A \sin(2\pi f_i t + \varphi)@f$, its time counted
 * from the first sample at that frequency. The generator moves to the next frequency at the first
 * sample with @f$f_i t@f$ at or above `cycles_per_freq`.
 */
template<size_t NFreq, typename T = double>
[[nodiscard]] constexpr SteppedSineResult<NFreq, T>
stepped_sine(const SteppedSineConfig<NFreq, T>& config, T Ts) {
    bool below_nyquist = true;
    for (size_t i = 0; i < NFreq; ++i) {
        below_nyquist = below_nyquist && (T{2} * config.frequencies_hz[i] * Ts < T{1});
    }
    SteppedSineResult<NFreq, T> result{.config = config, .Ts = Ts};
    return detail::set_status(result, detail::checked_status(damp::finite_positive(Ts), config.valid() && below_nyquist));
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Generates a stepped sine, which runs a sine at one frequency after another from a table.
 *
 * Call `step()` once per tick: it returns the sine's value, and 0 once the last frequency is over.
 * `frequency_index()` and `frequency_hz()` say which frequency the next sample has, to pair the
 * generator with the bins of a `FrequencyResponseEstimator`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::SteppedSineConfig<3> kTable{.frequencies_hz = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 30};
 * constexpr auto kSine = design::stepped_sine(kTable, kTs);
 * static constinit SteppedSine excitation{kSine.as<float>()}; // SteppedSine<3, float>
 * // each tick, until excitation.done(): u = excitation.step();
 * @endcode
 *
 * @tparam NFreq Number of frequencies
 * @tparam T     Scalar type (float for embedded deployment)
 */
template<size_t NFreq, typename T = float>
class SteppedSine {
public:
    /** @brief A generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr SteppedSine() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr SteppedSine(const design::SteppedSineResult<NFreq, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SteppedSine(result.template as<T>()) {}

    /** @brief From its design. A failed one does not compile when constant-evaluated; at run time step() returns 0 and done() is true. */
    constexpr SteppedSine(const design::SteppedSineResult<NFreq, T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : config_(design.config), Ts_(design.Ts), valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (valid_) {
            start_frequency(0);
        }
    }

    /** @brief Returns the sine's value at the active frequency and advances by Ts, to the next frequency after the last cycle; returns 0 once done(). */
    [[nodiscard]] constexpr T step() {
        if (!valid_ || done()) {
            return T{0};
        }

        // The tone is evaluated at t = k·Ts from a sample count k, not a running sum of Ts.
        const T f = config_.frequencies_hz[index_];
        const T t = static_cast<T>(k_) * Ts_;
        const T out = config_.amplitude * damp::sin((T{2} * damp::numbers::pi_v<T> * f * t) + config_.phase_rad);

        ++k_;
        if (f * static_cast<T>(k_) * Ts_ >= static_cast<T>(config_.cycles_per_freq)) {
            if (index_ + 1 < NFreq) {
                start_frequency(index_ + 1);
            } else {
                finished_ = true;
            }
        }
        return out;
    }

    /** @brief True once the last frequency has run its cycles, and for a failed design. */
    [[nodiscard]] constexpr bool done() const {
        return !valid_ || finished_;
    }

    /** @brief Restarts from the first frequency. */
    constexpr void reset() {
        finished_ = false;
        if (valid_) {
            start_frequency(0);
        }
    }

    /** @brief The active frequency's index in the table; the last one's once done(). */
    [[nodiscard]] constexpr size_t frequency_index() const { return index_; }

    /** @brief The active frequency [Hz]; 0 once done() and for a failed design. */
    [[nodiscard]] constexpr T frequency_hz() const {
        if (!valid_ || finished_ || index_ >= NFreq) {
            return T{0};
        }
        return config_.frequencies_hz[index_];
    }

    /** @brief The sine's amplitude [units of u], the same at every frequency. */
    [[nodiscard]] constexpr T amplitude() const { return config_.amplitude; }

private:
    constexpr void start_frequency(size_t i) {
        index_ = i;
        k_ = 0;
        finished_ = false;
    }

    design::SteppedSineConfig<NFreq, T> config_{};
    T                                   Ts_{T{0}};
    size_t                              k_{0}; ///< Samples emitted at the active frequency
    size_t                              index_{0};
    bool                                valid_{false};
    bool                                finished_{false};
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NFreq, typename T>
SteppedSine(const design::SteppedSineResult<NFreq, T>&) -> SteppedSine<NFreq, T>;

} // namespace damp
