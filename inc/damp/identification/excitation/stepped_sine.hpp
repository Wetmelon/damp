// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file stepped_sine.hpp
 * @brief Generates a sine at one frequency after another (design::stepped_sine and its generator SteppedSine).
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/detail/delay_split.hpp" // nearest_samples

namespace damp {
namespace design {

/**
 * @struct SteppedSineSpec
 * @brief Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs.
 *
 * At each frequency of `frequencies`, in the order of the table, the generator runs
 * `settle_cycles` periods while the plant's transient dies out, then `cycles_per_freq` periods to
 * measure, at the same amplitude. `design::frequency_response_estimator` takes the same spec, so its
 * points are the generator's frequencies: it discards the settling periods and averages the measured
 * ones in `blocks` blocks.
 *
 * The number of frequencies and the scalar come from the braces:
 * `SteppedSineSpec{.frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5}` is a
 * `SteppedSineSpec<3, double>`.
 *
 * @tparam NFreq Number of frequencies (≥ 1)
 * @tparam T     Scalar type
 */
template<size_t NFreq, typename T = double>
struct SteppedSineSpec {
    static_assert(NFreq >= 1, "SteppedSineSpec lists at least one frequency: SteppedSineSpec{.frequencies = {10.0, 20.0}}.");

    T                        frequencies[NFreq]{}; ///< The frequencies in the order they run [Hz], each finite, > 0, and below the Nyquist frequency 1/(2·Ts)
    damp::type_identity_t<T> amplitude{T{1}};      ///< Peak of the sine [units of u], finite and ≥ 0 (default 1)
    size_t                   cycles_per_freq{10};  ///< Periods measured at each frequency, after the settling ones, ≥ 1 (default 10)
    size_t                   settle_cycles{0};     ///< Periods run first at each frequency, while the plant's transient dies out, which an estimator discards (default 0)
    size_t                   blocks{1};            ///< Blocks an estimator averages the measured periods in, ≥ 1 and dividing cycles_per_freq; two or more measure the coherence (default 1)
    damp::type_identity_t<T> phase{T{0}};          ///< Phase each frequency starts at [deg], finite (default 0)

    /** @brief Returns true when every field is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::finite_non_negative(amplitude) || !damp::isfinite(phase)) {
            return false;
        }
        if (cycles_per_freq == 0 || blocks == 0 || cycles_per_freq % blocks != 0) {
            return false;
        }
        for (size_t i = 0; i < NFreq; ++i) {
            if (!damp::finite_positive(frequencies[i])) {
                return false;
            }
        }
        return true;
    }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SteppedSineSpec<NFreq, U> as() const {
        SteppedSineSpec<NFreq, U> out{
            .amplitude = static_cast<U>(amplitude),
            .cycles_per_freq = cycles_per_freq,
            .settle_cycles = settle_cycles,
            .blocks = blocks,
            .phase = static_cast<U>(phase),
        };
        for (size_t i = 0; i < NFreq; ++i) {
            out.frequencies[i] = static_cast<U>(frequencies[i]);
        }
        return out;
    }
};

namespace detail {

/** @brief The samples a stepped sine spends at one frequency: those an estimator discards, and those of each of its blocks. */
struct SteppedSineSamples {
    size_t settle{0}; ///< Samples of the settling periods
    size_t block{0};  ///< Samples of each block, cycles_per_freq/blocks periods rounded, at least 1
};

/**
 * @brief The samples of each frequency of a stepped sine at Ts, which design::stepped_sine and
 *        design::frequency_response_estimator both read, so the generator and the estimator agree
 * @return One entry per frequency, or nullopt for a spec out of its range, a frequency not below the
 *         Nyquist frequency, or a count that does not fit a size_t
 */
template<size_t NFreq, typename T>
[[nodiscard]] constexpr damp::optional<damp::array<SteppedSineSamples, NFreq>> stepped_sine_samples(const SteppedSineSpec<NFreq, T>& spec, T Ts) {
    if (!spec.valid() || !damp::finite_positive(Ts)) {
        return damp::nullopt;
    }
    constexpr size_t                       cap = damp::numeric_limits<size_t>::max() / 4;
    const T                                block_cycles = static_cast<T>(spec.cycles_per_freq / spec.blocks);
    damp::array<SteppedSineSamples, NFreq> out{};
    for (size_t i = 0; i < NFreq; ++i) {
        const T f = spec.frequencies[i];
        if (!(T{2} * f * Ts < T{1})) {
            return damp::nullopt;
        }
        const auto settle = nearest_samples(static_cast<T>(spec.settle_cycles) / f, Ts, cap);
        const auto block = nearest_samples(block_cycles / f, Ts, cap);
        if (!settle || !block || *block == 0 || *block > (cap - *settle) / spec.blocks) {
            return damp::nullopt;
        }
        out[i] = {.settle = *settle, .block = *block};
    }
    return out;
}

} // namespace detail

/**
 * @struct SteppedSineResult
 * @brief Holds the design of a stepped sine: its spec, the samples it runs at each frequency, its period, and whether and why it failed.
 *
 * @tparam NFreq Number of frequencies
 * @tparam T     Scalar type
 */
template<size_t NFreq, typename T = double>
struct [[nodiscard]] SteppedSineResult {
    SteppedSineSpec<NFreq, T>  spec{};                                  ///< The spec it runs
    damp::array<size_t, NFreq> samples{};                               ///< Samples run at each frequency, the settling periods and the blocks
    bool                       success{false};                          ///< True when status == DesignStatus::ok
    T                          Ts{0};                                   ///< Sample period of step() [s]
    DesignStatus               status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr SteppedSineResult<NFreq, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a stepped sine from its table of frequencies, its amplitude, and its periods per frequency, at the sample period Ts.
 *
 * Designs a stepped sine, which runs a sine at one frequency after another from a table. Use it to
 * measure a plant's frequency response one frequency at a time: design a
 * `design::frequency_response_estimator` from the same spec and `Ts`, and give it each sample. Deploy
 * the result as `SteppedSine excitation{res.as<float>()}`, and call `step()` once per tick until
 * `done()`.
 *
 * The signal is about 0: add it to the command that holds the plant at its operating point,
 * `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::SteppedSineSpec kTable{
 *     .frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 20, .settle_cycles = 10};
 *
 * constexpr auto kSine = design::stepped_sine(kTable, kTs);
 * static constinit SteppedSine excitation{kSine.as<float>()}; // SteppedSine<3, float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @tparam NFreq Number of frequencies, from the spec
 * @tparam T     Scalar type, from the spec
 * @param spec Frequencies, amplitude, settling and measured periods, blocks, and start phase.
 * @param Ts   Sample period of `step()` [s], finite and positive.
 * @return Design result (@ref SteppedSineResult) holding the spec, the samples at each frequency, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a frequency is not finite and positive or is not below the Nyquist frequency
 *   1/(2·Ts), `amplitude` is negative or not finite, `cycles_per_freq` or `blocks` is 0, `blocks`
 *   does not divide `cycles_per_freq`, or `phase` is not finite.
 *
 * @par Algorithm
 * At each frequency @f$f_i@f$ the signal is @f$u(t) = A \sin(2\pi f_i t + \varphi)@f$, its time counted
 * from the first sample at that frequency. It lasts the settling periods rounded to whole samples, then
 * `blocks` blocks of `cycles_per_freq / blocks` periods, each rounded to whole samples. Prefer
 * frequencies whose period is a whole number of samples, so that each block holds whole periods.
 */
template<size_t NFreq, typename T = double>
constexpr SteppedSineResult<NFreq, T>
stepped_sine(const SteppedSineSpec<NFreq, T>& spec, T Ts) {
    SteppedSineResult<NFreq, T> result{.spec = spec, .Ts = Ts};
    const auto                  samples = detail::stepped_sine_samples(spec, Ts);
    if (samples) {
        for (size_t i = 0; i < NFreq; ++i) {
            result.samples[i] = (*samples)[i].settle + (spec.blocks * (*samples)[i].block);
        }
    }
    return detail::set_status(result, detail::checked_status(damp::finite_positive(Ts), samples.has_value()));
}

} // namespace design

/**
 * @ingroup identification
 * @brief Generates a stepped sine, which runs a sine at one frequency after another from a table.
 *
 * Call `step()` once per tick: it returns the sine's value, and 0 once the last frequency is over.
 * `frequency_index()` and `frequency()` say which frequency the next sample has. A
 * `FrequencyResponseEstimator` designed from the same spec and `Ts` moves through the same table in
 * step with it, when it is given each sample.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::SteppedSineSpec kTable{
 *     .frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 20, .settle_cycles = 10};
 *
 * constexpr auto kSine = design::stepped_sine(kTable, kTs);
 * static constinit SteppedSine excitation{kSine.as<float>()}; // SteppedSine<3, float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @tparam NFreq Number of frequencies
 * @tparam T     Scalar type (float for embedded deployment)
 */
template<size_t NFreq, typename T = float>
class SteppedSine {
public:
    /** @brief Constructs a generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr SteppedSine() = default;

    /** @brief Constructs the generator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr SteppedSine(const design::SteppedSineResult<NFreq, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SteppedSine(damp::as<T>(result)) {}

    /** @brief Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time step() returns 0 and done() is true. */
    constexpr SteppedSine(const design::SteppedSineResult<NFreq, T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : samples_(result.samples), amplitude_(result.spec.amplitude), phase_(damp::deg2rad(result.spec.phase)), Ts_(result.Ts), valid_(result.success) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed result does not compile
        }
        for (size_t i = 0; i < NFreq; ++i) {
            frequencies_[i] = result.spec.frequencies[i];
        }
        if (valid_) {
            start_frequency(0);
        }
    }

    /** @brief Returns the sine's value at the active frequency and advances by Ts, to the next frequency after its last sample; returns 0 once done(). */
    [[nodiscard]] constexpr T step() {
        if (!valid_ || done()) {
            return T{0};
        }

        // The tone is evaluated at t = k·Ts from a sample count k, not a running sum of Ts.
        const T f = frequencies_[index_];
        const T t = static_cast<T>(k_) * Ts_;
        const T out = amplitude_ * damp::sin((T{2} * damp::numbers::pi_v<T> * f * t) + phase_);

        ++k_;
        if (k_ >= samples_[index_]) {
            if (index_ + 1 < NFreq) {
                start_frequency(index_ + 1);
            } else {
                finished_ = true;
            }
        }
        return out;
    }

    /** @brief Returns true once the last frequency has run its periods, and for a failed design. */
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

    /** @brief Returns the active frequency's index in the table; the last one's once done(). */
    [[nodiscard]] constexpr size_t frequency_index() const { return index_; }

    /** @brief Returns the active frequency [Hz]; 0 once done() and for a failed design. */
    [[nodiscard]] constexpr T frequency() const {
        if (!valid_ || finished_ || index_ >= NFreq) {
            return T{0};
        }
        return frequencies_[index_];
    }

    /** @brief Returns the sine's amplitude [units of u], the same at every frequency. */
    [[nodiscard]] constexpr T amplitude() const { return amplitude_; }

private:
    constexpr void start_frequency(size_t i) {
        index_ = i;
        k_ = 0;
        finished_ = false;
    }

    damp::array<T, NFreq>      frequencies_{};   ///< [Hz] The frequencies, in the order they run
    damp::array<size_t, NFreq> samples_{};       ///< Samples run at each frequency
    T                          amplitude_{T{0}}; ///< Peak of the sine [units of u]
    T                          phase_{T{0}};     ///< [rad] Phase each frequency starts at
    T                          Ts_{T{0}};        ///< [s] The period of step()
    size_t                     k_{0};            ///< Samples emitted at the active frequency
    size_t                     index_{0};        ///< The frequency running
    bool                       valid_{false};    ///< Built from a successful design
    bool                       finished_{false}; ///< Every frequency has run
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NFreq, typename T>
SteppedSine(const design::SteppedSineResult<NFreq, T>&) -> SteppedSine<NFreq, T>;

} // namespace damp
