// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file frequency_response.hpp
 * @brief Measures a plant's frequency response on the target, and reads its resonances and margins.
 *
 * - design::frequency_response_estimator designs a FrequencyResponseEstimator, which measures the
 *   response at a table of frequencies from the plant's input and output samples, with the coherence of
 *   each point. It takes the spec of the signal that excites the plant: a SteppedSine's, one frequency
 *   at a time, or a MultiSine's, all of them at once.
 * - design::extract_modes, design::extract_valleys and design::extract_frf_features find the resonances
 *   and anti-resonances of the table, with the frequency, damping ratio, and gain of each.
 * - design::margins_from_frf reads the gain and phase margins of a measured open loop.
 *
 * Everything is of fixed size and allocates nothing, so the whole table lives on the target.
 *
 * @see excitation.hpp for SteppedSine and MultiSine
 * @see "System Identification: Theory for the User" (Ljung, 1999), ch. 6: frequency-domain methods
 * @see "Vibration Testing" (McConnell, 1995): the damping ratio from the half-power bandwidth
 */


#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/identification/detail/frequency_response_design.hpp"
#include "damp/identification/excitation/multi_sine.hpp"    // IWYU pragma: export
#include "damp/identification/excitation/stepped_sine.hpp"  // IWYU pragma: export
#include "damp/identification/frequency_response_types.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"

namespace damp {

namespace design {

/**
 * @brief Designs an estimator of a plant's frequency response at a stepped sine's frequencies, one after another, sampled every Ts.
 *
 * Designs a frequency-response estimator, which measures a plant's response G(j2πf) at a table of
 * frequencies from its input and output samples, with the coherence of each point. This form takes
 * the spec of a `design::stepped_sine` and its `Ts`, so the estimator's points are the generator's
 * frequencies and it moves from one to the next in step with it. At each frequency it discards the
 * `settle_cycles` periods and averages the `cycles_per_freq` periods after them in `blocks` blocks.
 * Deploy the result as `FrequencyResponseEstimator frf{res.as<float>()}`, and give it the plant's
 * input and output with `push(u, y)` once per tick, each sample the generator produced.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::SteppedSineSpec kTable{
 *     .frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 20, .settle_cycles = 10, .blocks = 2};
 *
 * static constinit SteppedSine excitation{design::stepped_sine(kTable, kTs).as<float>()};
 * // FrequencyResponseEstimator<3, float>
 * static constinit FrequencyResponseEstimator frf{design::frequency_response_estimator(kTable, kTs).as<float>()};
 * // each tick, until frf.done(): u = u_op + excitation.step(); apply u, read y; (void)frf.push(u, y);
 * // then: frf.table(), and design::extract_modes<1>(frf.table()) for its resonance
 * @endcode
 *
 * @tparam NFreq Number of frequencies, from the spec
 * @tparam T     Scalar type, from the spec
 * @param table The stepped sine's spec: its frequencies, its settling and measured periods, and its blocks.
 * @param Ts    Sample period of `push()` [s], the stepped sine's, finite and positive.
 * @return Design result (@ref FrequencyResponseEstimatorResult) holding the frequencies, the samples of each point, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `design::stepped_sine` refuses the spec at `Ts`.
 *
 * @par Algorithm
 * Over each block, the input and the output, less their means, are multiplied by the same unit phasor
 * @f$e^{-j\omega n}@f$ and summed, which gives their DFTs @f$U@f$ and @f$Y@f$ at the frequency. Summed over
 * the blocks, with @f$\bar U@f$ the conjugate, they give the H1 estimate and the coherence:
 * @f[
 *   S_{yu} = \sum Y \bar U, \quad S_{uu} = \sum |U|^2, \quad S_{yy} = \sum |Y|^2, \qquad
 *   G = \frac{S_{yu}}{S_{uu}}, \qquad \gamma^2 = \frac{|S_{yu}|^2}{S_{uu} S_{yy}}.
 * @f]
 * One block gives @f$\gamma^2 = 1@f$ for any data, so a point measured over one block reports 0.
 *
 * @note Compare with MATLAB®'s frestimate with a frest.Sinestream input, whose SettlingPeriods it
 *       discards as this design discards `settle_cycles`.
 * @see "System Identification: Theory for the User" (Ljung, 1999), ch. 6: frequency-domain methods
 * @see "Random Data: Analysis and Measurement Procedures" (Bendat & Piersol, 2010), §9.1: the H1
 *      estimate and the coherence
 */
template<size_t NFreq, typename T>
constexpr FrequencyResponseEstimatorResult<NFreq, T> frequency_response_estimator(const SteppedSineSpec<NFreq, T>& table, damp::type_identity_t<T> Ts) {
    using Result = FrequencyResponseEstimatorResult<NFreq, T>;
    const auto samples = detail::stepped_sine_samples(table, Ts);
    if (!samples) {
        return detail::refused<Result>(detail::checked_status(damp::finite_positive(Ts), false));
    }
    Result out{.blocks = table.blocks, .Ts = Ts};
    for (size_t i = 0; i < NFreq; ++i) {
        out.frequencies[i] = table.frequencies[i];
        out.settle_samples[i] = (*samples)[i].settle;
        out.block_samples[i] = (*samples)[i].block;
    }
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<size_t NFreq, typename T>
constexpr auto frequency_response_estimator(const SteppedSineSpec<NFreq, T>& table) {
    detail::refuse_without_ts<T>();
    return frequency_response_estimator(table, T{0});
}

/**
 * @brief Designs an estimator of a plant's frequency response at a multi-sine's tones, all at once, sampled every Ts.
 *
 * This form takes the spec of a `design::multi_sine` and a `Ts`, and measures every tone's point at
 * once over a block that holds whole periods of every tone: the multi-sine's period, the fewest
 * samples that do, up to 2¹⁶. Each block is a measurement of its own and replaces the table, so its
 * points report a coherence of 0. The first block holds the plant's transient: read the table after
 * the plant has settled.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::MultiSineSpec kTones{.tones = {
 *     {.amplitude = 1.0, .frequency = 10.0},
 *     {.amplitude = 1.0, .frequency = 20.0},
 *     {.amplitude = 1.0, .frequency = 40.0}}};
 *
 * static constinit MultiSine excitation{design::schroeder_multi_sine(kTones, kTs).as<float>()};
 * // a block of 100 samples
 * static constinit FrequencyResponseEstimator frf{design::frequency_response_estimator(kTones, kTs).as<float>()};
 * // each tick: u = u_op + excitation.step(); apply u, read y; if (frf.push(u, y)): a block is measured
 * @endcode
 *
 * @tparam NTones Number of tones, from the spec
 * @tparam T      Scalar type, from the spec
 * @param tones The multi-sine's spec, one point per tone, in its order.
 * @param Ts    Sample period of `push()` [s], the multi-sine's, finite and positive.
 * @return Design result (@ref FrequencyResponseEstimatorResult) holding the frequencies, the block, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `design::multi_sine` refuses the spec at `Ts`, a tone is at 0 Hz, or no block
 *   of up to 2¹⁶ samples holds whole periods of every tone.
 *
 * @note Compare with MATLAB®'s tfestimate, the H1 estimate from any input over Welch's windows: this
 *       form reads it at the multi-sine's tones, over whole periods of the signal, with no window.
 */
template<size_t NTones, typename T>
constexpr FrequencyResponseEstimatorResult<NTones, T> frequency_response_estimator(const MultiSineSpec<NTones, T>& tones, damp::type_identity_t<T> Ts) {
    using Result = FrequencyResponseEstimatorResult<NTones, T>;
    const auto signal = multi_sine(tones, Ts);
    if (!signal.success || !damp::finite_positive(Ts)) {
        return detail::refused<Result>(detail::checked_status(damp::finite_positive(Ts), false));
    }
    for (size_t i = 0; i < NTones; ++i) {
        if (!(tones.tones[i].frequency > T{0})) {
            return detail::refused<Result>(DesignStatus::invalid_parameter);
        }
    }
    const auto block = detail::common_period_samples(tones, Ts);
    if (!block) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.blocks = 1, .bank = true, .Ts = Ts};
    for (size_t i = 0; i < NTones; ++i) {
        out.frequencies[i] = tones.tones[i].frequency;
        out.block_samples[i] = *block;
    }
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<size_t NTones, typename T>
constexpr auto frequency_response_estimator(const MultiSineSpec<NTones, T>& tones) {
    detail::refuse_without_ts<T>();
    return frequency_response_estimator(tones, T{0});
}

} // namespace design

namespace detail {

/**
 * @brief Lock-in sums for one frequency: U = Σ (u − ū)·e^{−jωn}, Y = Σ (y − ȳ)·e^{−jωn} over a block, ū and ȳ its means.
 *
 * A block of periods that are not whole samples leaves Σ e^{−jωn} short of 0, so the operating point
 * would stay in the sums. Each signal is read from the block's first sample, which keeps float's digits at a
 * far point, and the mean of what is left comes out when the block completes.
 *
 * The phasor e^{−jωn} is rotated by e^{−jω} each sample and pulled back to unit length, so
 * its angle error comes from the rounding of sin ω alone. A Goertzel recursion instead
 * differences terms scaled by 2cos ω ≈ 2, which loses tens of percent in float at small ω.
 */
template<typename T>
struct FrfLockIn {
    T      rot_re{T{1}}; ///< cos ω
    T      rot_im{T{0}}; ///< −sin ω
    T      p_re{T{1}};   ///< Phasor e^{−jωn}, real part
    T      p_im{T{0}};   ///< Phasor e^{−jωn}, imaginary part
    T      u_re{T{0}};   ///< Re U
    T      u_im{T{0}};   ///< Im U
    T      y_re{T{0}};   ///< Re Y
    T      y_im{T{0}};   ///< Im Y
    T      p_sum_re{};   ///< Re Σ e^{−jωn}
    T      p_sum_im{};   ///< Im Σ e^{−jωn}
    T      u_first{};    ///< The block's first u, which its samples are read from
    T      y_first{};    ///< The block's first y
    T      u_sum{};      ///< Σ (u − u_first)
    T      y_sum{};      ///< Σ (y − y_first)
    size_t block{0};     ///< Samples per block (0 = inert)
    size_t count{0};     ///< Samples in the current block

    constexpr FrfLockIn() = default;

    /** @brief Bin at ω = 2πf/fs [rad/sample] over blocks of @p block_size samples. */
    constexpr FrfLockIn(T omega, size_t block_size) : block(block_size) {
        const auto [s, c] = damp::sincos(omega);
        rot_re = c;
        rot_im = -s;
    }

    /** @brief Feed one (u, y) pair; true when the block just completed (sums valid until the next push). */
    constexpr bool push(T u, T y) {
        if (block == 0) {
            return false;
        }
        if (count == block) {
            p_re = T{1};
            p_im = T{0};
            u_re = T{0};
            u_im = T{0};
            y_re = T{0};
            y_im = T{0};
            p_sum_re = T{0};
            p_sum_im = T{0};
            u_sum = T{0};
            y_sum = T{0};
            count = 0;
        }
        if (count == 0) {
            u_first = u;
            y_first = y;
        }
        const T du = formed(u - u_first); // a difference of readings, before it multiplies
        const T dy = formed(y - y_first);
        u_re += du * p_re;
        u_im += du * p_im;
        y_re += dy * p_re;
        y_im += dy * p_im;
        p_sum_re += p_re;
        p_sum_im += p_im;
        u_sum += du;
        y_sum += dy;
        const T re = (p_re * rot_re) - (p_im * rot_im);
        const T im = (p_re * rot_im) + (p_im * rot_re);
        const T g = T{1.5} - (T{0.5} * ((re * re) + (im * im))); // one Newton step toward |p| = 1
        p_re = re * g;
        p_im = im * g;
        ++count;
        if (count < block) {
            return false;
        }
        const T n = static_cast<T>(block);
        const T u_mean = u_sum / n;
        const T y_mean = y_sum / n;
        u_re -= u_mean * p_sum_re;
        u_im -= u_mean * p_sum_im;
        y_re -= y_mean * p_sum_re;
        y_im -= y_mean * p_sum_im;
        return true;
    }
};

/** @brief The cross- and auto-spectra a point sums over its blocks: S_yu, S_uu, and S_yy. */
template<typename T>
struct FrfSums {
    T syu_re{T{0}}; ///< Re S_yu
    T syu_im{T{0}}; ///< Im S_yu
    T suu{T{0}};    ///< S_uu
    T syy{T{0}};    ///< S_yy

    /** @brief Adds one block's Y·conj(U), |U|², and |Y|². */
    constexpr void add(const FrfLockIn<T>& b) {
        syu_re += (b.y_re * b.u_re) + (b.y_im * b.u_im);
        syu_im += (b.y_im * b.u_re) - (b.y_re * b.u_im);
        suu += (b.u_re * b.u_re) + (b.u_im * b.u_im);
        syy += (b.y_re * b.y_re) + (b.y_im * b.y_im);
    }

    /** @brief Returns the point at @p frequency the sums give over @p blocks blocks: not valid with no input power or a sample that was not finite. */
    [[nodiscard]] constexpr FRFPoint<T> point(T frequency, size_t blocks) const {
        FRFPoint<T> p{};
        p.frequency = frequency;
        // Exact-zero guards only: an absolute floor would depend on the units of u, y. A sample that was not
        // finite is still in the sums.
        const bool finite = damp::isfinite(syu_re) && damp::isfinite(syu_im) && damp::isfinite(suu) && damp::isfinite(syy);
        if (!finite || !(suu > T{0})) {
            return p;
        }
        const T gre = syu_re / suu;
        const T gim = syu_im / suu;
        p.magnitude = damp::hypot(gre, gim);
        p.phase = damp::rad2deg(damp::atan2(gim, gre));
        const T num = (syu_re * syu_re) + (syu_im * syu_im);
        const T den = suu * syy;
        if (blocks >= 2 && den > T{0}) { // one block: γ² ≡ 1 by Cauchy–Schwarz, not a measurement
            p.coherence = damp::clamp(num / den, T{0}, T{1});
        }
        p.valid = true;
        return p;
    }
};

} // namespace detail

/**
 * @brief Measures a plant's frequency response at a table of frequencies, from its input and output samples.
 *
 * Call `push(u, y)` once per tick with the input applied and the output measured. `table()` then
 * holds one `FRFPoint` per frequency: `.frequency`, `.magnitude` (|G|, in units of y per unit of u),
 * `.phase`, `.coherence` (γ², near 1 where the output follows the input), and `.valid`. Pass it
 * to `design::pid` for a PID tuned at a crossover, to `design::extract_modes` for the resonances, or
 * to `design::margins_from_frf` for the margins of an open loop.
 *
 * - From a stepped sine's spec, the estimator measures one point after another, in step with the
 *   `SteppedSine` designed from the same spec and `Ts`: `push()` returns true as each point is
 *   measured, and `done()` once the last one is.
 * - From a multi-sine's spec, it measures every point at once, over each period of the signal:
 *   `push()` returns true as each block replaces the table.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::SteppedSineSpec kTable{
 *     .frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 20, .settle_cycles = 10, .blocks = 2};
 *
 * static constinit SteppedSine excitation{design::stepped_sine(kTable, kTs).as<float>()};
 * // FrequencyResponseEstimator<3, float>
 * static constinit FrequencyResponseEstimator frf{design::frequency_response_estimator(kTable, kTs).as<float>()};
 * // each tick, until frf.done(): u = u_op + excitation.step(); apply u, read y; (void)frf.push(u, y);
 * @endcode
 *
 * The excitation goes on top of the command that holds the plant at its operating point,
 * `u = u_op + excitation.step()`; the estimator takes each block's mean out of u and y, so the offset
 * drops out. To measure a running loop's open loop L = C·P, add the excitation `d` at the plant's
 * input, after the controller, and push the plant's input and the controller's output negated:
 * `u = u_c + d; frf.push(u, -u_c);`, since `u_c = −C·P·u` at the excited frequencies. The table is
 * then L, for `design::margins_from_frf`.
 *
 * A sample that is not finite spoils the point it falls in, whose `valid` is then false. `reset()`
 * measures the table again from its first point. `examples/estimation/resonance_notch/` measures an
 * axis this way and notches out its resonance.
 *
 * @tparam NFreq Number of points in the table (≥ 1)
 * @tparam T     Scalar type (float for embedded deployment)
 */
template<size_t NFreq, typename T = float>
class FrequencyResponseEstimator {
public:
    static_assert(NFreq >= 1, "FrequencyResponseEstimator needs at least one point");

    /** @brief Constructs an estimator with no design to run: push() returns false and done() is true until it is assigned one. */
    constexpr FrequencyResponseEstimator() = default;

    /** @brief Constructs the estimator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FrequencyResponseEstimator(const design::FrequencyResponseEstimatorResult<NFreq, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FrequencyResponseEstimator(damp::as<T>(result)) {}

    /** @brief Constructs the estimator from its design: a failed one does not compile when constant-evaluated, and at run time push() returns false and done() is true. */
    constexpr FrequencyResponseEstimator(const design::FrequencyResponseEstimatorResult<NFreq, T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : design_(result), valid_(result.success && damp::finite_positive(result.Ts)) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed result does not compile
        }
        reset();
    }

    /**
     * @brief Adds one sample pair, and returns true when it completes a point, or a block of a bank.
     *
     * Check each point's `valid` then: a sample that was not finite spoils the point it falls in.
     *
     * @param u Plant input of this sample
     * @param y Plant output of this sample
     */
    [[nodiscard]] constexpr bool push(T u, T y) {
        if (!valid_) {
            return false;
        }
        if (design_.bank) {
            return push_bank(u, y);
        }
        return index_ < NFreq && push_point(u, y);
    }

    /** @brief Returns true once every point is measured: the last one of a stepped sine's table, or the first block of a bank; true for a failed design. */
    [[nodiscard]] constexpr bool done() const { return !valid_ || (design_.bank ? bank_measured_ : index_ >= NFreq); }

    /** @brief Returns the index in the table of the point being measured; NFreq once done() for a stepped sine's table, 0 for a bank. */
    [[nodiscard]] constexpr size_t frequency_index() const { return design_.bank ? size_t{0} : index_; }

    /** @brief Returns the table of measured points, one per frequency; check each one's `valid`. */
    [[nodiscard]] constexpr const damp::array<FRFPoint<T>, NFreq>& table() const { return table_; }

    /** @brief Returns the point @p i of the table, i below size(). */
    [[nodiscard]] constexpr const FRFPoint<T>& point(size_t i) const { return table_[i]; }

    /** @brief Returns the number of points in the table, NFreq. */
    [[nodiscard]] static constexpr size_t size() { return NFreq; }

    /** @brief Returns the number of points measured so far. */
    [[nodiscard]] constexpr size_t valid_count() const {
        size_t n = 0;
        for (size_t i = 0; i < NFreq; ++i) {
            if (table_[i].valid) {
                ++n;
            }
        }
        return n;
    }

    /** @brief Returns the sample period of push() [s]; 0 for an estimator with no design. */
    [[nodiscard]] constexpr T sample_time() const { return design_.Ts; }

    /** @brief Clears the table and starts the measurement again from its first point. */
    constexpr void reset() {
        for (size_t i = 0; i < NFreq; ++i) {
            table_[i] = FRFPoint<T>{.frequency = design_.frequencies[i]};
            lock_[i] = valid_ ? detail::FrfLockIn<T>(omega_of(design_.frequencies[i]), design_.block_samples[i]) : detail::FrfLockIn<T>{};
        }
        start_point(0);
        bank_measured_ = false;
    }

private:
    [[nodiscard]] constexpr T omega_of(T frequency) const { return (T{2} * damp::numbers::pi_v<T> * frequency) * design_.Ts; }

    constexpr void start_point(size_t i) {
        index_ = i;
        settle_left_ = (i < NFreq) ? design_.settle_samples[i] : size_t{0};
        blocks_done_ = 0;
        sums_ = detail::FrfSums<T>{};
    }

    /** @brief A stepped sine's sample: discarded while the point settles, then into its blocks. */
    [[nodiscard]] constexpr bool push_point(T u, T y) {
        if (settle_left_ > 0) {
            --settle_left_;
            return false;
        }
        auto& lock = lock_[index_];
        if (!lock.push(u, y)) {
            return false;
        }
        sums_.add(lock);
        ++blocks_done_;
        if (blocks_done_ < design_.blocks) {
            return false;
        }
        table_[index_] = sums_.point(design_.frequencies[index_], blocks_done_);
        start_point(index_ + 1);
        return true;
    }

    /** @brief A multi-sine's sample, into every point's block: the points complete together, each over its one block. */
    [[nodiscard]] constexpr bool push_bank(T u, T y) {
        bool completed = false;
        for (size_t i = 0; i < NFreq; ++i) {
            if (lock_[i].push(u, y)) {
                detail::FrfSums<T> one{};
                one.add(lock_[i]);
                table_[i] = one.point(design_.frequencies[i], 1);
                completed = true;
            }
        }
        bank_measured_ = bank_measured_ || completed;
        return completed;
    }

    design::FrequencyResponseEstimatorResult<NFreq, T> design_{};             ///< The frequencies and the samples of each point
    damp::array<FRFPoint<T>, NFreq>                    table_{};              ///< The measured points
    damp::array<detail::FrfLockIn<T>, NFreq>           lock_{};               ///< Each point's lock-in
    detail::FrfSums<T>                                 sums_{};               ///< The spectra of the point being measured, over its blocks
    size_t                                             index_{NFreq};         ///< The point of a stepped sine's table being measured (NFreq: done)
    size_t                                             settle_left_{0};       ///< Samples still to discard at the point
    size_t                                             blocks_done_{0};       ///< Blocks the point has summed
    bool                                               valid_{false};         ///< Built from a successful design
    bool                                               bank_measured_{false}; ///< A bank has completed a block
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NFreq, typename T>
FrequencyResponseEstimator(const design::FrequencyResponseEstimatorResult<NFreq, T>&) -> FrequencyResponseEstimator<NFreq, T>;

namespace design {

/**
 * @brief Finds at most MaxModes local maxima of |G| in the table, the highest first.
 *
 * Extracts the resonances of a measured frequency response, with the frequency, the damping ratio, and
 * the gain of each. Use them to place a `design::notch`, for example. The table is the one a
 * `FrequencyResponseEstimator` measured, its frequencies in ascending order. Each resonance is a
 * `ResonantMode`: its frequency `.frequency` (and `.omega_n` in rad/s), its damping ratio
 * `.damping_ratio`, its peak `.gain` (|G| there), and `.valid`.
 *
 * @code
 * // frf: a FrequencyResponseEstimator whose table is measured, at kTs
 * const auto modes = design::extract_modes<1>(frf.table(), {.min_coherence = 0.9f});
 * if (modes.success) {
 *     // A notch on the strongest resonance, as wide as its half-power band 2ζf: Q = 1/(2ζ)
 *     const ResonantMode<float>& mode = modes.modes[0];
 *     const auto notch = design::notch(
 *         design::ResonanceSpec<float>{.center = mode.frequency, .Q = 1.0f / (2.0f * mode.damping_ratio)},
 *         static_cast<float>(kTs));
 * }
 * @endcode
 *
 * A resonance is a point whose |G| is above its left neighbor's and not below its right one's. Its
 * frequency is the point's own, so space the table's points closely around a resonance.
 *
 * @tparam MaxModes Most resonances to keep: `extract_modes<2>(table)`
 * @tparam T        Scalar type, from the table
 * @tparam NFreq    Number of points in the table, from the table
 * @param table The measured points, in ascending order of frequency, at least 3.
 * @param spec   Which peaks are kept; left out, every one whose bandwidth the table shows.
 * @return The resonances (@ref ModeExtractorResult), the highest |G| first. `success` is false when there is none.
 *
 * @par Algorithm
 * The damping ratio comes from the half-power bandwidth,
 * @f$\zeta \approx \Delta f / (2 f_n)@f$, with @f$\Delta f@f$ the width of the peak where
 * @f$|G| = |G|_{peak}/\sqrt{2}@f$, interpolated linearly between the points. It is approximate on a
 * coarse table and holds for light damping.
 *
 * @see "Vibration Testing: Theory and Practice" (McConnell, 1995)
 */
template<size_t MaxModes, typename T = float, size_t NFreq>
constexpr ModeExtractorResult<MaxModes, T> extract_modes(
    const damp::array<FRFPoint<T>, NFreq>& table,
    const ModeExtractorSpec<T>&            spec = {}
) {
    return detail::extract_extrema<NFreq, MaxModes, T>(table, spec, FRFFeatureKind::Peak);
}

/**
 * @brief Finds at most MaxModes local minima of |G| in the table, the deepest first.
 *
 * Extracts the anti-resonances of a measured frequency response, with the frequency, the damping
 * ratio, and the gain of each, each a `ResonantMode` whose `.gain` is the valley's depth. Use them to place the zeros of a two-mass model, or a `design::peaking` filter,
 * for example. The table is the one a `FrequencyResponseEstimator` measured, its frequencies in
 * ascending order.
 *
 * @code
 * // frf is a FrequencyResponseEstimator<41> whose table is measured
 * const auto valleys = design::extract_valleys<2>(frf.table(), {.max_valley_gain = 0.2f}); // at most 2 of 41 points
 * // if (valleys.success): valleys.modes[0].frequency, .damping_ratio and .gain are the deepest one's
 * @endcode
 *
 * An anti-resonance is a point whose |G| is below its left neighbor's and not above its right one's. Its
 * frequency is the point's own, so space the table's points closely around it.
 *
 * @tparam MaxModes Most anti-resonances to keep: `extract_valleys<2>(table)`
 * @tparam T        Scalar type, from the table
 * @tparam NFreq    Number of points in the table, from the table
 * @param table The measured points, in ascending order of frequency, at least 3.
 * @param spec   Which valleys are kept; left out, every one whose bandwidth the table shows.
 * @return The anti-resonances (@ref ModeExtractorResult), the lowest |G| first. `success` is false when there is none.
 *
 * @par Algorithm
 * The damping ratio comes from the double-power bandwidth,
 * @f$\zeta \approx \Delta f / (2 f_n)@f$, with @f$\Delta f@f$ the width of the valley where
 * @f$|G| = \sqrt{2}\,|G|_{min}@f$, interpolated linearly between the points.
 *
 * @see "Vibration Testing: Theory and Practice" (McConnell, 1995)
 */
template<size_t MaxModes, typename T = float, size_t NFreq>
constexpr ModeExtractorResult<MaxModes, T> extract_valleys(
    const damp::array<FRFPoint<T>, NFreq>& table,
    const ModeExtractorSpec<T>&            spec = {}
) {
    return detail::extract_extrema<NFreq, MaxModes, T>(table, spec, FRFFeatureKind::Valley);
}

/**
 * @brief Finds at most MaxPeaks local maxima and MaxValleys local minima of |G| in the table.
 *
 * Extracts the resonances and the anti-resonances of a measured frequency response in one call. It is
 * `design::extract_modes` and `design::extract_valleys` on the same table with the same settings, and
 * their pages give the method.
 *
 * @code
 * // frf is a FrequencyResponseEstimator<41> whose table is measured
 * const auto features = design::extract_frf_features<2, 2>(frf.table());
 * // features.peaks[i] for i < features.peak_count, features.valleys[i] for i < features.valley_count
 * @endcode
 *
 * @tparam MaxPeaks   Most resonances to keep: `extract_frf_features<2, 2>(table)`
 * @tparam MaxValleys Most anti-resonances to keep
 * @tparam T          Scalar type, from the table
 * @tparam NFreq      Number of points in the table, from the table
 * @param table The measured points, in ascending order of frequency, at least 3.
 * @param spec   Which peaks and valleys are kept; left out, every one whose bandwidth the table shows.
 * @return Both lists (@ref FRFFeatureResult). `success` is false when both are empty.
 */
template<size_t MaxPeaks, size_t MaxValleys, typename T = float, size_t NFreq>
constexpr FRFFeatureResult<MaxPeaks, MaxValleys, T> extract_frf_features(
    const damp::array<FRFPoint<T>, NFreq>& table,
    const ModeExtractorSpec<T>&            spec = {}
) {
    FRFFeatureResult<MaxPeaks, MaxValleys, T> out{};
    const auto                                peaks = extract_modes<MaxPeaks, T>(table, spec);
    const auto                                valleys = extract_valleys<MaxValleys, T>(table, spec);
    out.peaks = peaks.modes;
    out.valleys = valleys.modes;
    out.peak_count = peaks.count;
    out.valley_count = valleys.count;
    out.success = peaks.success || valleys.success;
    return out;
}

/**
 * @brief Finds the gain crossover and the phase crossover of the table, and the margin at each.
 *
 * Computes the gain and phase margins of a loop from its measured frequency response. Give it the
 * open loop @f$L@f$, the controller times the plant. A table of the plant alone gives the margins of unity
 * feedback around it. To measure @f$L@f$ on the running loop, add the excitation at the plant's input and
 * push the controller's output negated, as `FrequencyResponseEstimator` says. For the margins of a
 * model rather than a measurement, use `analysis::bode` or `analysis::disk_margin` on the host.
 *
 * @code
 * // frf is a FrequencyResponseEstimator<41> whose table holds the open loop
 * const auto margins = design::margins_from_frf(frf.table());
 * // if (margins.has_phase_margin): margins.phase_margin, at margins.gain_crossover_frequency
 * @endcode
 *
 * Each margin is read at the first crossing in the table. The phases may be wrapped into one turn:
 * successive points are unwrapped by the shortest arc. Space the points so that the true phase moves by
 * less than 180° between two of them. A point that is not `valid` is skipped, and so is a crossing next
 * to it.
 *
 * @tparam NFreq Number of points in the table
 * @tparam T     Scalar type
 * @param table The measured points of the open loop, in ascending order of frequency, at least 2.
 * @return The margins found (@ref FRFMargins). `success` is false when the table holds neither crossover.
 *
 * @par Algorithm
 * The gain crossover is where @f$|L|@f$ falls through 1, and the phase margin is
 * @f$180^\circ + \angle L@f$ there. The phase crossover is where @f$\angle L@f$ crosses
 * @f$-180^\circ@f$, and the gain margin is @f$-20\log_{10}|L|@f$ there. Both are interpolated linearly
 * between two points.
 *
 * @note Compare with MATLAB®'s margin on an frd model of the measured open loop.
 */
template<size_t NFreq, typename T = float>
[[nodiscard]] constexpr FRFMargins<T> margins_from_frf(const damp::array<FRFPoint<T>, NFreq>& table) {
    FRFMargins<T> m{};
    if constexpr (NFreq < 2) {
        return m;
    }

    const auto fold = [](T deg) { return damp::wrap(deg, T{-180}, T{180}); }; // into [−180°, 180°)
    // Linear interpolation parameter of `level` between a and b (a ≠ b by the crossing test).
    const auto lerp_t = [](T a, T b, T level) { return (b != a) ? ((level - a) / (b - a)) : T{0}; };

    // Unwrapped phase of the previous valid bin; atan2-wrapped measurements jump
    // ±360° near −180°, exactly where the phase crossover sits.
    T ph_a = T{0};
    for (size_t i = 1; i < NFreq; ++i) {
        const auto& a = table[i - 1];
        const auto& b = table[i];
        if (!a.valid || !b.valid) {
            continue;
        }
        if (i == 1 || !table[i - 2].valid) {
            ph_a = a.phase;
        }
        const T ph_b = ph_a + fold(b.phase - a.phase);

        // Gain crossover: |G| from ≥1 to <1
        if (!m.has_phase_margin && a.magnitude >= T{1} && b.magnitude < T{1}) {
            const T t = lerp_t(a.magnitude, b.magnitude, T{1});
            const T ph = fold(ph_a + t * (ph_b - ph_a));
            m.gain_crossover_frequency = a.frequency + t * (b.frequency - a.frequency);
            // 180° + ∠L folded into (−180°, 180°] (fold gives [−180°, 180°), hence the negations).
            m.phase_margin = -fold(-(T{180} + ph));
            m.has_phase_margin = true;
        }

        // Phase crossover: unwrapped phase crosses −180° (modulo 360°) between a and b.
        if (!m.has_gain_margin) {
            // Shift both so a lies in (−180°, 180°]: the step (< 180°) can then only
            // cross −180° going down or +180° (≡ −180°) going up.
            const T    shift = ph_a - fold(ph_a);
            const T    pa = ph_a - shift;
            const T    pb = ph_b - shift;
            const bool down = (pb <= T{-180});
            const bool up = (pa < T{180} && pb >= T{180});
            if (down || up) {
                const T t = lerp_t(pa, pb, down ? T{-180} : T{180});
                const T mag = a.magnitude + t * (b.magnitude - a.magnitude);
                m.phase_crossover_frequency = a.frequency + t * (b.frequency - a.frequency);
                if (mag > T{0}) {
                    m.gain_margin_db = -T{20} * damp::log10(mag);
                }
                m.has_gain_margin = true;
            }
        }
        ph_a = ph_b;
    }

    m.success = m.has_phase_margin || m.has_gain_margin;
    return m;
}

} // namespace design

} // namespace damp
