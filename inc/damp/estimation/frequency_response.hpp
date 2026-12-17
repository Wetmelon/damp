// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file frequency_response.hpp
 * @brief Measures a plant's frequency response on the target, and reads its resonances and margins
 *
 * - FrequencyResponseEstimator measures the response at a table of frequencies from the plant's input
 *   and output samples, with the coherence of each point. A SteppedSine excites one frequency at a time,
 *   and a MultiSine all of them at once.
 * - design::extract_modes, design::extract_valleys and design::extract_frf_features find the resonances
 *   and anti-resonances of the table, with the frequency, damping ratio, and gain of each.
 * - design::margins_from_frf reads the gain and phase margins of a measured open loop.
 *
 * Everything is of fixed size and allocates nothing, so the whole table lives on the target.
 *
 * @see excitation.hpp for SteppedSine and MultiSine
 * @see "System Identification" (Ljung, 1999), §6 (frequency-domain ID)
 * @see "Vibration Testing" (McConnell, 1995): the damping ratio from the half-power bandwidth
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp {

/**
 * @brief Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct FrfPoint {
    T    freq_hz{T{0}};   ///< Frequency [Hz]
    T    magnitude{T{0}}; ///< |G(jω)| [units of y per unit of u]
    T    phase_rad{T{0}}; ///< arg(G) [rad]
    T    coherence{T{0}}; ///< Coherence γ², from 0 to 1; 0 is also a point measured over one block, which shows none
    bool valid{false};    ///< True once the point is measured: false until then, when the input had no power at f, and when a sample was not finite

    /** @brief The same point in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FrfPoint<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief Lock-in sums for one frequency: U = Σ u·e^{−jωn}, Y = Σ y·e^{−jωn} over a block.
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
            count = 0;
        }
        u_re += u * p_re;
        u_im += u * p_im;
        y_re += y * p_re;
        y_im += y * p_im;
        const T re = (p_re * rot_re) - (p_im * rot_im);
        const T im = (p_re * rot_im) + (p_im * rot_re);
        const T g = T{1.5} - (T{0.5} * ((re * re) + (im * im))); // one Newton step toward |p| = 1
        p_re = re * g;
        p_im = im * g;
        ++count;
        return count == block;
    }
};

} // namespace detail

/**
 * @brief Measures a plant's frequency response at a table of frequencies, from its input and output samples.
 *
 * It has no design: give it the sample rate, then measure in one of two ways.
 *
 * - One frequency at a time, with a `SteppedSine`: `begin_bin()` starts a point of the table, and
 *   `push(u, y)` takes each sample until it returns true.
 * - All frequencies at once, with a `MultiSine`: `configure_bin()` sets each point, and
 *   `push_bank(u, y)` takes each sample. Every block updates all the points.
 *
 * `table()` then holds the magnitude, the phase, and the coherence of each point. Pass it to
 * `design::extract_modes` for the resonances, or to `design::margins_from_frf` for the margins of an
 * open loop.
 *
 * @code
 * FrequencyResponseEstimator<8> frf{1000.0f}; // 8 points, sampled at 1 kHz
 * // for each point i, at f [Hz]: discard 5 cycles, then average two blocks of 10 cycles
 * const size_t settle = frf.coherent_block_size(f, 5);
 * const size_t block = frf.coherent_block_size(f, 10);
 * if (frf.begin_bin(i, f, block, 2, settle)) { } // false: refused
 * // each tick, until it returns true: frf.push(u, y);
 * // with the table full: const auto modes = design::extract_modes<8, 2>(frf.table());
 * @endcode
 *
 * A block must hold a whole number of cycles of its frequency. `coherent_block_size(freq_hz, cycles)`
 * gives its length, and so does the static `coherent_block_size(freq_hz, fs_hz, cycles)` without an
 * estimator. The coherence needs two blocks or more. A point measured over one block
 * reports 0, because one block gives 1 for any data.
 *
 * @tparam NFreq Number of points in the table (≥ 1)
 * @tparam T     Scalar type (float for embedded deployment)
 *
 * @par Algorithm
 * Over each block, the input and the output are multiplied by the same unit phasor
 * @f$e^{-j\omega n}@f$ and summed, which gives their DFTs @f$U@f$ and @f$Y@f$ at the frequency. Summed over
 * the blocks, with @f$\bar U@f$ the conjugate, they give the H1 estimate and the coherence:
 * @f[
 *   S_{yu} = \sum Y \bar U, \quad S_{uu} = \sum |U|^2, \quad S_{yy} = \sum |Y|^2, \qquad
 *   G = \frac{S_{yu}}{S_{uu}}, \qquad \gamma^2 = \frac{|S_{yu}|^2}{S_{uu} S_{yy}}.
 * @f]
 *
 * @see "System Identification" (Ljung, 1999), §6 (frequency-domain ID)
 */
template<size_t NFreq, typename T = float>
class FrequencyResponseEstimator {
public:
    static_assert(NFreq >= 1, "FrequencyResponseEstimator needs at least one bin");

    /** @brief An estimator with no sample rate: it refuses every point until set_sample_rate() gives it one. */
    constexpr FrequencyResponseEstimator() = default;

    /** @brief From the sample rate [Hz], finite and positive. */
    constexpr explicit FrequencyResponseEstimator(T fs_hz) : fs_(fs_hz) {}

    /**
     * @brief Returns the block length that holds @p cycles periods of a frequency, round(cycles·fs/f) samples.
     *
     * Prefer frequencies that make the length a whole number before the rounding.
     *
     * @param freq_hz Frequency [Hz], finite and positive
     * @param fs_hz   Sample rate [Hz], finite and positive
     * @param cycles  Periods in the block, ≥ 1
     * @return Block length in samples, at least 1; 1 for an argument out of its range
     */
    [[nodiscard]] static constexpr size_t coherent_block_size(T freq_hz, T fs_hz, size_t cycles) {
        if (!damp::finite_positive(freq_hz) || !damp::finite_positive(fs_hz) || cycles == 0) {
            return 1;
        }
        const T n = static_cast<T>(cycles) * fs_hz / freq_hz;
        auto    N = static_cast<size_t>(n + static_cast<T>(0.5));
        if (N < 1) {
            N = 1;
        }
        return N;
    }

    /** @brief Returns the block length that holds @p cycles periods of a frequency, at the estimator's sample rate. */
    [[nodiscard]] constexpr size_t coherent_block_size(T freq_hz, size_t cycles) const {
        return coherent_block_size(freq_hz, fs_, cycles);
    }

    /**
     * @brief Starts the measurement of one point of the table, the samples given to push().
     *
     * It discards `settle_samples`, then averages `num_blocks` successive blocks. It clears the point first,
     * and replaces a measurement in progress.
     *
     * @param index          Index of the point in the table, below NFreq
     * @param freq_hz        Frequency [Hz], above 0 and below half the sample rate
     * @param block_size     Samples per block, ≥ 1
     * @param num_blocks     Blocks to average, ≥ 1; two or more measure the coherence
     * @param settle_samples Samples discarded first, while the plant's transient dies out
     * @return False for an argument out of its range or a sample rate not set; no measurement is then active
     */
    [[nodiscard]] constexpr bool begin_bin(
        size_t index,
        T      freq_hz,
        size_t block_size,
        size_t num_blocks = 1,
        size_t settle_samples = 0
    ) {
        if (!bin_ok(index, freq_hz, block_size) || num_blocks == 0) {
            sequential_active_ = false;
            return false;
        }
        active_index_ = index;
        active_freq_ = freq_hz;
        blocks_target_ = num_blocks;
        blocks_done_ = 0;
        settle_left_ = settle_samples;
        syu_re_ = T{0};
        syu_im_ = T{0};
        suu_ = T{0};
        syy_ = T{0};
        lock_ = detail::FrfLockIn<T>(omega_of(freq_hz), block_size);
        sequential_active_ = true;
        table_[index] = FrfPoint<T>{};
        table_[index].freq_hz = freq_hz;
        return true;
    }

    /**
     * @brief Sets one point of the table for the bank that push_bank() feeds, and clears it.
     *
     * Give every point the same `block_size`, so that push_bank() completes them together. Each block is an
     * estimate of its own, without an average over blocks, so these points report a coherence of 0.
     *
     * @param index      Index of the point in the table, below NFreq
     * @param freq_hz    Frequency [Hz], above 0 and below half the sample rate
     * @param block_size Samples per block, ≥ 1
     * @return False, the point left as it was, for an argument out of its range or a sample rate not set
     */
    [[nodiscard]] constexpr bool configure_bin(size_t index, T freq_hz, size_t block_size) {
        if (!bin_ok(index, freq_hz, block_size)) {
            return false;
        }
        bank_[index] = detail::FrfLockIn<T>(omega_of(freq_hz), block_size);
        bank_active_[index] = true;
        table_[index] = FrfPoint<T>{};
        table_[index].freq_hz = freq_hz;
        return true;
    }

    /**
     * @brief Adds one sample pair to the point begin_bin() started, and returns true when the measurement is over.
     *
     * Check the point's `valid` then: a sample that was not finite spoils the whole point. Measure it again.
     *
     * @param u Plant input of this sample
     * @param y Plant output of this sample
     */
    [[nodiscard]] constexpr bool push(T u, T y) {
        if (!sequential_active_) {
            return false;
        }
        if (settle_left_ > 0) {
            --settle_left_;
            return false;
        }
        if (!lock_.push(u, y)) {
            return false;
        }
        accumulate_block(lock_);
        ++blocks_done_;
        if (blocks_done_ < blocks_target_) {
            return false;
        }
        finalize_point(active_index_, active_freq_, blocks_done_);
        sequential_active_ = false;
        return true;
    }

    /**
     * @brief Adds one sample pair to every point configure_bin() set, and returns true when one of them completes a block.
     *
     * Points of the same block size complete together. The next block then starts, and replaces their results
     * when it completes.
     *
     * @param u Plant input of this sample
     * @param y Plant output of this sample
     */
    [[nodiscard]] constexpr bool push_bank(T u, T y) {
        bool any_active = false;
        bool completed = false;
        for (size_t i = 0; i < NFreq; ++i) {
            if (!bank_active_[i]) {
                continue;
            }
            any_active = true;
            if (bank_[i].push(u, y)) {
                // Single-block H1 for this bin.
                syu_re_ = T{0};
                syu_im_ = T{0};
                suu_ = T{0};
                syy_ = T{0};
                accumulate_block(bank_[i]);
                finalize_point(i, table_[i].freq_hz, 1);
                completed = true;
            }
        }
        return any_active && completed;
    }

    /** @brief The table of measured points; check each one's `valid`. */
    [[nodiscard]] constexpr const damp::array<FrfPoint<T>, NFreq>& table() const { return table_; }

    /** @brief The same table, to change, such as in post-processing on a host. */
    [[nodiscard]] constexpr damp::array<FrfPoint<T>, NFreq>& table() { return table_; }

    /** @brief The point @p i of the table, i below size(). */
    [[nodiscard]] constexpr const FrfPoint<T>& point(size_t i) const { return table_[i]; }

    /** @brief Number of points in the table, NFreq. */
    [[nodiscard]] static constexpr size_t size() { return NFreq; }

    /** @brief Number of points measured so far. */
    [[nodiscard]] constexpr size_t valid_count() const {
        size_t n = 0;
        for (size_t i = 0; i < NFreq; ++i) {
            if (table_[i].valid) {
                ++n;
            }
        }
        return n;
    }

    /** @brief The sample rate [Hz]; 0 when it is not set. */
    [[nodiscard]] constexpr T sample_rate() const { return fs_; }

    /** @brief Sets the sample rate [Hz] for the points started or set from now on. */
    constexpr void set_sample_rate(T fs_hz) { fs_ = fs_hz; }

    /** @brief Clears the table and the bank, and stops a measurement in progress; the sample rate stays. */
    constexpr void reset() {
        sequential_active_ = false;
        blocks_done_ = 0;
        settle_left_ = 0;
        for (size_t i = 0; i < NFreq; ++i) {
            table_[i] = FrfPoint<T>{};
            bank_active_[i] = false;
            bank_[i] = detail::FrfLockIn<T>{};
        }
        lock_ = detail::FrfLockIn<T>{};
    }

private:
    [[nodiscard]] constexpr bool bin_ok(size_t index, T freq_hz, size_t block_size) const {
        return index < NFreq && damp::finite_positive(freq_hz) && damp::isfinite(fs_) && freq_hz < fs_ / T{2} && block_size > 0;
    }

    [[nodiscard]] constexpr T omega_of(T freq_hz) const { return (T{2} * damp::numbers::pi_v<T> * freq_hz) / fs_; }

    constexpr void accumulate_block(const detail::FrfLockIn<T>& b) {
        // S_yu += Y * conj(U) = (yr + j yi)(ur - j ui)
        syu_re_ += (b.y_re * b.u_re) + (b.y_im * b.u_im);
        syu_im_ += (b.y_im * b.u_re) - (b.y_re * b.u_im);
        suu_ += (b.u_re * b.u_re) + (b.u_im * b.u_im);
        syy_ += (b.y_re * b.y_re) + (b.y_im * b.y_im);
    }

    constexpr void finalize_point(size_t index, T freq_hz, size_t blocks) {
        FrfPoint<T> p{};
        p.freq_hz = freq_hz;
        // Exact-zero guards only: an absolute floor would depend on the units of u, y. A sample that was not
        // finite is still in the sums.
        const bool finite = damp::isfinite(syu_re_) && damp::isfinite(syu_im_) && damp::isfinite(suu_) && damp::isfinite(syy_);
        if (!finite || !(suu_ > T{0})) {
            p.valid = false;
            table_[index] = p;
            return;
        }
        const T gre = syu_re_ / suu_;
        const T gim = syu_im_ / suu_;
        p.magnitude = damp::hypot(gre, gim);
        p.phase_rad = damp::atan2(gim, gre);
        const T num = (syu_re_ * syu_re_) + (syu_im_ * syu_im_);
        const T den = suu_ * syy_;
        if (blocks >= 2 && den > T{0}) { // one block: γ² ≡ 1 by Cauchy–Schwarz, not a measurement
            T coh = num / den;
            if (coh < T{0}) {
                coh = T{0};
            }
            if (coh > T{1}) {
                coh = T{1};
            }
            p.coherence = coh;
        }
        p.valid = true;
        table_[index] = p;
    }

    T                               fs_{T{0}};
    damp::array<FrfPoint<T>, NFreq> table_{};

    // Sequential state
    detail::FrfLockIn<T> lock_{};
    T                    active_freq_{T{0}};
    T                    syu_re_{T{0}};
    T                    syu_im_{T{0}};
    T                    suu_{T{0}};
    T                    syy_{T{0}};
    size_t               active_index_{0};
    size_t               blocks_target_{1};
    size_t               blocks_done_{0};
    size_t               settle_left_{0};
    bool                 sequential_active_{false};

    // Parallel bank
    damp::array<detail::FrfLockIn<T>, NFreq> bank_{};
    damp::array<bool, NFreq>                 bank_active_{};
};

/** @brief Tells a peak of |G| (a resonance) from a valley (an anti-resonance). */
enum class FrfFeatureKind : uint8_t {
    Peak,  ///< Local maximum of |G|: a resonance
    Valley ///< Local minimum of |G|: an anti-resonance, or transmission zero
};

/**
 * @brief Holds one resonance or anti-resonance of a measured frequency response.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct ResonantMode {
    FrfFeatureKind kind{FrfFeatureKind::Peak}; ///< Peak or valley
    T              omega_n{T{0}};              ///< Frequency of the extremum [rad/s], one of the table's
    T              frequency_hz{T{0}};         ///< The same frequency [Hz]
    T              zeta{T{0}};                 ///< Damping ratio ζ from the bandwidth, from 0 to 1; 0 when it is not estimated
    T              peak_gain{T{0}};            ///< |G| there
    bool           valid{false};               ///< True for an extremum found

    /** @brief The same mode in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ResonantMode<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Sets which peaks and valleys the extraction keeps from a measured frequency response.
 *
 * Without it every local extremum whose bandwidth the table shows is kept. On a noisy table, raise
 * `min_prominence` or, for points measured over two blocks or more, `min_coherence`.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct ModeExtractorConfig {
    T    min_peak_gain{T{0}};      ///< Smallest |G| of a peak that is kept (default 0)
    T    max_valley_gain{T{0}};    ///< Largest |G| of a valley that is kept; 0 (default) is no limit
    T    min_prominence{T{0}};     ///< Least difference in |G| between an extremum and each of its two neighbors (default 0)
    T    min_coherence{T{0}};      ///< Least coherence γ² of an extremum and of its two neighbors, up to 1; 0 (default) does not check it
    bool require_valid_zeta{true}; ///< Whether an extremum whose bandwidth the table does not show is dropped (default true); false keeps it, with ζ = 0
};

/**
 * @brief The peaks or the valleys of a measured frequency response, at most MaxModes of them.
 *
 * @tparam MaxModes Capacity of the list
 * @tparam T        Scalar type
 */
template<size_t MaxModes, typename T = float>
struct [[nodiscard]] ModeExtractorResult {
    damp::array<ResonantMode<T>, MaxModes> modes{};        ///< The modes found, the first count entries: peaks from the highest |G| down, valleys from the lowest up
    size_t                                 count{0};       ///< Number of modes found, at most MaxModes
    bool                                   success{false}; ///< True when at least one mode was found

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same modes in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ModeExtractorResult<MaxModes, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief The peaks and the valleys of a measured frequency response.
 *
 * @tparam MaxPeaks   Capacity for the resonances
 * @tparam MaxValleys Capacity for the anti-resonances
 * @tparam T          Scalar type
 */
template<size_t MaxPeaks, size_t MaxValleys, typename T = float>
struct [[nodiscard]] FrfFeatureResult {
    damp::array<ResonantMode<T>, MaxPeaks>   peaks{};         ///< The resonances found, from the highest |G| down
    damp::array<ResonantMode<T>, MaxValleys> valleys{};       ///< The anti-resonances found, from the lowest |G| up
    size_t                                   peak_count{0};   ///< Number of resonances found, at most MaxPeaks
    size_t                                   valley_count{0}; ///< Number of anti-resonances found, at most MaxValleys
    bool                                     success{false};  ///< True when at least one of either was found

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same features in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FrfFeatureResult<MaxPeaks, MaxValleys, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief The stability margins of a measured open loop.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct FrfMargins {
    T    phase_margin_deg{T{0}};   ///< Phase margin at the gain crossover [deg], from −180 to 180; negative on an unstable closed loop
    T    gain_crossover_hz{T{0}};  ///< Frequency where |L| falls through 1 [Hz]
    T    gain_margin_db{T{0}};     ///< Gain margin at the phase crossover [dB]; positive when |L| is below 1 there
    T    phase_crossover_hz{T{0}}; ///< Frequency where the phase crosses −180° [Hz]
    bool has_phase_margin{false};  ///< True when the table holds a gain crossover
    bool has_gain_margin{false};   ///< True when the table holds a phase crossover
    bool success{false};           ///< True when at least one margin was found

    /** @brief The same margins in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FrfMargins<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace design {
namespace detail {

template<size_t NFreq, typename T>
[[nodiscard]] constexpr bool point_ok(
    const damp::array<FrfPoint<T>, NFreq>& table, size_t i, const ModeExtractorConfig<T>& cfg
) {
    const auto& p = table[i];
    if (!p.valid || !(p.freq_hz > T{0})) {
        return false;
    }
    if (cfg.min_coherence > T{0} && p.coherence < cfg.min_coherence) {
        return false;
    }
    return true;
}

template<size_t N, typename T>
constexpr void sort_by_gain_desc(damp::array<ResonantMode<T>, N>& c, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        size_t best = i;
        for (size_t j = i + 1; j < n; ++j) {
            if (c[j].peak_gain > c[best].peak_gain) {
                best = j;
            }
        }
        if (best != i) {
            const ResonantMode<T> tmp = c[i];
            c[i] = c[best];
            c[best] = tmp;
        }
    }
}

template<size_t N, typename T>
constexpr void sort_by_gain_asc(damp::array<ResonantMode<T>, N>& c, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        size_t best = i;
        for (size_t j = i + 1; j < n; ++j) {
            if (c[j].peak_gain < c[best].peak_gain) {
                best = j;
            }
        }
        if (best != i) {
            const ResonantMode<T> tmp = c[i];
            c[i] = c[best];
            c[best] = tmp;
        }
    }
}

/** @brief Half-power (peaks) or double-power (valleys) bandwidth → ζ. */
template<size_t NFreq, typename T>
[[nodiscard]] constexpr ResonantMode<T> finish_extremum(
    const damp::array<FrfPoint<T>, NFreq>& table,
    size_t                                 i,
    FrfFeatureKind                         kind,
    const ModeExtractorConfig<T>&          cfg
) {
    ResonantMode<T> mode{};
    const auto&     p = table[i];
    mode.kind = kind;
    mode.frequency_hz = p.freq_hz;
    mode.omega_n = T{2} * damp::numbers::pi_v<T> * p.freq_hz;
    mode.peak_gain = p.magnitude;

    // Peaks: −3 dB level = mag/√2. Valleys: +3 dB level = mag·√2.
    const T level = (kind == FrfFeatureKind::Peak)
                      ? (p.magnitude * (T{1} / damp::numbers::sqrt2_v<T>))
                      : (p.magnitude * damp::numbers::sqrt2_v<T>);

    bool found_lo = false;
    T    f_lo = p.freq_hz;
    for (size_t j = i; j > 0; --j) {
        const auto& a = table[j - 1];
        const auto& b = table[j];
        if (!a.valid || !b.valid) {
            break;
        }
        const bool cross = (kind == FrfFeatureKind::Peak)
                             ? (a.magnitude <= level && b.magnitude >= level)
                             : (a.magnitude >= level && b.magnitude <= level);
        if (cross) {
            const T denom = b.magnitude - a.magnitude;
            const T t = (denom != T{0}) ? ((level - a.magnitude) / denom) : T{0};
            f_lo = a.freq_hz + t * (b.freq_hz - a.freq_hz);
            found_lo = true;
            break;
        }
    }

    bool found_hi = false;
    T    f_hi = p.freq_hz;
    for (size_t j = i; j + 1 < NFreq; ++j) {
        const auto& a = table[j];
        const auto& b = table[j + 1];
        if (!a.valid || !b.valid) {
            break;
        }
        const bool cross = (kind == FrfFeatureKind::Peak)
                             ? (a.magnitude >= level && b.magnitude <= level)
                             : (a.magnitude <= level && b.magnitude >= level);
        if (cross) {
            const T denom = b.magnitude - a.magnitude;
            const T t = (denom != T{0}) ? ((level - a.magnitude) / denom) : T{0};
            f_hi = a.freq_hz + t * (b.freq_hz - a.freq_hz);
            found_hi = true;
            break;
        }
    }

    if (found_lo && found_hi && f_hi > f_lo) {
        mode.zeta = (f_hi - f_lo) / (T{2} * p.freq_hz);
        if (mode.zeta < T{0}) {
            mode.zeta = T{0};
        }
        if (mode.zeta > T{1}) {
            mode.zeta = T{1};
        }
        mode.valid = true;
    } else if (!cfg.require_valid_zeta) {
        mode.zeta = T{0};
        mode.valid = true;
    }
    return mode;
}

template<size_t NFreq, size_t MaxModes, typename T>
[[nodiscard]] constexpr ModeExtractorResult<MaxModes, T> extract_extrema(
    const damp::array<FrfPoint<T>, NFreq>& table,
    const ModeExtractorConfig<T>&          cfg,
    FrfFeatureKind                         kind
) {
    ModeExtractorResult<MaxModes, T> result{};
    if constexpr (NFreq < 3 || MaxModes == 0) {
        return result;
    }

    damp::array<ResonantMode<T>, NFreq> candidates{};
    size_t                              n_cand = 0;

    for (size_t i = 1; i + 1 < NFreq; ++i) {
        if (!point_ok(table, i, cfg) || !point_ok(table, i - 1, cfg) || !point_ok(table, i + 1, cfg)) {
            continue;
        }
        const auto& p = table[i];
        const auto& pl = table[i - 1];
        const auto& pr = table[i + 1];

        if (kind == FrfFeatureKind::Peak) {
            if (p.magnitude < cfg.min_peak_gain) {
                continue;
            }
            if (!(p.magnitude > pl.magnitude && p.magnitude >= pr.magnitude)) {
                continue;
            }
            if ((p.magnitude - pl.magnitude) < cfg.min_prominence
                || (p.magnitude - pr.magnitude) < cfg.min_prominence) {
                continue;
            }
        } else {
            if (cfg.max_valley_gain > T{0} && p.magnitude > cfg.max_valley_gain) {
                continue;
            }
            if (!(p.magnitude < pl.magnitude && p.magnitude <= pr.magnitude)) {
                continue;
            }
            if ((pl.magnitude - p.magnitude) < cfg.min_prominence
                || (pr.magnitude - p.magnitude) < cfg.min_prominence) {
                continue;
            }
        }

        const auto mode = finish_extremum(table, i, kind, cfg);
        if (!mode.valid) {
            continue;
        }
        if (n_cand < NFreq) {
            candidates[n_cand++] = mode;
        }
    }

    if (kind == FrfFeatureKind::Peak) {
        sort_by_gain_desc(candidates, n_cand);
    } else {
        sort_by_gain_asc(candidates, n_cand); // deepest valleys first
    }

    const size_t take = (n_cand < MaxModes) ? n_cand : MaxModes;
    for (size_t i = 0; i < take; ++i) {
        result.modes[i] = candidates[i];
    }
    result.count = take;
    result.success = take > 0;
    return result;
}

} // namespace detail

/**
 * @brief Finds at most MaxModes local maxima of |G| in the table, the highest first.
 *
 * Extracts the resonances of a measured frequency response, with the frequency, the damping ratio, and
 * the gain of each. Use them to place a `design::notch`, for example. The table is the one a
 * `FrequencyResponseEstimator` measured, its frequencies in ascending order.
 *
 * @code
 * // frf is a FrequencyResponseEstimator<41> whose table is measured
 * const auto modes = design::extract_modes<41, 2>(frf.table(), {.min_prominence = 0.1f}); // at most 2 of 41 points
 * // if (modes.success): modes.modes[0].frequency_hz, .zeta and .peak_gain are the strongest resonance's
 * @endcode
 *
 * A resonance is a point whose |G| is above its left neighbor's and not below its right one's. Its
 * frequency is the point's own, so space the table's points closely around a resonance.
 *
 * @tparam NFreq    Number of points in the table, given before MaxModes
 * @tparam MaxModes Most resonances to keep. The call gives the table's length first: `extract_modes<NFreq, MaxModes>(table)`.
 * @tparam T        Scalar type
 * @param table The measured points, in ascending order of frequency, at least 3.
 * @param cfg   Which peaks are kept; left out, every one whose bandwidth the table shows.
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
template<size_t NFreq, size_t MaxModes, typename T = float>
[[nodiscard]] constexpr ModeExtractorResult<MaxModes, T> extract_modes(
    const damp::array<FrfPoint<T>, NFreq>& table,
    const ModeExtractorConfig<T>&          cfg = {}
) {
    return detail::extract_extrema<NFreq, MaxModes, T>(table, cfg, FrfFeatureKind::Peak);
}

/**
 * @brief Finds at most MaxModes local minima of |G| in the table, the deepest first.
 *
 * Extracts the anti-resonances of a measured frequency response, with the frequency, the damping ratio
 *, and the gain of each. Use them to place the zeros of a two-mass model, or a `design::peaking` filter,
 * for example. The table is the one a `FrequencyResponseEstimator` measured, its frequencies in
 * ascending order.
 *
 * @code
 * // frf is a FrequencyResponseEstimator<41> whose table is measured
 * const auto valleys = design::extract_valleys<41, 2>(frf.table(), {.max_valley_gain = 0.2f}); // at most 2 of 41 points
 * // if (valleys.success): valleys.modes[0].frequency_hz, .zeta and .peak_gain are the deepest one's
 * @endcode
 *
 * An anti-resonance is a point whose |G| is below its left neighbor's and not above its right one's. Its
 * frequency is the point's own, so space the table's points closely around it.
 *
 * @tparam NFreq    Number of points in the table, given before MaxModes
 * @tparam MaxModes Most anti-resonances to keep. The call gives the table's length first: `extract_valleys<NFreq, MaxModes>(table)`.
 * @tparam T        Scalar type
 * @param table The measured points, in ascending order of frequency, at least 3.
 * @param cfg   Which valleys are kept; left out, every one whose bandwidth the table shows.
 * @return The anti-resonances (@ref ModeExtractorResult), the lowest |G| first. `success` is false when there is none.
 *
 * @par Algorithm
 * The damping ratio comes from the double-power bandwidth,
 * @f$\zeta \approx \Delta f / (2 f_n)@f$, with @f$\Delta f@f$ the width of the valley where
 * @f$|G| = \sqrt{2}\,|G|_{min}@f$, interpolated linearly between the points.
 */
template<size_t NFreq, size_t MaxModes, typename T = float>
[[nodiscard]] constexpr ModeExtractorResult<MaxModes, T> extract_valleys(
    const damp::array<FrfPoint<T>, NFreq>& table,
    const ModeExtractorConfig<T>&          cfg = {}
) {
    return detail::extract_extrema<NFreq, MaxModes, T>(table, cfg, FrfFeatureKind::Valley);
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
 * const auto features = design::extract_frf_features<41, 2, 2>(frf.table());
 * // features.peaks[i] for i < features.peak_count, features.valleys[i] for i < features.valley_count
 * @endcode
 *
 * @tparam NFreq      Number of points in the table, given first
 * @tparam MaxPeaks   Most resonances to keep. The call gives the table's length first: `extract_frf_features<NFreq, MaxPeaks, MaxValleys>(table)`.
 * @tparam MaxValleys Most anti-resonances to keep
 * @tparam T          Scalar type
 * @param table The measured points, in ascending order of frequency, at least 3.
 * @param cfg   Which peaks and valleys are kept; left out, every one whose bandwidth the table shows.
 * @return Both lists (@ref FrfFeatureResult). `success` is false when both are empty.
 */
template<size_t NFreq, size_t MaxPeaks, size_t MaxValleys, typename T = float>
[[nodiscard]] constexpr FrfFeatureResult<MaxPeaks, MaxValleys, T> extract_frf_features(
    const damp::array<FrfPoint<T>, NFreq>& table,
    const ModeExtractorConfig<T>&          cfg = {}
) {
    FrfFeatureResult<MaxPeaks, MaxValleys, T> out{};
    const auto                                peaks = extract_modes<NFreq, MaxPeaks, T>(table, cfg);
    const auto                                valleys = extract_valleys<NFreq, MaxValleys, T>(table, cfg);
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
 * open loop L, the controller times the plant. A table of the plant alone gives the margins of unity
 * feedback around it.
 *
 * @code
 * // frf is a FrequencyResponseEstimator<41> whose table holds the open loop
 * const auto margins = design::margins_from_frf(frf.table());
 * // if (margins.has_phase_margin): margins.phase_margin_deg, at margins.gain_crossover_hz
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
 * @return The margins found (@ref FrfMargins). `success` is false when the table holds neither crossover.
 *
 * @par Algorithm
 * The gain crossover is where @f$|L|@f$ falls through 1, and the phase margin is
 * @f$180^\circ + \angle L@f$ there. The phase crossover is where @f$\angle L@f$ crosses
 * @f$-180^\circ@f$, and the gain margin is @f$-20\log_{10}|L|@f$ there. Both are interpolated linearly
 * between two points.
 */
template<size_t NFreq, typename T = float>
[[nodiscard]] constexpr FrfMargins<T> margins_from_frf(const damp::array<FrfPoint<T>, NFreq>& table) {
    FrfMargins<T> m{};
    if constexpr (NFreq < 2) {
        return m;
    }

    const T pi = damp::numbers::pi_v<T>;
    // Linear interpolation parameter of `level` between a and b (a ≠ b by the crossing test).
    const auto lerp_t = [](T a, T b, T level) { return (b != a) ? ((level - a) / (b - a)) : T{0}; };

    // Unwrapped phase of the previous valid bin; atan2-wrapped measurements jump
    // ±2π near −180°, exactly where the phase crossover sits.
    T ph_a = T{0};
    for (size_t i = 1; i < NFreq; ++i) {
        const auto& a = table[i - 1];
        const auto& b = table[i];
        if (!a.valid || !b.valid) {
            continue;
        }
        if (i == 1 || !table[i - 2].valid) {
            ph_a = a.phase_rad;
        }
        const T ph_b = ph_a + damp::wrap_pi(b.phase_rad - a.phase_rad);

        // Gain crossover: |G| from ≥1 to <1
        if (!m.has_phase_margin && a.magnitude >= T{1} && b.magnitude < T{1}) {
            const T t = lerp_t(a.magnitude, b.magnitude, T{1});
            const T ph = damp::wrap_pi(ph_a + t * (ph_b - ph_a));
            m.gain_crossover_hz = a.freq_hz + t * (b.freq_hz - a.freq_hz);
            // 180° + ∠L folded into (−180°, 180°] (wrap_pi folds into [−π, π), hence the negations).
            m.phase_margin_deg = -(T{180} / pi) * damp::wrap_pi(-(pi + ph));
            m.has_phase_margin = true;
        }

        // Phase crossover: unwrapped phase crosses −π (modulo 2π) between a and b.
        if (!m.has_gain_margin) {
            // Shift both so a lies in (−π, π]: the step (< π) can then only
            // cross −π going down or +π (≡ −π) going up.
            const T    shift = ph_a - damp::wrap_pi(ph_a);
            const T    pa = ph_a - shift;
            const T    pb = ph_b - shift;
            const bool down = (pb <= -pi);
            const bool up = (pa < pi && pb >= pi);
            if (down || up) {
                const T t = lerp_t(pa, pb, down ? -pi : pi);
                const T mag = a.magnitude + t * (b.magnitude - a.magnitude);
                m.phase_crossover_hz = a.freq_hz + t * (b.freq_hz - a.freq_hz);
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
