// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/identification/frequency_response.hpp"

/**
 * @file frequency_response_types.hpp
 * @brief Defines the types of a measured frequency response: its points (FrfPoint) and its
 *        estimator's design (FrequencyResponseEstimatorResult), then what is read from it, the
 *        resonances (ResonantMode, ModeExtractorSpec, ModeExtractorResult, and FrfFeatureResult)
 *        and the margins (FrfMargins).
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"

namespace damp {

/**
 * @brief Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct FrfPoint {
    T    frequency{T{0}}; ///< Frequency [Hz]
    T    magnitude{T{0}}; ///< |G(jω)| [units of y per unit of u]
    T    phase{T{0}};     ///< arg(G) [deg], from −180 to 180
    T    coherence{T{0}}; ///< Coherence γ², from 0 to 1; 0 is also a point measured over one block, which shows none
    bool valid{false};    ///< True once the point is measured: false until then, when the input had no power at f, and when a sample was not finite

    /** @brief Returns the same point in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FrfPoint<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace design {

/**
 * @struct FrequencyResponseEstimatorResult
 * @brief Holds a frequency-response estimator's design: its frequencies, the samples of each point, its period, and whether and why it failed.
 *
 * @tparam NFreq Number of points
 * @tparam T     Scalar type
 */
template<size_t NFreq, typename T = double>
struct [[nodiscard]] FrequencyResponseEstimatorResult {
    damp::array<T, NFreq>      frequencies{};                           ///< The points' frequencies, in the order of the table [Hz]
    damp::array<size_t, NFreq> settle_samples{};                        ///< Samples discarded at each frequency before its first block; 0 on a bank
    damp::array<size_t, NFreq> block_samples{};                         ///< Samples in each block of each frequency
    size_t                     blocks{1};                               ///< Blocks averaged at each frequency; 1 on a bank, whose every block is a measurement of its own
    bool                       bank{false};                             ///< True to measure every point at once, from a multi-sine; false to measure one after another, from a stepped sine
    bool                       success{false};                          ///< True when status == DesignStatus::ok
    T                          Ts{0};                                   ///< Sample period of push() [s]
    DesignStatus               status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr FrequencyResponseEstimatorResult<NFreq, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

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
    T              omega_n{T{0}};              ///< Natural frequency of the extremum [rad/s], one of the table's
    T              frequency{T{0}};            ///< The same frequency [Hz]
    T              damping_ratio{T{0}};        ///< Damping ratio ζ from the bandwidth, from 0 to 1; 0 when it is not estimated
    T              gain{T{0}};                 ///< |G| there: the peak's height or the valley's depth
    bool           valid{false};               ///< True for an extremum found

    /** @brief Returns the same mode in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ResonantMode<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace design {

/**
 * @brief Sets which peaks and valleys the extraction keeps from a measured frequency response.
 *
 * Without it every local extremum whose bandwidth the table shows is kept. On a noisy table, raise
 * `min_prominence` or, for points measured over two blocks or more, `min_coherence`.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct ModeExtractorSpec {
    T    min_peak_gain{T{0}};         ///< Smallest |G| of a peak that is kept (default 0)
    T    max_valley_gain{T{0}};       ///< Largest |G| of a valley that is kept; 0 (default) is no limit
    T    min_prominence{T{0}};        ///< Least difference in |G| between an extremum and each of its two neighbors (default 0)
    T    min_coherence{T{0}};         ///< Least coherence γ² of an extremum and of its two neighbors, up to 1; 0 (default) does not check it
    bool require_damping_ratio{true}; ///< Whether an extremum whose bandwidth the table does not show is dropped (default true); false keeps it, with ζ = 0
};

/**
 * @brief Holds the peaks or the valleys of a measured frequency response, at most MaxModes of them.
 *
 * @tparam MaxModes Capacity of the list
 * @tparam T        Scalar type
 */
template<size_t MaxModes, typename T = float>
struct [[nodiscard]] ModeExtractorResult {
    damp::array<ResonantMode<T>, MaxModes> modes{};        ///< The modes found, the first count entries: peaks from the highest |G| down, valleys from the lowest up
    size_t                                 count{0};       ///< Number of modes found, at most MaxModes
    bool                                   success{false}; ///< True when at least one mode was found

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same modes in another scalar. */
    template<typename U>
    constexpr ModeExtractorResult<MaxModes, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds the peaks and the valleys of a measured frequency response.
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

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same features in another scalar. */
    template<typename U>
    constexpr FrfFeatureResult<MaxPeaks, MaxValleys, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

/**
 * @brief Holds the stability margins of a measured open loop.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct FrfMargins {
    T    phase_margin{T{0}};              ///< Phase margin at the gain crossover [deg], from −180 to 180; negative on an unstable closed loop
    T    gain_crossover_frequency{T{0}};  ///< Frequency where |L| falls through 1 [Hz]
    T    gain_margin_db{T{0}};            ///< Gain margin at the phase crossover [dB]; positive when |L| is below 1 there
    T    phase_crossover_frequency{T{0}}; ///< Frequency where the phase crosses −180° [Hz]
    bool has_phase_margin{false};         ///< True when the table holds a gain crossover
    bool has_gain_margin{false};          ///< True when the table holds a phase crossover
    bool success{false};                  ///< True when at least one margin was found

    /** @brief Returns the same margins in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FrfMargins<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp
