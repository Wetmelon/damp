// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/identification/frequency_response.hpp"

/**
 * @file frequency_response_design.hpp
 * @brief The design behind design::frequency_response_estimator and design::extract_modes: a
 *        multi-sine's common period, and the extrema of a measured |G| with their damping ratios
 */

#include "damp/backend.hpp"
#include "damp/identification/excitation/multi_sine.hpp"
#include "damp/identification/frequency_response_types.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace design {
namespace detail {

/**
 * @brief Whether @p n samples hold a whole number of periods, one or more, of a tone of @p x cycles
 *        a sample (0 < x < 1/2), to 16 ulps of the cycles
 */
template<typename T>
[[nodiscard]] constexpr bool whole_periods(T x, size_t n) {
    const T cycles = x * static_cast<T>(n);
    const T off = cycles - static_cast<T>(static_cast<size_t>(cycles + T{0.5})); // from the nearest whole cycle; cycles < n/2, in range
    const T tol = T{16} * damp::numeric_limits<T>::epsilon();
    return off <= tol * cycles && -off <= tol * cycles && cycles >= T{1} - tol;
}

/**
 * @brief A multi-sine's block, the fewest samples, up to 2¹⁶, that hold whole periods of every tone
 *        (whole_periods), each below the Nyquist frequency; nullopt when none does
 *
 * The search screens each count with the lowest tone, whose whole periods are the sparsest, its test
 * written out in the loop, and tests the other tones only where it holds. A count takes a few
 * statements, so a refusal, which tests every count, stays well inside Clang's budget of 2²⁰ steps
 * for a constant expression, where a test of every tone through a call took more.
 */
template<size_t NTones, typename T>
[[nodiscard]] constexpr damp::optional<size_t> common_period_samples(const MultiSineSpec<NTones, T>& tones, T Ts) {
    constexpr size_t kMaxSamples = size_t{1} << 16U;
    size_t           low = 0;
    for (size_t i = 1; i < NTones; ++i) {
        low = (tones.tones[i].frequency < tones.tones[low].frequency) ? i : low;
    }
    const T x = tones.tones[low].frequency * Ts;
    const T tol = T{16} * damp::numeric_limits<T>::epsilon();
    for (size_t n = 1; n <= kMaxSamples; ++n) {
        const T cycles = x * static_cast<T>(n); // whole_periods(x, n), each tone tested once a count
        const T off = cycles - static_cast<T>(static_cast<size_t>(cycles + T{0.5}));
        if (off <= tol * cycles && -off <= tol * cycles && cycles >= T{1} - tol) {
            bool whole = true;
            for (size_t i = 0; i < NTones && whole; ++i) {
                whole = i == low || whole_periods(tones.tones[i].frequency * Ts, n);
            }
            if (whole) {
                return n;
            }
        }
    }
    return damp::nullopt;
}

/** @brief Whether point @p i of the table is usable: measured, at a frequency finite and > 0, and as coherent as @p spec asks. */
template<size_t NFreq, typename T>
[[nodiscard]] constexpr bool point_ok(
    const damp::array<FrfPoint<T>, NFreq>& table, size_t i, const ModeExtractorSpec<T>& spec
) {
    const auto& p = table[i];
    if (!p.valid || !damp::finite_positive(p.frequency)) {
        return false;
    }
    if (spec.min_coherence > T{0} && p.coherence < spec.min_coherence) {
        return false;
    }
    return true;
}

template<size_t N, typename T>
constexpr void sort_by_gain_desc(damp::array<ResonantMode<T>, N>& c, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        size_t best = i;
        for (size_t j = i + 1; j < n; ++j) {
            if (c[j].gain > c[best].gain) {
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
            if (c[j].gain < c[best].gain) {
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

/**
 * @brief Whether point @p i, between two usable neighbours, is a peak (or a valley) whose gain and prominence
 *        pass @p spec
 */
template<size_t NFreq, typename T>
[[nodiscard]] constexpr bool is_extremum(
    const damp::array<FrfPoint<T>, NFreq>& table,
    size_t                                 i,
    const ModeExtractorSpec<T>&            spec,
    FrfFeatureKind                         kind
) {
    const auto& p = table[i];
    const auto& pl = table[i - 1];
    const auto& pr = table[i + 1];
    if (kind == FrfFeatureKind::Peak) {
        if (p.magnitude < spec.min_peak_gain) {
            return false;
        }
        if (!(p.magnitude > pl.magnitude && p.magnitude >= pr.magnitude)) {
            return false;
        }
        return !((p.magnitude - pl.magnitude) < spec.min_prominence || (p.magnitude - pr.magnitude) < spec.min_prominence);
    }
    if (spec.max_valley_gain > T{0} && p.magnitude > spec.max_valley_gain) {
        return false;
    }
    if (!(p.magnitude < pl.magnitude && p.magnitude <= pr.magnitude)) {
        return false;
    }
    return !((pl.magnitude - p.magnitude) < spec.min_prominence || (pr.magnitude - p.magnitude) < spec.min_prominence);
}

/**
 * @brief The frequency where |G| crosses @p level between the neighbours @p a and @p b, interpolated
 *        linearly, or none: rising from a to b when @p rising, falling otherwise
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> level_crossing(const FrfPoint<T>& a, const FrfPoint<T>& b, T level, bool rising) {
    const bool cross = rising ? (a.magnitude <= level && b.magnitude >= level) : (a.magnitude >= level && b.magnitude <= level);
    if (!cross) {
        return damp::nullopt;
    }
    const T denom = b.magnitude - a.magnitude;
    const T t = (denom != T{0}) ? ((level - a.magnitude) / denom) : T{0};
    return damp::optional<T>{a.frequency + t * (b.frequency - a.frequency)};
}

/** @brief Half-power (peaks) or double-power (valleys) bandwidth → ζ. */
template<size_t NFreq, typename T>
[[nodiscard]] constexpr ResonantMode<T> finish_extremum(
    const damp::array<FrfPoint<T>, NFreq>& table,
    size_t                                 i,
    FrfFeatureKind                         kind,
    const ModeExtractorSpec<T>&            spec
) {
    ResonantMode<T> mode{};
    const auto&     p = table[i];
    mode.kind = kind;
    mode.frequency = p.frequency;
    mode.omega_n = T{2} * damp::numbers::pi_v<T> * p.frequency;
    mode.gain = p.magnitude;

    // Peaks: −3 dB level = mag/√2. Valleys: +3 dB level = mag·√2.
    const bool peak = (kind == FrfFeatureKind::Peak);
    const T    level = peak ? (p.magnitude * (T{1} / damp::numbers::sqrt2_v<T>)) : (p.magnitude * damp::numbers::sqrt2_v<T>);

    // The level's crossings nearest the extremum, below it and above it: |G| rises through the level below a
    // peak and falls through it above, and the reverse about a valley.
    damp::optional<T> f_lo{};
    for (size_t j = i; j > 0 && !f_lo; --j) {
        if (!table[j - 1].valid || !table[j].valid) {
            break;
        }
        f_lo = level_crossing(table[j - 1], table[j], level, peak);
    }
    damp::optional<T> f_hi{};
    for (size_t j = i; j + 1 < NFreq && !f_hi; ++j) {
        if (!table[j].valid || !table[j + 1].valid) {
            break;
        }
        f_hi = level_crossing(table[j], table[j + 1], level, !peak);
    }

    if (f_lo && f_hi && *f_hi > *f_lo) {
        mode.damping_ratio = (*f_hi - *f_lo) / (T{2} * p.frequency);
        if (mode.damping_ratio < T{0}) {
            mode.damping_ratio = T{0};
        }
        if (mode.damping_ratio > T{1}) {
            mode.damping_ratio = T{1};
        }
        mode.valid = true;
    } else if (!spec.require_damping_ratio) {
        mode.damping_ratio = T{0};
        mode.valid = true;
    }
    return mode;
}

template<size_t NFreq, size_t MaxModes, typename T>
constexpr ModeExtractorResult<MaxModes, T> extract_extrema(
    const damp::array<FrfPoint<T>, NFreq>& table,
    const ModeExtractorSpec<T>&            spec,
    FrfFeatureKind                         kind
) {
    ModeExtractorResult<MaxModes, T> result{};
    if constexpr (NFreq < 3 || MaxModes == 0) {
        return result;
    }

    damp::array<ResonantMode<T>, NFreq> candidates{};
    size_t                              n_cand = 0;

    for (size_t i = 1; i + 1 < NFreq; ++i) {
        if (!point_ok(table, i, spec) || !point_ok(table, i - 1, spec) || !point_ok(table, i + 1, spec)) {
            continue;
        }
        if (!is_extremum(table, i, spec, kind)) {
            continue;
        }
        const auto mode = finish_extremum(table, i, kind, spec);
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
} // namespace design
} // namespace damp
