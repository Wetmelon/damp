// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file frequency.hpp
 * @brief Computes frequency responses and margins: Bode, Nyquist, Nichols, singular values, loop metrics, and Middlebrook's impedance test.
 *
 * Use these to check a loop before it runs: how much gain and phase it can lose before it
 * oscillates, how much it amplifies a disturbance, and where its bandwidth is. Each call takes a
 * model, a `StateSpace` or a `TransferFunction`, and a grid of frequencies in rad/s, such as
 * `analysis::geomspace(0.01, 100.0, 500)`. A model with a sample time is evaluated on the unit
 * circle, @f$ z = e^{j\omega T_s} @f$, so a law's sampled loop is analyzed as the firmware runs it.
 * Which call for which question:
 * - the margins of a loop L, broken at the plant's input and closed under negative feedback:
 *   `analysis::loop_metrics(L, w)` gives the gain and phase margins, the bandwidth, and the peak
 *   sensitivity in one result, and `analysis::loop_response(L, w)` keeps the curves of L, S, and T;
 * - the curves alone, to plot or to read a number off: `analysis::bode`, `analysis::nyquist`, and
 *   `analysis::nichols`;
 * - gain and phase that vary at once: `analysis::disk_margin`, and for a MIMO loop
 *   `analysis::loop_at_a_time_disk_margin`;
 * - the closed-loop maps of a plant and its controller, the load and noise responses included:
 *   `analysis::gang_of_four`, and their peaks with `analysis::norm_hinf`;
 * - a MIMO model's gain over frequency: `analysis::sigma`, its singular values;
 * - a source and a load that are stable apart but may not be together, such as an input filter
 *   ahead of a converter: `analysis::impedance`, then `analysis::middlebrook`;
 * - the poles, their damping, and how they move with a gain: `analysis::damp`, `analysis::pzmap`,
 *   and `analysis::rlocus`.
 *
 * @par Example
 * @code
 * // The loop L(s) = 4/(s + 1)³, broken at the plant's input: a gain of 4 on three lags
 * constexpr TransferFunction L{.num = {4.0}, .den = {1.0, 3.0, 3.0, 1.0}};
 * const auto w = analysis::geomspace(0.01, 100.0, 500); // [rad/s]
 *
 * const auto m = analysis::loop_metrics(L, w);
 * // m.gain_margin is {6 dB, at 1.73 rad/s}, m.phase_margin {27°, at 1.23 rad/s}
 *
 * const auto curves = analysis::bode(L, w);                      // to plot: curves.points[k].magnitude_db
 * const auto disk = analysis::disk_margin(*L.to_state_space()); // gain and phase varying at once
 * // disk.gain_low to disk.gain_high is 0.68 to 1.47, with ±21° of phase
 * @endcode
 *
 * These run on the host: `#include <damp/workbench.hpp>`. They return `std::vector`s and never go
 * in firmware. A frequency that sits on a pole on the imaginary axis, or on the unit circle, is
 * skipped, so a result may hold fewer points than the grid. Where the loop crosses 0 dB or −180°
 * more than once, the margins are those of the crossing nearest to instability. They are read off
 * the grid between samples, so give the grid a few hundred points over the decades around the
 * crossover; `analysis::norm_hinf` and `analysis::disk_margin` need no grid.
 */

#include <cstddef>
#include <limits>
#include <vector>

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"


namespace damp {
namespace analysis {

// ============================================================================
// Frequency Response Data
// ============================================================================

/**
 * @brief Holds a model's response at one frequency, its magnitude and phase.
 */
template<typename T = double>
struct FrequencyPoint {
    T omega{};        ///< Frequency (rad/s)
    T magnitude{};    ///< Magnitude (absolute)
    T magnitude_db{}; ///< Magnitude (dB)
    T phase_deg{};    ///< Phase (degrees)
};

/**
 * @brief Holds a SISO model's Bode data, its magnitude and phase at each frequency, and reads its margins and bandwidth.
 *
 * The margins read the phase unwrapped, so a phase that passes −180° more than once is handled.
 */
template<typename T = double>
struct BodeResult; // incomplete: needed for unwrapped-margin free-function protos

template<typename T>
[[nodiscard]] constexpr damp::optional<damp::pair<T, T>> phase_margin_unwrapped(const BodeResult<T>& result);
template<typename T>
[[nodiscard]] constexpr damp::optional<damp::pair<T, T>> gain_margin_unwrapped(const BodeResult<T>& result);

template<typename T>
struct [[nodiscard]] BodeResult {
    std::vector<FrequencyPoint<T>> points; ///< Frequency response data points

    /**
     * @brief Returns the gain margin: how far the gain is below 0 dB where the phase crosses −180°.
     *
     * The gain margin is 1/|G(jω)| at the frequency where the phase crosses −180°.
     * Positive values indicate stability. Uses the unwrapped phase trajectory
     * (same as @ref gain_margin_unwrapped) so multi-wrap Bode data is handled
     * correctly. With several phase crossovers, the one with the smallest |GM_dB|.
     *
     * @return {the gain margin [dB], the phase crossover [rad/s]}, or empty without a −180° crossing
     */
    [[nodiscard]] constexpr damp::optional<damp::pair<T, T>> gain_margin() const {
        return gain_margin_unwrapped(*this);
    }

    /**
     * @brief Returns the phase margin: how far the phase is above −180° where the gain crosses 0 dB.
     *
     * The phase margin is 180° + phase(G(jω)) at the frequency where |G(jω)| = 1 (0 dB).
     * Positive values indicate stability. Uses the unwrapped phase trajectory
     * (same as @ref phase_margin_unwrapped) so multi-wrap Bode data is handled
     * correctly; the result is mapped to (-180, 180]. With several gain crossovers,
     * the one with the smallest |PM|.
     *
     * @return {the phase margin [deg], the gain crossover [rad/s]}, or empty without a 0 dB crossing
     */
    [[nodiscard]] constexpr damp::optional<damp::pair<T, T>> phase_margin() const {
        return phase_margin_unwrapped(*this);
    }

    /**
     * @brief Returns the −3 dB bandwidth, the first frequency where the gain is 3 dB below its low-frequency value.
     *
     * The first frequency at which the magnitude drops 3 dB below its value at the
     * first (lowest-frequency) sample, taken as the DC gain; linear interpolation
     * between the bracketing samples.
     *
     * @return The bandwidth [rad/s], or empty where the gain never drops 3 dB
     */
    [[nodiscard]] constexpr damp::optional<T> bandwidth() const {
        if (points.empty()) {
            return damp::nullopt;
        }
        T dc_db = points[0].magnitude_db;
        T threshold = dc_db - T{3};
        for (size_t i = 1; i < points.size(); ++i) {
            if (points[i].magnitude_db < threshold) {
                // Interpolate
                T frac = (threshold - points[i - 1].magnitude_db) / (points[i].magnitude_db - points[i - 1].magnitude_db);
                return points[i - 1].omega + frac * (points[i].omega - points[i - 1].omega);
            }
        }
        return damp::nullopt;
    }
};

/**
 * @brief Unwraps phase samples in degrees, removing the jumps of 360° at ±180°.
 *
 * Given wrapped phase samples (typically in [-180, 180]), produces a
 * continuous phase trajectory by adding/subtracting 360 deg at jumps.
 *
 * @param phase_deg Wrapped phase samples in degrees
 * @return Unwrapped phase samples in degrees
 */
template<typename T>
[[nodiscard]] constexpr std::vector<T> unwrap_phase_deg(const std::vector<T>& phase_deg) {
    if (phase_deg.empty()) {
        return {};
    }

    std::vector<T> unwrapped = phase_deg;
    for (size_t i = 1; i < unwrapped.size(); ++i) {
        const T delta = unwrapped[i] - unwrapped[i - 1];
        // Range-reduce to nearest equivalent increment in [-180, 180).
        const T n = damp::floor(delta / T{360} + static_cast<T>(0.5));
        const T delta_reduced = delta - T{360} * n;
        unwrapped[i] = unwrapped[i - 1] + delta_reduced;
    }
    return unwrapped;
}

/**
 * @brief Maps a phase margin in degrees into (−180°, 180°].
 *
 * @param pm_deg Raw phase margin in degrees
 * @return Canonical phase margin in (-180, 180]
 */
template<typename T>
[[nodiscard]] constexpr T canonical_phase_margin(T pm_deg) {
    // Reuse shared wrapping helper, then remap to (-180, 180].
    const T wrapped = wrap(pm_deg, T{-180}, T{180});
    if (wrapped <= T{-180}) {
        return wrapped + T{360};
    }
    return wrapped;
}

/**
 * @brief Returns the phase margin of Bode data at its critical gain crossover, the phase unwrapped.
 *
 * Scans every 0 dB crossing of the Bode magnitude, downward and upward, computes 180° + phase(ωc)
 * at each, maps it to (-180, 180], and keeps the crossing with the smallest |PM|: the critical
 * one when the loop crosses 0 dB more than once (a resonance poking above 0 dB).
 *
 * @return {the phase margin [deg], the gain crossover [rad/s]}, or empty without a 0 dB crossing
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<damp::pair<T, T>> phase_margin_unwrapped(const BodeResult<T>& result) {
    if (result.points.size() < 2) {
        return damp::nullopt;
    }

    std::vector<T> wrapped_phase;
    wrapped_phase.reserve(result.points.size());
    for (const auto& pt : result.points) {
        wrapped_phase.push_back(pt.phase_deg);
    }
    const auto unwrapped = unwrap_phase_deg(wrapped_phase);

    damp::optional<damp::pair<T, T>> smallest{};
    for (size_t i = 1; i < result.points.size(); ++i) {
        const T    mag_prev = result.points[i - 1].magnitude_db;
        const T    mag_curr = result.points[i].magnitude_db;
        const bool down = mag_prev >= T{0} && mag_curr < T{0};
        const bool up = mag_prev < T{0} && mag_curr >= T{0};
        if (!down && !up) {
            continue;
        }
        const T frac = (T{0} - mag_prev) / (mag_curr - mag_prev);
        const T omega_cross = result.points[i - 1].omega + frac * (result.points[i].omega - result.points[i - 1].omega);
        const T phase_cross = unwrapped[i - 1] + frac * (unwrapped[i] - unwrapped[i - 1]);
        const T pm = canonical_phase_margin(T{180} + phase_cross);
        if (!smallest || damp::abs(pm) < damp::abs(smallest->first)) {
            smallest = damp::pair{pm, omega_cross};
        }
    }
    return smallest;
}

/**
 * @brief Returns the gain margin of Bode data at its critical phase crossover, the phase unwrapped.
 *
 * Scans every crossing of -180° (mod 360°) on the unwrapped phase trajectory, computes the gain
 * margin −|L|_dB at each, and keeps the crossing with the smallest |GM_dB|: the critical one for a
 * conditionally stable loop, where a gain increase and a gain decrease both destabilize.
 *
 * @return {the gain margin [dB], the phase crossover [rad/s]}, or empty without a −180° (mod 360°) crossing
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<damp::pair<T, T>> gain_margin_unwrapped(const BodeResult<T>& result) {
    if (result.points.size() < 2) {
        return damp::nullopt;
    }

    std::vector<T> wrapped_phase;
    wrapped_phase.reserve(result.points.size());
    for (const auto& pt : result.points) {
        wrapped_phase.push_back(pt.phase_deg);
    }
    const auto unwrapped = unwrap_phase_deg(wrapped_phase);

    damp::optional<damp::pair<T, T>> smallest{};
    for (size_t i = 1; i < result.points.size(); ++i) {
        // Phase crossover: the unwrapped trajectory crosses −180° + k·360° for any
        // integer k (e.g. a loop starting at −270° crosses +180°). Shift so the
        // nearest such line sits at 0 for this segment.
        const T p0_raw = unwrapped[i - 1] + T{180};
        const T p1_raw = unwrapped[i] + T{180};
        const T line = T{360} * damp::floor(damp::max(p0_raw, p1_raw) / T{360});
        const T p0 = p0_raw - line;
        const T p1 = p1_raw - line;

        if ((p0 >= T{0} && p1 < T{0}) || (p0 <= T{0} && p1 > T{0})) {
            const T frac = (T{0} - p0) / (p1 - p0);
            const T omega_cross = result.points[i - 1].omega + frac * (result.points[i].omega - result.points[i - 1].omega);
            const T mag_cross = result.points[i - 1].magnitude_db + frac * (result.points[i].magnitude_db - result.points[i - 1].magnitude_db);
            if (!smallest || damp::abs(mag_cross) < damp::abs(smallest->first)) {
                smallest = damp::pair{-mag_cross, omega_cross};
            }
        }
    }
    return smallest;
}

/**
 * @brief Computes the Bode data of a SISO state-space model, continuous or discrete: its magnitude and phase over a grid.
 *
 * A continuous model is evaluated at @f$ G(j\omega) = C(j\omega I - A)^{-1}B + D @f$, and a
 * discrete one (`Ts > 0`) on the unit circle, at @f$ z = e^{j\omega T_s} @f$.
 *
 * Frequencies where @f$ sI-A @f$ (or @f$ zI-A @f$) is singular — i.e. the
 * evaluation point sits exactly on a jω-axis / unit-circle pole — are
 * omitted from the result. No infinite or NaN samples are fabricated;
 * the returned grid may be shorter than @p omega. @ref eval_frf returns
 * @c nullopt at those points and this function skips them.
 *
 * @param sys   SISO state-space system (continuous or discrete)
 * @param omega Vector of frequencies (rad/s)
 * @return BodeResult with magnitude and phase at each successfully evaluated frequency
 *
 * @note Compare with MATLAB®'s bode(sys, w) (data portion).
 * @see eval_frf(), nyquist(), sigma()
 */
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr BodeResult<T> bode(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys,
    const std::vector<T>&                  omega
) {
    using Cplx = damp::complex<T>;
    BodeResult<T> result;
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return result; // no time domain: no points
    }
    result.points.reserve(omega.size());

    for (const auto& w : omega) {
        Cplx s_or_z{T{0}, w};
        if (sys.is_discrete()) {
            const auto [s, c] = damp::sincos(w * sys.Ts);
            s_or_z = Cplx{c, s};
        }
        const auto G_frf = eval_frf(sys, s_or_z);
        if (!G_frf) {
            continue; // pole on the evaluation contour — skip honestly
        }
        const Cplx G = (*G_frf)(0, 0);
        const T    mag = damp::abs(G);
        const T    phase_rad = damp::arg(G);
        const T    mag_db = mag > T{0} ? T{20} * damp::log10(mag) : T{-300};
        const T    phase_deg = phase_rad * T{180} / damp::numbers::pi_v<T>;
        result.points.push_back({w, mag, mag_db, phase_deg});
    }
    return result;
}

/**
 * @brief Computes the Bode data of a continuous SISO transfer function given by its coefficients.
 *
 * Evaluates @f$ H(j\omega) = \mathrm{num}(j\omega) / \mathrm{den}(j\omega) @f$ over the grid.
 * Samples where den(jω) vanishes to round-off relative to Σ|den_i|·|ω|^i
 * (jω-axis poles) are omitted — same honest skip policy as the state-space overload.
 *
 * @param num   Numerator coefficients, highest power of s first
 * @param den   Denominator coefficients, highest power of s first
 * @param omega Vector of frequencies (rad/s)
 * @return BodeResult with magnitude and phase at each successfully evaluated frequency
 */
template<size_t Nnum, size_t Nden, typename T>
constexpr BodeResult<T> bode(
    const damp::array<T, Nnum>& num,
    const damp::array<T, Nden>& den,
    const std::vector<T>&       omega
) {
    using Cplx = damp::complex<T>;
    BodeResult<T> result;
    result.points.reserve(omega.size());

    for (const auto& w : omega) {
        Cplx jw{T{0}, w};

        // Evaluate numerator polynomial at jw (num[Nnum − 1 − i] multiplies (jω)^i)
        Cplx num_val{T{0}, T{0}};
        Cplx jw_power{T{1}, T{0}};
        for (size_t i = 0; i < Nnum; ++i) {
            num_val = num_val + num[Nnum - 1 - i] * jw_power;
            jw_power = jw_power * jw;
        }

        // Evaluate denominator polynomial at jw the same way, tracking the
        // magnitude of its terms Σ|den_i|·|ω|^i for a scale-invariant zero test.
        Cplx den_val{T{0}, T{0}};
        T    den_scale = T{0};
        T    w_power = T{1};
        jw_power = Cplx{T{1}, T{0}};
        for (size_t i = 0; i < Nden; ++i) {
            den_val = den_val + den[Nden - 1 - i] * jw_power;
            den_scale += damp::abs(den[Nden - 1 - i]) * w_power;
            jw_power = jw_power * jw;
            w_power *= damp::abs(w);
        }

        // Skip jω-axis poles (den lost in round-off) — no Inf/NaN samples.
        if (!(damp::abs(den_val) > static_cast<T>(Nden) * eps<T>() * den_scale)) {
            continue;
        }

        const Cplx G = num_val / den_val;
        const T    mag = damp::abs(G);
        const T    phase_rad = damp::arg(G);
        const T    mag_db = mag > T{0} ? T{20} * damp::log10(mag) : T{-300};
        const T    phase_deg = phase_rad * T{180} / damp::numbers::pi_v<T>;
        result.points.push_back({w, mag, mag_db, phase_deg});
    }
    return result;
}

/**
 * @brief Computes the Bode data of a continuous SISO transfer function.
 *
 * @note Compare with MATLAB®'s bode(sys, w) (its data).
 */
template<size_t Nnum, size_t Nden, typename T>
constexpr BodeResult<T> bode(
    const TransferFunction<Nnum, Nden, T>& tf,
    const std::vector<T>&                  omega
) {
    return bode(tf.num, tf.den, omega);
}

/**
 * @brief Holds a loop's value at one frequency, a point of its Nyquist curve, and its distance to −1.
 */
template<typename T = double>
struct NyquistPoint {
    T                omega{};                 ///< Frequency (rad/s)
    damp::complex<T> value{};                 ///< The loop's value, L(jω), or L(e^(jωTs)) on a discrete model
    T                real{};                  ///< Real part
    T                imag{};                  ///< Imaginary part
    T                distance_to_minus_one{}; ///< |1 + L|
};

/**
 * @brief Holds a loop's Nyquist curve over a grid, and finds its closest approach to −1.
 */
template<typename T = double>
struct [[nodiscard]] NyquistResult {
    std::vector<NyquistPoint<T>> points; ///< The curve, one point per frequency of the grid

    /**
     * @brief Returns the curve's closest approach to −1, min |1 + L|, the inverse of the peak sensitivity.
     * @return {min |1 + L|, its frequency [rad/s]}, or empty for a curve with no points
     */
    [[nodiscard]] constexpr damp::optional<damp::pair<T, T>> min_distance_to_minus_one() const {
        if (points.empty()) {
            return damp::nullopt;
        }

        T min_dist = points[0].distance_to_minus_one;
        T at_omega = points[0].omega;
        for (size_t i = 1; i < points.size(); ++i) {
            if (points[i].distance_to_minus_one < min_dist) {
                min_dist = points[i].distance_to_minus_one;
                at_omega = points[i].omega;
            }
        }
        return damp::pair{min_dist, at_omega};
    }
};

/**
 * @brief Holds a loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve over a grid.
 */
template<typename T = double>
struct [[nodiscard]] LoopResponseResult {
    BodeResult<T>    open_loop;                 ///< L, the loop broken at the plant's input
    BodeResult<T>    sensitivity;               ///< S = 1/(1 + L): a disturbance at the output → y
    BodeResult<T>    complementary_sensitivity; ///< T = L/(1 + L): the reference → y
    NyquistResult<T> nyquist;                   ///< L as a complex curve, with its distance to −1

    /** @brief Returns the phase margin of L, {[deg], [rad/s]}, as BodeResult::phase_margin. */
    [[nodiscard]] constexpr damp::optional<damp::pair<T, T>> phase_margin_unwrapped() const {
        return analysis::phase_margin_unwrapped(open_loop);
    }

    /** @brief Returns the gain margin of L, {[dB], [rad/s]}, as BodeResult::gain_margin. */
    [[nodiscard]] constexpr damp::optional<damp::pair<T, T>> gain_margin_unwrapped() const {
        return analysis::gain_margin_unwrapped(open_loop);
    }

    /** @brief Returns the closed loop's −3 dB bandwidth [rad/s], read off T. */
    [[nodiscard]] constexpr damp::optional<T> closed_loop_bandwidth() const {
        return complementary_sensitivity.bandwidth();
    }
};

template<size_t NX, size_t NW, size_t NV, typename T>
constexpr LoopResponseResult<T> loop_response(
    const StateSpace<NX, 1, 1, T, NW, NV>& loop,
    const std::vector<T>&                  omega
);

/**
 * @brief Holds a loop's margins, closed-loop bandwidth, closest approach to −1, and peak sensitivity.
 *
 * What a check of a loop reads: a SIL prints `FAIL:` where the phase margin is under 45° or the
 * peak sensitivity over 6 dB, for example. Each optional is empty where the curve has no such
 * crossing.
 */
template<typename T = double>
struct LoopSummary {
    damp::optional<damp::pair<T, T>> phase_margin;                                        ///< {PM [deg], gain crossover omega [rad/s]}
    damp::optional<damp::pair<T, T>> gain_margin;                                         ///< {GM [dB], phase crossover omega [rad/s]}
    damp::optional<T>                bandwidth;                                           ///< Closed-loop bandwidth from T=L/(1+L), rad/s
    damp::optional<damp::pair<T, T>> min_nyquist_distance;                                ///< {min|1+L|, omega [rad/s]}
    T                                peak_sensitivity_db{-std::numeric_limits<T>::max()}; ///< max 20*log10|S|
};

/**
 * @brief Reads a loop's margins, bandwidth, and peak sensitivity off a loop_response() result.
 */
template<typename T>
[[nodiscard]] constexpr LoopSummary<T> summarize_loop_response(const LoopResponseResult<T>& response) {
    LoopSummary<T> summary{};
    summary.phase_margin = response.phase_margin_unwrapped();
    summary.gain_margin = response.gain_margin_unwrapped();
    summary.bandwidth = response.closed_loop_bandwidth();
    summary.min_nyquist_distance = response.nyquist.min_distance_to_minus_one();

    for (const auto& pt : response.sensitivity.points) {
        if (pt.magnitude_db > summary.peak_sensitivity_db) {
            summary.peak_sensitivity_db = pt.magnitude_db;
        }
    }

    return summary;
}

/**
 * @brief Computes a SISO state-space loop's margins, bandwidth, and peak sensitivity in one call.
 *
 * The loop L is broken at the plant's input, closed under negative feedback: the plant in series
 * with the controller, its sign such that the closed loop is L/(1 + L).
 */
template<size_t NX, size_t NW, size_t NV, typename T>
[[nodiscard]] constexpr LoopSummary<T> loop_metrics(
    const StateSpace<NX, 1, 1, T, NW, NV>& loop,
    const std::vector<T>&                  omega
) {
    return summarize_loop_response(loop_response(loop, omega));
}

/**
 * @brief Computes the Nyquist curve of a SISO state-space loop over a grid.
 *
 * A continuous model is evaluated at @f$ s = j\omega @f$, a discrete one at
 * @f$ z = e^{j\omega T_s} @f$. A frequency on a pole is skipped, as by bode().
 *
 * @note Compare with MATLAB®'s nyquist(sys, w) (data portion).
 */
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr NyquistResult<T> nyquist(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys,
    const std::vector<T>&                  omega
) {
    using Cplx = damp::complex<T>;
    NyquistResult<T> result;
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return result; // no time domain: no points
    }
    result.points.reserve(omega.size());

    for (const auto& w : omega) {
        Cplx s_or_z{T{0}, w};
        if (sys.is_discrete()) {
            const auto [s, c] = damp::sincos(w * sys.Ts);
            s_or_z = Cplx{c, s};
        }
        const auto G_frf_opt = eval_frf(sys, s_or_z);
        if (!G_frf_opt) {
            continue; // pole on contour — skip
        }
        const Cplx      G = (*G_frf_opt)(0, 0);
        const T         dist = damp::abs(Cplx{T{1}, T{0}} + G);
        NyquistPoint<T> point{};
        point.omega = w;
        point.value = G;
        point.real = G.real();
        point.imag = G.imag();
        point.distance_to_minus_one = dist;
        result.points.push_back(point);
    }

    return result;
}

/**
 * @brief Computes the Nyquist curve of a continuous SISO transfer function over a grid.
 *
 * Realizes @p tf in companion form and takes the state-space path. Returns an empty result where
 * the leading coefficient of the denominator is zero.
 */
template<size_t Nnum, size_t Nden, typename T>
constexpr NyquistResult<T> nyquist(
    const TransferFunction<Nnum, Nden, T>& tf,
    const std::vector<T>&                  omega
) {
    const auto ss = tf.to_state_space();
    if (!ss) {
        return {};
    }
    return nyquist(*ss, omega);
}

namespace detail {

/**
 * @brief n / d, or nullopt when d is zero or the quotient is not finite
 *
 * A zero divisor on the grid is a pole of the quotient on the contour: the sample is skipped, as
 * eval_frf() skips a pole of the model. damp::isfinite is a bit-pattern test, so the check holds
 * under -ffast-math.
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<damp::complex<T>> frf_divide(const damp::complex<T>& n, const damp::complex<T>& d) {
    if (d.real() == T{0} && d.imag() == T{0}) {
        return damp::nullopt;
    }
    const damp::complex<T> q = n / d;
    if (!damp::isfinite(q.real()) || !damp::isfinite(q.imag())) {
        return damp::nullopt;
    }
    return q;
}

} // namespace detail

/**
 * @brief Computes a SISO state-space loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve.
 *
 * At each frequency, @f$ S = 1/(1 + L) @f$ and @f$ T = L/(1 + L) @f$. A continuous model is
 * evaluated at @f$ s = j\omega @f$, a discrete one at @f$ z = e^{j\omega T_s} @f$. A frequency
 * on a pole of L is skipped, as by bode(), and so is one on a closed-loop pole (1 + L = 0), where S
 * and T are not finite.
 */
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr LoopResponseResult<T> loop_response(
    const StateSpace<NX, 1, 1, T, NW, NV>& loop,
    const std::vector<T>&                  omega
) {
    using Cplx = damp::complex<T>;

    LoopResponseResult<T> result;
    if (!loop.is_discrete() && !loop.is_continuous()) {
        return result; // no time domain: no points
    }
    result.open_loop.points.reserve(omega.size());
    result.sensitivity.points.reserve(omega.size());
    result.complementary_sensitivity.points.reserve(omega.size());
    result.nyquist.points.reserve(omega.size());

    for (const auto& w : omega) {
        Cplx s_or_z{T{0}, w};
        if (loop.is_discrete()) {
            const auto [s, c] = damp::sincos(w * loop.Ts);
            s_or_z = Cplx{c, s};
        }

        const auto L_frf_opt = eval_frf(loop, s_or_z);
        if (!L_frf_opt) {
            continue; // pole on contour — skip
        }
        const Cplx L = (*L_frf_opt)(0, 0);
        const Cplx one{T{1}, T{0}};
        const auto S_opt = detail::frf_divide(one, one + L);
        const auto T_opt = detail::frf_divide(L, one + L);
        if (!S_opt || !T_opt) {
            continue; // closed-loop pole on the contour — skip
        }
        const Cplx S = *S_opt;
        const Cplx Tresp = *T_opt;

        const T L_mag = damp::abs(L);
        const T L_mag_db = L_mag > T{0} ? T{20} * damp::log10(L_mag) : T{-300};
        const T L_phase = damp::arg(L) * T{180} / damp::numbers::pi_v<T>;
        result.open_loop.points.push_back({w, L_mag, L_mag_db, L_phase});

        const T S_mag = damp::abs(S);
        const T S_mag_db = S_mag > T{0} ? T{20} * damp::log10(S_mag) : T{-300};
        const T S_phase = damp::arg(S) * T{180} / damp::numbers::pi_v<T>;
        result.sensitivity.points.push_back({w, S_mag, S_mag_db, S_phase});

        const T T_mag = damp::abs(Tresp);
        const T T_mag_db = T_mag > T{0} ? T{20} * damp::log10(T_mag) : T{-300};
        const T T_phase = damp::arg(Tresp) * T{180} / damp::numbers::pi_v<T>;
        result.complementary_sensitivity.points.push_back({w, T_mag, T_mag_db, T_phase});

        const T         dist = damp::abs(one + L);
        NyquistPoint<T> point{};
        point.omega = w;
        point.value = L;
        point.real = L.real();
        point.imag = L.imag();
        point.distance_to_minus_one = dist;
        result.nyquist.points.push_back(point);
    }

    return result;
}

/**
 * @brief Computes a continuous SISO transfer function loop's L, S, T, and Nyquist curve.
 *
 * Returns an empty result where the leading coefficient of the denominator is zero.
 */
template<size_t Nnum, size_t Nden, typename T>
constexpr LoopResponseResult<T> loop_response(
    const TransferFunction<Nnum, Nden, T>& loop,
    const std::vector<T>&                  omega
) {
    const auto ss = loop.to_state_space();
    if (!ss) {
        return {};
    }
    return loop_response(*ss, omega);
}

/**
 * @brief Computes a continuous SISO transfer function loop's margins, bandwidth, and peak sensitivity in one call.
 */
template<size_t Nnum, size_t Nden, typename T>
[[nodiscard]] constexpr LoopSummary<T> loop_metrics(
    const TransferFunction<Nnum, Nden, T>& loop,
    const std::vector<T>&                  omega
) {
    return summarize_loop_response(loop_response(loop, omega));
}

// ============================================================================
// Nichols Chart Data
// ============================================================================

/**
 * @brief Holds a point of the Nichols chart: the open loop's phase and magnitude at one frequency.
 *
 * Axes match the classical Nichols chart: phase (deg) on the abscissa and
 * open-loop magnitude (dB) on the ordinate. The critical point for unity
 * negative feedback is @f$ (-180^\circ,\,0\,\mathrm{dB}) @f$.
 */
template<typename T = double>
struct NicholsPoint {
    T omega{};        ///< Frequency (rad/s)
    T phase_deg{};    ///< Open-loop phase (degrees)
    T magnitude_db{}; ///< Open-loop magnitude (dB)
};

/**
 * @brief Holds a loop's locus on the Nichols chart over a grid.
 *
 * @note Compare with MATLAB®'s nichols (its data).
 */
template<typename T = double>
struct [[nodiscard]] NicholsResult {
    std::vector<NicholsPoint<T>> points; ///< The locus, one point per frequency of the grid
};

/**
 * @brief Builds the Nichols locus from Bode data already computed.
 *
 * Copies @f$(\phi(\omega),\,|G|_{\mathrm{dB}}(\omega))@f$ from each Bode sample.
 * Phase is left as stored on the Bode result (typically principal value in
 * @f$[-180, 180]@f$); unwrap with unwrap_phase_deg if a continuous locus is needed.
 *
 * @param bode BodeResult from analysis::bode()
 * @return NicholsResult with the same frequency samples
 *
 * @note Compare with MATLAB®'s nichols(sys) (data portion).
 */
template<typename T>
constexpr NicholsResult<T> nichols(const BodeResult<T>& bode) {
    NicholsResult<T> result;
    result.points.reserve(bode.points.size());
    for (const auto& pt : bode.points) {
        NicholsPoint<T> np{};
        np.omega = pt.omega;
        np.phase_deg = pt.phase_deg;
        np.magnitude_db = pt.magnitude_db;
        result.points.push_back(np);
    }
    return result;
}

/**
 * @brief Computes the Nichols locus of a SISO state-space model over a grid.
 *
 * Continuous-time systems use @f$ s = j\omega @f$; discrete-time systems use
 * @f$ z = e^{j\omega T_s} @f$ (same dispatch as bode()).
 *
 * @param sys   SISO state-space system
 * @param omega Frequency grid (rad/s)
 * @return NicholsResult open-loop phase vs magnitude locus
 *
 * @note Compare with MATLAB®'s nichols(sys, w).
 */
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr NicholsResult<T> nichols(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys,
    const std::vector<T>&                  omega
) {
    return nichols(bode(sys, omega));
}

/**
 * @brief Computes the Nichols locus of a continuous SISO transfer function over a grid.
 *
 * @note Compare with MATLAB®'s nichols(sys, w).
 */
template<size_t Nnum, size_t Nden, typename T>
constexpr NicholsResult<T> nichols(
    const TransferFunction<Nnum, Nden, T>& tf,
    const std::vector<T>&                  omega
) {
    return nichols(bode(tf, omega));
}

// ============================================================================
// Singular-value frequency response (sigma)
// ============================================================================

/**
 * @brief Holds the singular values of G(jω) at one frequency.
 *
 * @tparam NS Number of singular values stored (= min(NY, NU))
 */
template<size_t NS, typename T = double>
struct SigmaPoint {
    T                  omega{};    ///< Frequency (rad/s)
    damp::array<T, NS> sigma{};    ///< Singular values σ₁ ≥ … ≥ σ_NS (≥ 0)
    damp::array<T, NS> sigma_db{}; ///< 20·log₁₀(σᵢ); −300 dB when σᵢ = 0
};

/**
 * @brief Holds a model's singular values over a grid, and finds the peak of the largest.
 *
 * @tparam NS Number of singular values per sample (= min(NY, NU))
 *
 * @note Compare with MATLAB®'s sigma / svplot data.
 */
template<size_t NS, typename T = double>
struct [[nodiscard]] SigmaResult {
    std::vector<SigmaPoint<NS, T>> points; ///< One sample per frequency

    /**
     * @brief Returns the peak of the largest singular value over the grid, and its frequency.
     * @return {the peak, its frequency [rad/s]}, or empty for a result with no points
     */
    [[nodiscard]] constexpr damp::optional<damp::pair<T, T>> peak_sigma_max() const {
        if (points.empty()) {
            return damp::nullopt;
        }
        T max_s = points[0].sigma[0];
        T at_w = points[0].omega;
        for (size_t i = 1; i < points.size(); ++i) {
            if (points[i].sigma[0] > max_s) {
                max_s = points[i].sigma[0];
                at_w = points[i].omega;
            }
        }
        return damp::pair{max_s, at_w};
    }
};

/**
 * @brief Computes the singular values of a state-space model's response over a grid, MIMO or SISO.
 *
 * At each @p omega sample evaluates @f$ G @f$ on the stability boundary
 * (continuous: @f$ s=j\omega @f$; discrete: @f$ z=e^{j\omega T_s} @f$) and
 * returns all singular values of @f$ G @f$ in descending order. SISO reduces
 * to @f$ \sigma_1 = |G| @f$ without forming an SVD.
 *
 * A frequency on a pole is skipped, as by bode(), so the result may hold fewer points than
 * @p omega.
 *
 * @param sys   State-space system (any NU, NY)
 * @param omega Frequency grid (rad/s)
 * @return SigmaResult with NS = min(NY, NU) singular values per frequency
 *
 * @note Compare with MATLAB®'s sigma(sys, w).
 * @see norm_hinf() for the peak of σ̄ over all frequencies
 * @see mat::svd() for the underlying decomposition
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr SigmaResult<(NY < NU ? NY : NU), T> sigma(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const std::vector<T>&                    omega
) {
    using Cplx = damp::complex<T>;
    constexpr size_t NS = (NY < NU) ? NY : NU;

    SigmaResult<NS, T> result;
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return result; // no time domain: no points
    }
    result.points.reserve(omega.size());

    for (const auto& w : omega) {
        // Same boundary dispatch as bode()/nyquist() (frf_s_or_z is defined later).
        Cplx s_or_z{T{0}, w};
        if (sys.is_discrete()) {
            const auto [s, c] = damp::sincos(w * sys.Ts);
            s_or_z = Cplx{c, s};
        }
        const auto G_opt = eval_frf(sys, s_or_z);
        if (!G_opt) {
            continue; // pole on contour — skip
        }
        const Matrix<NY, NU, Cplx> G = *G_opt;

        SigmaPoint<NS, T> pt{};
        pt.omega = w;

        if constexpr (NY == 1 && NU == 1) {
            const T s0 = damp::abs(G(0, 0));
            pt.sigma[0] = s0;
            pt.sigma_db[0] = s0 > T{0} ? T{20} * damp::log10(s0) : T{-300};
        } else {
            const auto svd_res = mat::singular_values(G);
            for (size_t k = 0; k < NS; ++k) {
                const T sk = svd_res.singular_values[k];
                pt.sigma[k] = sk;
                pt.sigma_db[k] = sk > T{0} ? T{20} * damp::log10(sk) : T{-300};
            }
        }

        result.points.push_back(pt);
    }

    return result;
}

/**
 * @brief Computes the gain of a continuous SISO transfer function over a grid, as its one singular value.
 *
 * Returns an empty result if companion realization fails.
 *
 * @note Compare with MATLAB®'s sigma(sys, w).
 */
template<size_t Nnum, size_t Nden, typename T>
constexpr SigmaResult<1, T> sigma(
    const TransferFunction<Nnum, Nden, T>& tf,
    const std::vector<T>&                  omega
) {
    const auto ss = tf.to_state_space();
    if (!ss) {
        return {};
    }
    return sigma(*ss, omega);
}


// ============================================================================
// Impedance / Middlebrook Stability Analysis
// ============================================================================

/**
 * @brief Holds an impedance over a grid, complex and as magnitude and phase.
 */
template<typename T = double>
struct [[nodiscard]] ImpedanceResult {
    struct Point {
        T                omega{};        ///< Frequency (rad/s)
        damp::complex<T> Z{};            ///< Complex impedance
        T                magnitude{};    ///< |Z| (ohms)
        T                magnitude_db{}; ///< |Z| in dB
        T                phase_deg{};    ///< Phase of Z (degrees)
    };
    std::vector<Point> points; ///< The impedance at each frequency of the grid
};

/**
 * @brief Holds Middlebrook's test of a source and a load: the minor loop gain, its margins, and the two impedances.
 *
 * The minor loop gain is @f$ T_m = Z_s / Z_L @f$. The source and the load are stable together
 * where @f$ T_m @f$ meets the Nyquist criterion, which for a stable @f$ T_m @f$ asks for:
 * - a gain margin: @f$ |T_m| @f$ well below 0 dB where its phase crosses −180°;
 * - a phase margin: its phase well above −180° where @f$ |T_m| @f$ crosses 0 dB.
 *
 * A sufficient condition, and a conservative one, is @f$ |Z_s| < |Z_L| @f$ at every frequency.
 */
template<typename T = double>
struct [[nodiscard]] MiddlebrookResult {
    BodeResult<T> minor_loop_gain; ///< Bode data for T_m = Z_s / Z_L

    ImpedanceResult<T> source_impedance; ///< Z_s frequency response
    ImpedanceResult<T> load_impedance;   ///< Z_L frequency response

    /**
     * @brief Returns whether the source's impedance is below the load's at every frequency, which is enough for stability.
     *
     * Returns true if |Z_s(jω)| < |Z_L(jω)| at every frequency point,
     * i.e. the minor loop gain magnitude is strictly below 0 dB everywhere.
     * This is a conservative criterion (sufficient but not necessary).
     */
    [[nodiscard]] constexpr bool is_stable_sufficient() const {
        for (const auto& pt : minor_loop_gain.points) {
            if (pt.magnitude_db >= T{0}) {
                return false;
            }
        }
        return !minor_loop_gain.points.empty();
    }

    /**
     * @brief Returns the gain margin of the minor loop gain.
     *
     * Gain margin at the -180° phase crossing of T_m.
     * Positive dB = stable.
     *
     * @return {gain_margin_dB, frequency} or nullopt
     */
    [[nodiscard]] constexpr damp::optional<damp::pair<T, T>> gain_margin() const {
        return minor_loop_gain.gain_margin();
    }

    /**
     * @brief Returns the phase margin of the minor loop gain.
     *
     * Phase margin at the 0 dB crossing of T_m.
     * Positive degrees = stable.
     *
     * @return {phase_margin_deg, frequency} or nullopt
     */
    [[nodiscard]] constexpr damp::optional<damp::pair<T, T>> phase_margin() const {
        return minor_loop_gain.phase_margin();
    }

    /**
     * @brief Returns the smallest ratio of the load's impedance to the source's over the grid, and its frequency.
     *
     * Returns the minimum |Z_L|/|Z_s| ratio, i.e. how close the system
     * is to violating the sufficient condition. Values > 1 mean the
     * sufficient condition holds at all frequencies.
     *
     * @return {min_ratio, frequency_of_worst_case}
     */
    [[nodiscard]] constexpr damp::pair<T, T> worst_case_margin() const {
        T min_ratio = std::numeric_limits<T>::max();
        T worst_freq = T{0};
        for (size_t i = 0; i < minor_loop_gain.points.size(); ++i) {
            T ratio = minor_loop_gain.points[i].magnitude;
            if (ratio > T{0}) {
                T inv_ratio = T{1} / ratio; // |Z_L|/|Z_s|
                if (inv_ratio < min_ratio) {
                    min_ratio = inv_ratio;
                    worst_freq = minor_loop_gain.points[i].omega;
                }
            }
        }
        return {min_ratio, worst_freq};
    }
};

/**
 * @brief Returns the point a frequency response is evaluated at: jω for a continuous model, e^(jωTs) for a discrete one.
 *
 * Matches the auto-dispatch used by bode() / nyquist() / loop_response(). Only Ts = 0 is jω: a
 * model with no time domain (Ts NaN, ±Inf, or negative) takes the e^{jωTs} branch, so a NaN Ts
 * gives a NaN point, never the continuous one. The impedance functions refuse such a model first.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::complex<T> frf_s_or_z(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        omega
) {
    using Cplx = damp::complex<T>;
    if (!sys.is_continuous()) {
        const auto [s, c] = damp::sincos(omega * sys.Ts);
        return Cplx{c, s};
    }
    return Cplx{T{0}, omega};
}

/**
 * @brief Computes an impedance over a grid from a SISO admittance model, Z = 1/G.
 *
 * Given a model G = I/V (an admittance: the current out per voltage in), computes Z = 1/G = V/I
 * at each frequency. A continuous model is evaluated at @f$ s = j\omega @f$, a discrete one
 * (`Ts > 0`) on the unit circle, as by bode(). A zero of the admittance on the grid, where Z is
 * not finite, is skipped, as eval_frf() skips a pole.
 *
 * @param admittance_sys  SISO state-space system where output = current, input = voltage
 * @param omega           Vector of frequencies (rad/s)
 * @return ImpedanceResult with Z at each frequency
 */
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr ImpedanceResult<T> impedance_from_admittance(
    const StateSpace<NX, 1, 1, T, NW, NV>& admittance_sys,
    const std::vector<T>&                  omega
) {
    using Cplx = damp::complex<T>;
    ImpedanceResult<T> result;
    if (!admittance_sys.is_discrete() && !admittance_sys.is_continuous()) {
        return result; // no time domain: no points
    }
    result.points.reserve(omega.size());

    for (const auto& w : omega) {
        const Cplx s_or_z = frf_s_or_z(admittance_sys, w);
        auto       G_opt = eval_frf(admittance_sys, s_or_z);
        if (!G_opt) {
            continue;
        }
        const auto Z_opt = detail::frf_divide(Cplx{T{1}, T{0}}, (*G_opt)(0, 0)); // Z = 1/Y
        if (!Z_opt) {
            continue; // admittance zero on the contour — skip
        }
        const Cplx Z = *Z_opt;

        T mag = damp::abs(Z);
        T phase_rad = damp::arg(Z);
        T mag_db = mag > T{0} ? T{20} * damp::log10(mag) : T{-300};
        T phase_deg = phase_rad * T{180} / damp::numbers::pi_v<T>;

        result.points.push_back({w, Z, mag, mag_db, phase_deg});
    }
    return result;
}

/**
 * @brief Computes an impedance over a grid from a SISO impedance model.
 *
 * Given Z directly as a state-space system (voltage out per current in),
 * evaluates the frequency response. A continuous model is evaluated at @f$ s = j\omega @f$, a
 * discrete one on the unit circle, as by bode().
 *
 * @param impedance_sys  SISO state-space system where output = voltage, input = current
 * @param omega          Vector of frequencies (rad/s)
 * @return ImpedanceResult with Z at each frequency
 */
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr ImpedanceResult<T> impedance(
    const StateSpace<NX, 1, 1, T, NW, NV>& impedance_sys,
    const std::vector<T>&                  omega
) {
    using Cplx = damp::complex<T>;
    ImpedanceResult<T> result;
    if (!impedance_sys.is_discrete() && !impedance_sys.is_continuous()) {
        return result; // no time domain: no points
    }
    result.points.reserve(omega.size());

    for (const auto& w : omega) {
        const Cplx s_or_z = frf_s_or_z(impedance_sys, w);
        auto       G_opt = eval_frf(impedance_sys, s_or_z);
        if (!G_opt) {
            continue;
        }
        auto G = *G_opt;
        Cplx Z = G(0, 0);

        T mag = damp::abs(Z);
        T phase_rad = damp::arg(Z);
        T mag_db = mag > T{0} ? T{20} * damp::log10(mag) : T{-300};
        T phase_deg = phase_rad * T{180} / damp::numbers::pi_v<T>;

        result.points.push_back({w, Z, mag, mag_db, phase_deg});
    }
    return result;
}

/**
 * @brief Tests a source and a load for stability together by Middlebrook's criterion, from their impedances.
 *
 * Evaluates the minor loop gain T_m = Z_s / Z_L. Z_s and Z_L come from measurement, from
 * impedance() of an impedance model (V/I), or from impedance_from_admittance() of an
 * admittance model (I/V). Samples are paired by equal ω (both results in the same grid order);
 * a frequency present in only one is dropped, and so is one where Z_L = 0 (T_m not finite).
 *
 * @param Z_source  Source impedance frequency response
 * @param Z_load    Load impedance frequency response
 * @return MiddlebrookResult with minor loop gain and margins
 */
template<typename T>
constexpr MiddlebrookResult<T> middlebrook(
    const ImpedanceResult<T>& Z_source,
    const ImpedanceResult<T>& Z_load
) {
    MiddlebrookResult<T> result;
    result.source_impedance = Z_source;
    result.load_impedance = Z_load;

    result.minor_loop_gain.points.reserve(damp::min(Z_source.points.size(), Z_load.points.size()));

    // Pair samples by frequency, not by index: impedance() skips contour poles, so
    // two sweeps of the same grid can differ in length. Both keep grid order.
    size_t j = 0;
    for (const auto& zs : Z_source.points) {
        size_t k = j;
        while (k < Z_load.points.size() && Z_load.points[k].omega != zs.omega) {
            ++k;
        }
        if (k == Z_load.points.size()) {
            continue; // no load sample at this frequency
        }
        j = k + 1;
        const auto& zl = Z_load.points[k];

        const auto Tm_opt = detail::frf_divide(zs.Z, zl.Z); // T_m = Z_s / Z_L
        if (!Tm_opt) {
            continue;
        }
        const auto Tm = *Tm_opt;
        T          tm_mag = damp::abs(Tm);
        T          tm_phase = damp::arg(Tm) * T{180} / damp::numbers::pi_v<T>;
        T          tm_db = tm_mag > T{0} ? T{20} * damp::log10(tm_mag) : T{-300};

        result.minor_loop_gain.points.push_back({zs.omega, tm_mag, tm_db, tm_phase});
    }

    return result;
}

} // namespace analysis
} // namespace damp
