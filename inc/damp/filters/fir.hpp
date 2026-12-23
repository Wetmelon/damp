// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fir.hpp
 * @brief Designs FIR filters by the window method and runs them: design::fir, FirFilter, and the adaptive
 *        NlmsFilter.
 */


#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

/** @brief Names the band a FIR design passes, for design::fir and matlab::fir1. */
enum class FirType {
    Lowpass,  ///< Pass [0, fc], stop above fc to Nyquist
    Highpass, ///< Stop [0, fc], pass above fc to Nyquist
    Bandpass, ///< Pass [f_lo, f_hi]
    Bandstop  ///< Stop [f_lo, f_hi]
};

/**
 * @brief Names the window that shapes the truncated impulse response of a FIR design.
 *
 * FirSpec compares them by stopband attenuation and transition width.
 *
 * @see "Discrete-Time Signal Processing" (Oppenheim & Schafer), window method
 */
enum class FirWindow {
    Rectangular, ///< w[n] = 1: the narrowest transition, the least attenuation
    Hann,        ///< 0.5 − 0.5 cos: a raised cosine, 0 at both ends (also called Hanning)
    Hamming,     ///< 0.54 − 0.46 cos (MATLAB® fir1 default)
    Blackman     ///< 0.42 − 0.5 cos + 0.08 cos of twice the angle: the widest transition, the most attenuation
};

/**
 * @struct FirSpec
 * @brief Sets the length, the cutoff, and the window of a low-pass or high-pass FIR.
 *
 * `cutoff` is the middle of the transition band, where the gain is about 1/2 (−6 dB), not −3 dB as for an
 * IIR filter. The window sets the attenuation of the stopband. The window and the number of taps N set
 * the width of the transition band:
 *
 * | Window | Stopband attenuation | Transition width [Hz] |
 * | --- | --- | --- |
 * | Rectangular | 21 dB | 0.9 / ((N − 1)·Ts) |
 * | Hann | 44 dB | 3.1 / ((N − 1)·Ts) |
 * | Hamming | 54 dB | 3.3 / ((N − 1)·Ts) |
 * | Blackman | 75 dB | 5.6 / ((N − 1)·Ts) |
 *
 * More taps narrow the transition and add delay, (N − 1)/2 samples. For example, a Hamming low-pass at 1 kHz with
 * a 100 Hz wide transition needs 34 taps.
 *
 * The type and the window are enumerators of `design::FirType` and `design::FirWindow`:
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kHigh = design::fir<64>(
 *     {.taps = 31, .cutoff = 100.0, .type = design::FirType::Highpass, .window = design::FirWindow::Blackman}, kTs);
 * @endcode
 */
template<typename T = double>
struct FirSpec {
    size_t    taps{0};                    ///< The number of taps N, 1 to MaxTaps: odd for a Highpass, and design::fir makes an even one odd
    T         cutoff{};                   ///< [Hz] The cutoff, where the gain is about 1/2, > 0 and below Nyquist
    FirType   type{FirType::Lowpass};     ///< Lowpass, the default, or Highpass
    FirWindow window{FirWindow::Hamming}; ///< Rectangular, Hann, Hamming (the default), or Blackman
};

/**
 * @struct FirBandSpec
 * @brief Sets the length, the band, and the window of a band-pass or band-stop FIR.
 *
 * The edges are the middles of the two transition bands, where the gain is about 1/2 (−6 dB). `FirSpec`
 * gives the attenuation and the transition width of each window.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kStop = design::fir<64>(
 *     design::FirBandSpec{.taps = 101, .lower = 45.0, .upper = 55.0, .type = design::FirType::Bandstop}, kTs);
 * @endcode
 */
template<typename T = double>
struct FirBandSpec {
    size_t    taps{0};                    ///< The number of taps N, 1 to MaxTaps. A Bandstop needs an odd number, and design::fir makes an even one odd
    T         lower{};                    ///< [Hz] The lower edge of the band, > 0
    T         upper{};                    ///< [Hz] The upper edge of the band, above the lower one and below Nyquist
    FirType   type{FirType::Bandpass};    ///< Bandpass, the default, or Bandstop
    FirWindow window{FirWindow::Hamming}; ///< Rectangular, Hann, Hamming (the default), or Blackman
};

/**
 * @brief Holds the taps of a FIR filter, which FirFilter runs.
 *
 * b[0] multiplies the newest sample. To run taps of your own, set `b`, `n_taps`, and `Ts`, with
 * `success` true and `status` DesignStatus::ok.
 *
 * @tparam MaxTaps Storage capacity for coefficients
 * @tparam T       Scalar type
 */
template<size_t MaxTaps, typename T = double>
struct [[nodiscard]] FirResult {
    damp::array<T, MaxTaps> b{};       ///< The taps: b[k] multiplies x[n−k], and only the first n_taps are used
    size_t                  n_taps{0}; ///< The number of taps in use, 1 to MaxTaps
    T                       Ts{};      ///< [s] The sample time, > 0

    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Converts the taps to the scalar U.
     * @tparam U The scalar to convert to
     */
    template<typename U>
    constexpr FirResult<MaxTaps, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Returns the filter as a discrete state-space model, with the last MaxTaps − 1 inputs as its state. */
    [[nodiscard]] constexpr StateSpace<MaxTaps - 1, 1, 1, T> to_state_space() const {
        StateSpace<MaxTaps - 1, 1, 1, T> out{.Ts = Ts};
        out.D(0, 0) = b[0];
        for (size_t i = 0; i + 1 < MaxTaps; ++i) {
            out.C(0, i) = (i + 1 < n_taps) ? b[i + 1] : T{0};
            out.A(i, i - ((i > 0) ? 1 : 0)) = (i > 0) ? T{1} : T{0};
            out.B(i, 0) = (i == 0) ? T{1} : T{0};
        }
        return out;
    }
};

namespace detail {

/**
 * @brief Window weight w[n] for length @p N (order M = N−1)
 *
 * Endpoints use the standard discrete formulas with M = N−1 in the cosine
 * argument @f$ 2\pi n / M @f$. For N = 1 the window is identically 1.
 */
template<typename T>
[[nodiscard]] constexpr T fir_window_weight(FirWindow window, size_t n, size_t N) {
    if (N <= 1) {
        return T{1};
    }
    const T M = static_cast<T>(N - 1);
    const T tn = static_cast<T>(n);
    const T two_pi = T{2} * damp::numbers::pi_v<T>;
    switch (window) {
        case FirWindow::Rectangular:
            return T{1};
        case FirWindow::Hann:
            return static_cast<T>(0.5) * (T{1} - damp::cos(two_pi * tn / M));
        case FirWindow::Hamming:
            return static_cast<T>(0.54) - (static_cast<T>(0.46) * damp::cos(two_pi * tn / M));
        case FirWindow::Blackman:
            return static_cast<T>(0.42) - (static_cast<T>(0.5) * damp::cos(two_pi * tn / M))
                 + (static_cast<T>(0.08) * damp::cos(T{2} * two_pi * tn / M));
    }
    return T{1};
}

/**
 * @brief Ideal low-pass impulse response sample (unit sample rate, fc in cycles/sample)
 *
 * @f[
 *   h_d[n] = 2 f_c \,\mathrm{sinc}\bigl(2 f_c (n-\alpha)\bigr),\quad
 *   \alpha = (N-1)/2,\quad
 *   \mathrm{sinc}(x)=\sin(\pi x)/(\pi x)
 * @f]
 * with the removable singularity @f$ h_d[\alpha] = 2 f_c @f$ when @f$ n = \alpha @f$.
 *
 * @see Oppenheim & Schafer, Discrete-Time Signal Processing, window method for FIR design
 */
template<typename T>
[[nodiscard]] constexpr T ideal_lowpass_tap(size_t n, size_t N, T fc) {
    const T alpha = static_cast<T>(N - 1) / T{2};
    const T x = static_cast<T>(n) - alpha;
    if (x == T{0}) {
        return T{2} * fc;
    }
    const T arg = T{2} * damp::numbers::pi_v<T> * fc * x;
    return damp::sin(arg) / (damp::numbers::pi_v<T> * x);
}

/**
 * @brief Real (zero-phase) gain of a linear-phase FIR at digital frequency @p f
 *
 * @f$ G(f) = \sum_n b[n]\cos\bigl(2\pi f (n-\alpha)\bigr) @f$ with
 * @f$ \alpha=(N-1)/2 @f$. Used to normalize passband gain to 1.
 */
template<size_t MaxTaps, typename T>
[[nodiscard]] constexpr T fir_passband_gain(
    const damp::array<T, MaxTaps>& b, size_t N, T f_cycles
) {
    const T alpha = static_cast<T>(N - 1) / T{2};
    const T w = T{2} * damp::numbers::pi_v<T> * f_cycles;
    T       g = T{0};
    for (size_t n = 0; n < N; ++n) {
        g += b[n] * damp::cos(w * (static_cast<T>(n) - alpha));
    }
    return g;
}

/**
 * @brief Scale taps b[0…N−1] so a measured gain @p g becomes 1
 *
 * Fails (taps untouched) when @p g is lost in round-off, i.e. not above
 * N·eps·Σ|b| — the scale-invariant "gain is numerically zero" test.
 */
template<size_t MaxTaps, typename T>
[[nodiscard]] constexpr bool scale_to_unit_gain(damp::array<T, MaxTaps>& b, size_t N, T g) {
    T abs_sum = T{0};
    for (size_t n = 0; n < N; ++n) {
        abs_sum += damp::abs(b[n]);
    }
    if (!(damp::abs(g) > static_cast<T>(N) * eps<T>() * abs_sum)) {
        return false;
    }
    const T inv_g = T{1} / g;
    for (size_t n = 0; n < N; ++n) {
        b[n] *= inv_g;
    }
    return true;
}

template<typename T>
[[nodiscard]] constexpr bool valid_fc(T fc) {
    return damp::finite_positive(fc) && (fc < static_cast<T>(0.5));
}

template<typename T>
[[nodiscard]] constexpr bool valid_band(T f_lo, T f_hi) {
    return valid_fc(f_lo) && valid_fc(f_hi) && (f_lo < f_hi);
}

/**
 * @brief Highpass / bandstop need an integer group delay sample (odd length / Type I)
 */
[[nodiscard]] constexpr size_t force_odd_length(size_t n_taps, size_t max_taps) {
    if ((n_taps % 2) == 1) {
        return n_taps;
    }
    if (n_taps + 1 <= max_taps) {
        return n_taps + 1;
    }
    if (n_taps >= 2) {
        return n_taps - 1;
    }
    return n_taps;
}

/**
 * @brief Inverts the spectrum of a low-pass b[0…N−1], N odd: h_hp = δ[n−α] − h_lp, α = (N−1)/2, a
 *        high-pass with an exact DC zero when sum(h_lp) = 1
 */
template<size_t MaxTaps, typename T>
constexpr void spectral_inversion(damp::array<T, MaxTaps>& b, size_t N) {
    const size_t alpha_i = (N - 1) / 2;
    for (size_t n = 0; n < N; ++n) {
        b[n] = -b[n];
    }
    b[alpha_i] += T{1};
}

/**
 * @brief The window design at a cutoff @p fc in cycles per sample, on (0, 0.5) (Nyquist 0.5): the one
 *        implementation behind design::fir and matlab::fir1
 *
 * Truncates the ideal impulse response to @p n_taps and multiplies it by the window. A Highpass
 * with an even @p n_taps takes the nearest odd length ≤ MaxTaps (Type I linear phase needs a
 * centre tap for spectral inversion). The taps are scaled so the passband-centre gain is 1.
 *
 * @param Ts [s] The sample time the result holds: 1 where the caller counts in samples (matlab::fir1)
 * @return The taps; refused (invalid_parameter) on an out-of-range length or cutoff or a
 *         two-cutoff type, singular if the normalizing gain vanishes
 */
template<size_t MaxTaps, typename T>
constexpr FirResult<MaxTaps, T> fir_cycles(size_t n_taps, T fc, FirType type, FirWindow window, T Ts) {
    using Result = FirResult<MaxTaps, T>;
    Result result{};
    if (n_taps < 1 || n_taps > MaxTaps || !valid_fc(fc)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    if (type == FirType::Bandpass || type == FirType::Bandstop) {
        return refused<Result>(DesignStatus::invalid_parameter); // need two cutoffs
    }

    size_t N = n_taps;
    if (type == FirType::Highpass) {
        N = force_odd_length(n_taps, MaxTaps);
        if ((N % 2) == 0) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    }

    // Ideal low-pass × window
    for (size_t n = 0; n < N; ++n) {
        const T hd = ideal_lowpass_tap<T>(n, N, fc);
        const T w = fir_window_weight<T>(window, n, N);
        result.b[n] = hd * w;
    }

    // Unit DC gain on the low-pass prototype (exact spectral inversion needs this)
    T dc_sum = T{0};
    for (size_t n = 0; n < N; ++n) {
        dc_sum += result.b[n];
    }
    if (!scale_to_unit_gain(result.b, N, dc_sum)) {
        return refused<Result>(DesignStatus::singular);
    }

    if (type == FirType::Highpass) {
        spectral_inversion(result.b, N);

        // Unit gain at Nyquist (preserves the DC null)
        const T g = fir_passband_gain<MaxTaps, T>(result.b, N, static_cast<T>(0.5));
        if (!scale_to_unit_gain(result.b, N, g)) {
            return refused<Result>(DesignStatus::singular);
        }
    }

    result.n_taps = N;
    result.Ts = Ts;
    return set_status(result, DesignStatus::ok);
}

/**
 * @brief The window design at two cutoffs @p f_lo < @p f_hi in cycles per sample, on (0, 0.5):
 *        Bandpass or Bandstop, behind design::fir and matlab::fir1
 *
 * A Bandstop's length is forced odd (Type I). The passband-centre gain is 1 (a bandpass's midband,
 * a bandstop's DC).
 *
 * @param Ts [s] The sample time the result holds: 1 where the caller counts in samples (matlab::fir1)
 * @return The taps; refused (invalid_parameter) on an out-of-range length or band or a
 *         single-cutoff type, singular if the normalizing gain vanishes
 */
template<size_t MaxTaps, typename T>
constexpr FirResult<MaxTaps, T> fir_cycles(size_t n_taps, T f_lo, T f_hi, FirType type, FirWindow window, T Ts) {
    using Result = FirResult<MaxTaps, T>;
    Result result{};
    if (n_taps < 1 || n_taps > MaxTaps || !valid_band(f_lo, f_hi)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    if (type != FirType::Bandpass && type != FirType::Bandstop) {
        return refused<Result>(DesignStatus::invalid_parameter); // one-cutoff types
    }

    size_t N = n_taps;
    if (type == FirType::Bandstop) {
        N = force_odd_length(n_taps, MaxTaps);
        if ((N % 2) == 0) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    }

    for (size_t n = 0; n < N; ++n) {
        const T h_hi = ideal_lowpass_tap<T>(n, N, f_hi);
        const T h_lo = ideal_lowpass_tap<T>(n, N, f_lo);
        const T w = fir_window_weight<T>(window, n, N);
        if (type == FirType::Bandpass) {
            // Ideal bandpass = LPF(f_hi) − LPF(f_lo)
            result.b[n] = (h_hi - h_lo) * w;
        } else {
            // Ideal bandstop = δ − bandpass = LPF(f_lo) + (δ − LPF(f_hi))
            result.b[n] = (h_lo - h_hi) * w;
        }
    }

    if (type == FirType::Bandstop) {
        const size_t alpha_i = (N - 1) / 2;
        result.b[alpha_i] += T{1};
    }

    const T f_pb = (type == FirType::Bandpass) ? ((f_lo + f_hi) / T{2}) : T{0};
    const T g = fir_passband_gain<MaxTaps, T>(result.b, N, f_pb);
    if (!scale_to_unit_gain(result.b, N, g)) {
        return refused<Result>(DesignStatus::singular);
    }

    result.n_taps = N;
    result.Ts = Ts;
    return set_status(result, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Designs a low-pass or a high-pass FIR from its cutoff.
 *
 * Designs a FIR filter with linear phase by the window method. It delays every frequency by the same
 * (N − 1)/2 samples, N being the number of taps, so a signal in the passband keeps its shape.
 *
 * This form designs a low-pass, the default, or a high-pass. The gain is exactly 1 at DC for a low-pass
 * and at Nyquist for a high-pass. A high-pass needs an odd number of taps: an even number becomes the
 * next odd one, or the one below where `MaxTaps` leaves no room. `n_taps` in the result says how many it
 * has.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kFir = design::fir<64>({.taps = 31, .cutoff = 100.0}, kTs); // 100 Hz low-pass at 1 kHz
 * static constinit Law<kFir, float> fir; // each tick: y = fir.step(x);
 * @endcode
 *
 * The result's `to_state_space()` is the filter as a discrete model, for its frequency response on the
 * host: `analysis::bode(kFir.to_state_space(), omega)`.
 *
 * @tparam MaxTaps The most taps the result can hold. `Law<kRes, T>` stores only the taps of the design.
 * @tparam T       Scalar type, deduced from Ts.
 * @param spec     The number of taps, the cutoff [Hz], Lowpass or Highpass, and the window.
 * @param Ts       The sample time [s], finite and positive.
 * @return The taps, their number, and the sample time (@ref FirResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the number of taps is not 1 to `MaxTaps`, the cutoff is not inside (0, Nyquist),
 *   or the type is Bandpass or Bandstop.
 * - `singular`: the gain the taps are scaled by is 0 to rounding, as for a high-pass of one tap.
 *
 * @par Algorithm
 * The taps are the impulse response of the ideal low-pass, truncated to @f$N@f$ taps and multiplied by the
 * window @f$w[n]@f$:
 * @f[
 *   h[n] = w[n]\,\frac{\sin\left(2 \pi f_c T_s\,(n - \alpha)\right)}{\pi\,(n - \alpha)},\qquad \alpha = \frac{N - 1}{2}.
 * @f]
 * A high-pass is @f$\delta[n - \alpha] - h[n]@f$, which needs @f$\alpha@f$ to be a whole number. A band-pass is
 * the difference of two low-passes, and a band-stop is @f$\delta[n - \alpha]@f$ less that band-pass.
 *
 * @note Compare with MATLAB®'s `fir1(N - 1, 2 * fc * Ts)`. `matlab::fir1` takes the order and Wn as MATLAB®
 *       does.
 * @see "Discrete-Time Signal Processing" (Oppenheim & Schafer), FIR window method
 */
template<size_t MaxTaps, typename T = double>
constexpr FirResult<MaxTaps, T> fir(const FirSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirResult<MaxTaps, T>>(DesignStatus::invalid_sample_time);
    }
    return detail::fir_cycles<MaxTaps, T>(spec.taps, spec.cutoff * Ts, spec.type, spec.window, Ts);
}

/** @brief Refuses a call without `Ts`. */
template<size_t MaxTaps, typename T = double>
constexpr auto fir(const FirSpec<T>& spec) {
    detail::refuse_without_ts<T>();
    return fir<MaxTaps>(spec, T{0});
}

/**
 * @brief Designs a band-pass or a band-stop FIR from the two edges of its band.
 *
 * The gain is exactly 1 at the middle of the band for a band-pass and at DC for a band-stop. A band-stop
 * needs an odd number of taps, as a high-pass does.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kBand = design::fir<64>(design::FirBandSpec{.taps = 51, .lower = 50.0, .upper = 150.0}, kTs);
 * static constinit Law<kBand, float> band; // each tick: y = band.step(x);
 * @endcode
 *
 * @tparam MaxTaps The most taps the result can hold. `Law<kRes, T>` stores only the taps of the design.
 * @tparam T       Scalar type, deduced from Ts.
 * @param spec     The number of taps, the edges of the band [Hz], Bandpass or Bandstop, and the window.
 * @param Ts       The sample time [s], finite and positive.
 * @return The taps, their number, and the sample time (@ref FirResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the number of taps is not 1 to `MaxTaps`, an edge is not inside (0, Nyquist), the
 *   lower edge is not below the upper one, or the type is Lowpass or Highpass.
 * - `singular`: the gain the taps are scaled by is 0 to rounding.
 */
template<size_t MaxTaps, typename T = double>
constexpr FirResult<MaxTaps, T> fir(const FirBandSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirResult<MaxTaps, T>>(DesignStatus::invalid_sample_time);
    }
    return detail::fir_cycles<MaxTaps, T>(spec.taps, spec.lower * Ts, spec.upper * Ts, spec.type, spec.window, Ts);
}

/** @brief Refuses a call without `Ts`. */
template<size_t MaxTaps, typename T = double>
constexpr auto fir(const FirBandSpec<T>& spec) {
    detail::refuse_without_ts<T>();
    return fir<MaxTaps>(spec, T{0});
}

} // namespace design

namespace detail {

/**
 * @brief Σₖ b[k]·x[newest − k] for k = 0 … n − 1, x a ring of n samples whose newest is at @p newest
 *
 * Two contiguous stretches of the ring, newest first: x[newest] down to x[0], then x[n − 1] down
 * to x[newest + 1], with k carrying on across both. The sum is in the order of one pass around the
 * ring, with no wrap test and no division per tap.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr T fir_dot(const damp::array<T, N>& b, const damp::array<T, N>& x, size_t newest, size_t n) {
    T      y = T{0};
    size_t k = 0;
    for (size_t j = newest + 1; j-- > 0; ++k) {
        y += b[k] * x[j];
    }
    for (size_t j = n; j-- > newest + 1; ++k) {
        y += b[k] * x[j];
    }
    return y;
}

} // namespace detail

namespace detail {

/** @brief A FirFilter's taps and its period: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<size_t MaxTaps, typename T, Checked C = Checked::at_run_time>
struct FirSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    size_t n_taps{1}; ///< How many are in force
    T      Ts{};      ///< [s] The sample time
    // b last in the set, and the set last in the filter: with a member after the taps g++ keeps a
    // counter in the tick's first loop, one more instruction a tap (checks/codegen/fir.cpp)
    damp::array<T, MaxTaps> b{}; ///< The taps, b[0] on the newest sample
};

/** @brief The taps of the design @p r in the scalar @p T, in storage for @p Capacity of them: nullopt for a failed one, one longer than that, a tap that is not finite, or a Ts that is not finite and positive. */
template<size_t Capacity, typename T, Checked C = Checked::at_run_time, size_t MaxTaps, typename U>
[[nodiscard]] constexpr damp::optional<FirSet<Capacity, T, C>> fir_set(const design::FirResult<MaxTaps, U>& r) {
    if (!r.success || r.n_taps < 1 || r.n_taps > Capacity || r.n_taps > MaxTaps) {
        return damp::nullopt;
    }
    FirSet<Capacity, T, C> set{.n_taps = r.n_taps, .Ts = static_cast<T>(r.Ts)};
    if (!damp::finite_positive(set.Ts)) {
        return damp::nullopt;
    }
    for (size_t i = 0; i < r.n_taps; ++i) {
        set.b[i] = static_cast<T>(r.b[i]);
        if (!damp::isfinite(set.b[i])) {
            return damp::nullopt;
        }
    }
    return set;
}

} // namespace detail

/**
 * @brief Runs a FIR filter, such as a low-pass with linear phase.
 *
 * Call `step(x)` once per sample period. `design::fir` designs the taps. To run taps of your own, fill a
 * `FirResult`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kFir = design::fir<64>({.taps = 31, .cutoff = 100.0}, kTs);
 *
 * static constinit Law<kFir, float> fir; // the taps are constants of the type, the delay line 31 samples
 * float y = fir.step(x);                 // once per sample
 *
 * static constinit FirFilter<64, float> tunable{kFir}; // the taps are members, which set_gains changes
 * @endcode
 *
 * The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed
 * does not compile where the filter is constant-evaluated, as above. At run time the filter outputs 0 and
 * valid() is false.
 *
 * @note The tick does not test its input. A sample that is not finite makes the output NaN until it has
 *       left the delay line, n_taps() samples later, or until reset(). Check the readings before the
 *       filter, with damp::isfinite.
 *
 * @par Algorithm
 * The output is the dot product of the taps and the last @f$N@f$ samples:
 * @f[
 *   y[n] = \sum_{k=0}^{N-1} b[k]\,x[n-k].
 * @f]
 *
 * @tparam MaxTaps The most taps it can run, and the length of its delay line.
 * @tparam T       Scalar type, float or double.
 * @tparam Gains   Where the taps live. Leave it out for members. `Law<kRes, T>` sets it to the constants of
 *                 its design.
 */
template<size_t MaxTaps, typename T = float, typename Gains = void>
class FirFilter {
    using Store = detail::gain_store_t<Gains, detail::FirSet<MaxTaps, T>>; ///< The taps' storage
    static constexpr bool kHeld = !Store::constant;                        ///< They are members: set_gains changes them

public:
    static_assert(MaxTaps >= 1, "FirFilter needs MaxTaps >= 1");

    /** @brief Constructs a filter with no design: it outputs 0 and is not valid() until set_gains installs one. */
    constexpr FirFilter() = default;

    /**
     * @brief Constructs the filter from its design, in any scalar and of any capacity whose taps fit.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the filter
     * outputs 0 and is not valid().
     */
    template<size_t M, typename U>
    constexpr FirFilter(const design::FirResult<M, U>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result)));
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    /** @brief Returns true when the filter runs a design, false when default-constructed or built from a design it refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns the taps in force and their sample time, as set_gains takes them.
     *
     * Its `success` is false while the filter is not valid().
     */
    constexpr design::FirResult<MaxTaps, T> gains() const {
        design::FirResult<MaxTaps, T> out{.b = k_->b, .n_taps = k_->n_taps, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Installs the taps of another design, in any scalar.
     *
     * A design with the same number of taps keeps the delay line. Another number clears it.
     *
     * @param result The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, one with more taps
     *         than MaxTaps, a tap that is not finite, or a Ts that is not finite and positive.
     */
    template<size_t M, typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::FirResult<M, U>& result) {
        const auto set = detail::fir_set<MaxTaps, T, Store::Set::checked>(result);
        if (!set) {
            return false;
        }
        const bool same_length = set->n_taps == k_->n_taps;
        k_.set = *set;
        valid_ = true;
        if (!same_length) {
            reset();
        }
        return true;
    }

    /** @brief Filters one sample and returns the output. */
    constexpr T step(T x) {
        if constexpr (MaxTaps == 1) {
            return k_->b[0] * x; // a gain reads no past sample
        } else {
            x_[write_] = x;
            const T y = detail::fir_dot(k_->b, x_, write_, k_->n_taps);
            write_ = detail::ring_next(write_, k_->n_taps - 1);
            return y;
        }
    }

    /** @brief Clears the delay line and keeps the taps. */
    constexpr void reset() {
        x_ = {};
        write_ = 0;
    }

    /**
     * @brief Fills the delay line with @p x, so that the filter starts at rest on it: a step(x) gives @p x times the sum of the taps, with no transient.
     *
     * @return True when it restarted. False, with nothing changed, for a value that is not finite.
     */
    [[nodiscard]] constexpr bool reset(T x) {
        if (!damp::isfinite(x)) {
            return false;
        }
        for (T& held : x_) {
            held = x;
        }
        write_ = 0;
        return true;
    }

    /** @brief Returns the number of taps in force. */
    [[nodiscard]] constexpr size_t n_taps() const { return k_->n_taps; }

    /** @brief Returns the tap b[k], or 0 for a k past the last one. */
    [[nodiscard]] constexpr T coefficient(size_t k) const {
        return (k < k_->n_taps) ? k_->b[k] : T{0};
    }

private:
    damp::array<T, MaxTaps> x_{}; ///< The delay line, a ring

    /** @brief It runs a design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};
    size_t                                                      write_{0}; ///< Its next slot
    [[no_unique_address]] Store                                 k_{};      ///< The taps: members, or no storage on a `constexpr` design's Law<kRes, T>

    // ---- the library's internals --------------------------------------------------------

    friend struct detail::Access; // a composite moves the point its input is taken about

    /** @brief Take the input, from the next tick on, as though it had always been @p dx higher: every sample in the delay line moves by dx. */
    constexpr void shift_inputs(T dx) {
        for (T& held : x_) {
            held += dx;
        }
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t MaxTaps, typename T>
FirFilter(const design::FirResult<MaxTaps, T>&) -> FirFilter<MaxTaps, T>;

namespace design {

/**
 * @struct NlmsSpec
 * @brief Sets the length and the adaptation rate of an NlmsFilter.
 *
 * A larger step size μ adapts faster and follows more noise, and 0 holds the weights.
 */
template<typename T = double>
struct NlmsSpec {
    size_t                   taps{0};                        ///< The number of weights, 1 to MaxTaps
    T                        step_size{static_cast<T>(0.5)}; ///< The step size μ, ≥ 0 and below 2 for stability, which set_gains does not check; left out, 0.5
    damp::type_identity_t<T> regularization{};               ///< ε, ≥ 0, in the input's units squared. It limits the step on a small input; left out, 0
};

} // namespace design

/**
 * @brief Runs a FIR filter that learns its weights from a desired signal (normalized LMS).
 *
 * Call `step(x, d)` once per sample period with the input x and the desired output d. The filter adapts its
 * weights so that its output follows d. Use it to identify the impulse response of a system (x is its
 * input, d its output), or to cancel interference (x is a reference for the interference, d the signal
 * that contains it, and last_error() the signal without it).
 *
 * There is no design. The filter starts with MaxTaps weights, all 0, and a step size of 0.5, which
 * set_gains changes. A larger step size adapts faster and follows more noise. Keep it below 2 for
 * stability, which set_gains does not check. `coefficients(Ts)` returns the weights as a design, which a
 * `FirFilter` runs without adapting.
 *
 * @code
 * NlmsFilter<32> canceller;
 * if (!canceller.set_gains({.taps = 16, .step_size = 0.1f, .regularization = 1e-6f})) { } // refused: nothing changed
 *
 * static_cast<void>(canceller.step(reference, measured)); // once per sample
 * float clean = canceller.last_error();
 * @endcode
 *
 * `set_gains` takes a `design::NlmsSpec`: `.taps`, the number of weights; `.step_size`, μ; and
 * `.regularization`, ε, in the input's units squared, which limits the step while the input is small.
 * With the default ε of 0 the adaptation does not depend on the scale of the input. A tick whose last
 * samples are all 0 leaves the weights as they are.
 *
 * @note The tick does not test its inputs. An x or a d that is not finite can make every weight NaN, until
 *       reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @par Algorithm
 * Each tick computes the output and its error, then moves the weights along the input:
 * @f[
 *   y[n] = \mathbf{b}^\top \mathbf{x},\qquad e[n] = d[n] - y[n],\qquad
 *   \mathbf{b} \leftarrow \mathbf{b} + \frac{\mu\,e[n]}{\varepsilon + \|\mathbf{x}\|^2}\,\mathbf{x},
 * @f]
 * where @f$\mathbf{x}@f$ holds the last samples of the input, the newest first.
 *
 * @see "Adaptive Filter Theory" (Haykin), NLMS algorithm
 *
 * @tparam MaxTaps The most weights it can have.
 * @tparam T       Scalar type, float or double.
 */
template<size_t MaxTaps, typename T = float>
class NlmsFilter {
public:
    static_assert(MaxTaps >= 1, "NlmsFilter needs MaxTaps >= 1");

    /** @brief Constructs a filter with MaxTaps weights, all 0, and a step size of 0.5. */
    constexpr NlmsFilter() = default;

    /** @brief Returns the length, the step size, and the regularization in force. */
    [[nodiscard]] constexpr design::NlmsSpec<T> gains() const { return gains_; }

    /**
     * @brief Sets the length, the step size, and the regularization.
     *
     * The same length keeps the weights and the delay line. Another length clears them.
     *
     * @param spec The settings (`design::NlmsSpec`).
     * @return True when they are set. False, with nothing changed, for a length that is not 1 to MaxTaps, or a
     *         step size or a regularization that is negative or not finite.
     */
    [[nodiscard]] constexpr bool set_gains(const design::NlmsSpec<T>& spec) {
        if (spec.taps < 1 || spec.taps > MaxTaps || !damp::finite_non_negative(spec.step_size) || !damp::finite_non_negative(spec.regularization)) {
            return false;
        }
        const bool same_length = spec.taps == gains_.taps;
        gains_ = spec;
        if (!same_length) {
            reset();
        }
        return true;
    }

    /**
     * @brief Filters one sample, then adapts the weights toward the desired output.
     *
     * @param x The input sample.
     * @param d The desired output for this sample.
     * @return The output, from the weights before they adapt.
     */
    constexpr T step(T x, T d) {
        x_[write_] = x;

        // y = b · x and ‖x‖², newest first in the ring's two stretches (as FirFilter's detail::fir_dot)
        T      y = T{0};
        T      power = T{0};
        size_t k = 0;
        for (size_t j = write_ + 1; j-- > 0; ++k) {
            y += b_[k] * x_[j];
            power += x_[j] * x_[j];
        }
        for (size_t j = gains_.taps; j-- > write_ + 1; ++k) {
            y += b_[k] * x_[j];
            power += x_[j] * x_[j];
        }

        const T e = d - y;
        const T denom = gains_.regularization + power;
        if (denom > T{0}) {
            const T step = (gains_.step_size * e) / denom;
            k = 0;
            for (size_t j = write_ + 1; j-- > 0; ++k) {
                b_[k] += step * x_[j];
            }
            for (size_t j = gains_.taps; j-- > write_ + 1; ++k) {
                b_[k] += step * x_[j];
            }
        }

        write_ = detail::ring_next(write_, gains_.taps - 1);
        last_error_ = e;
        return y;
    }

    /** @brief Clears the weights, the delay line, and the last error, and keeps the settings. */
    constexpr void reset() {
        b_ = {};
        x_ = {};
        write_ = 0;
        last_error_ = T{0};
    }

    /** @brief Returns the number of weights in force. */
    [[nodiscard]] constexpr size_t n_taps() const { return gains_.taps; }
    /** @brief Returns the error of the last tick, the desired output less the output. */
    [[nodiscard]] constexpr T last_error() const { return last_error_; }
    /** @brief Returns the weight of the sample k ticks ago, or 0 for a k past the last one. */
    [[nodiscard]] constexpr T coefficient(size_t k) const {
        return (k < gains_.taps) ? b_[k] : T{0};
    }

    /**
     * @brief Returns the weights as a design that a FirFilter runs.
     *
     * @param Ts The sample time of the design [s], which the adaptation does not need.
     * @return The weights as they are now (`design::FirResult`).
     */
    constexpr design::FirResult<MaxTaps, T> coefficients(T Ts) const {
        design::FirResult<MaxTaps, T> out{.n_taps = gains_.taps, .Ts = Ts};
        for (size_t i = 0; i < gains_.taps; ++i) {
            out.b[i] = b_[i];
        }
        return detail::set_status(out, design::DesignStatus::ok);
    }

private:
    damp::array<T, MaxTaps> b_{};
    damp::array<T, MaxTaps> x_{};
    design::NlmsSpec<T>     gains_{.taps = MaxTaps}; ///< The length, μ, and ε
    size_t                  write_{0};
    T                       last_error_{T{0}};
};

namespace detail {

/** @brief A FIR design deploys as FirFilter. On the Law and ::Tunable the delay line is the design's taps, no longer; ::Dense has its MaxTaps. */
template<size_t MaxTaps, typename U>
struct law_family<design::FirResult<MaxTaps, U>> : gain_set_family {
    /** @brief The delay line's length: the design's own taps on its structure, its capacity on members. */
    template<const auto& Res, typename Gains>
    [[nodiscard]] static consteval size_t capacity() {
        if constexpr (damp::is_same_v<Gains, void>) {
            return MaxTaps;
        } else {
            return damp::max(size_t{1}, Res.n_taps);
        }
    }
    template<const auto& Res, typename T, typename Gains>
    using runtime = FirFilter<capacity<Res, Gains>(), T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() { return fir_set<damp::max(size_t{1}, Res.n_taps), T, Checked::where_declared>(Res); }
};

} // namespace detail

} // namespace damp
