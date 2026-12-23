// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/filters/fir.hpp"

/**
 * @file fir_design.hpp
 * @brief The design behind design::fir and matlab::fir1: the windows, the ideal low-pass, and the taps
 *        from them at one cutoff or two
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/fir_types.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {
namespace design {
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
} // namespace design
} // namespace damp
