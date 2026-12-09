// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fir.hpp
 * @brief Direct-form FIR runtime and window-method coefficient design (`design::fir`)
 *
 * Example: low-pass FIR for a 1 kHz sample rate, 100 Hz cutoff
 * @code
 * #include "damp/filters/fir.hpp"
 * using namespace damp;
 *
 * constexpr double kTs = 1e-3;
 * constexpr auto des = design::fir<64>(31, 100.0, kTs, design::FirType::Lowpass, design::FirWindow::Hamming);
 * static constinit FirFilter<64, float> fir{des.as<float>()}; // a failed design does not compile
 * // In ISR: float y = fir(x);
 * @endcode
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps

namespace damp {
namespace design {

/**
 * @brief Ideal frequency-selective response for design::fir (and matlab::fir1)
 */
enum class FirType {
    Lowpass,  ///< Pass [0, fc], stop above fc to Nyquist
    Highpass, ///< Stop [0, fc], pass above fc to Nyquist
    Bandpass, ///< Pass [f_lo, f_hi]
    Bandstop  ///< Stop [f_lo, f_hi]
};

/**
 * @brief Window applied to the ideal truncated impulse response
 *
 * @see Oppenheim & Schafer, "Discrete-Time Signal Processing", window method
 */
enum class FirWindow {
    Rectangular, ///< w[n]= 1 (narrowest main lobe, highest sidelobes)
    Hann,        ///< raised-cosine, 0 endpoints (a.k.a. Hanning)
    Hamming,     ///< 0.54 − 0.46 cos (MATLAB® fir1 default)
    Blackman     ///< three-term cosine window
};

/**
 * @brief Window-method FIR design result
 *
 * Coefficients are stored b[0]…b[n_taps−1]with b[0]on the newest sample
 * (same convention as @ref FirFilter). Passband gain is normalized to ≈ 1.
 *
 * @tparam MaxTaps Storage capacity for coefficients
 * @tparam T       Scalar type
 */
template<size_t MaxTaps, typename T = double>
struct [[nodiscard]] FirDesignResult {
    damp::array<T, MaxTaps> b{};                                 ///< FIR coefficients (only first n_taps used)
    size_t                  n_taps{0};                           ///< Active length (1…MaxTaps when success)
    bool                    success{false};                      ///< status == DesignStatus::ok
    DesignStatus            status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Convert coefficients to a different scalar type
     * @tparam U Target scalar type
     */
    template<typename U>
    [[nodiscard]] constexpr FirDesignResult<MaxTaps, damp::remove_const_t<U>> as() const {
        FirDesignResult<MaxTaps, damp::remove_const_t<U>> out{};
        using O = damp::remove_const_t<U>;
        for (size_t i = 0; i < MaxTaps; ++i) {
            out.b[i] = static_cast<O>(b[i]);
        }
        out.n_taps = n_taps;
        out.success = success;
        out.status = status;
        return out;
    }
};

namespace detail {

/**
 * @brief Window weight w[n]for length @p N (order M = N−1)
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
 *   h_d[n]= 2 f_c \,\mathrm{sinc}\bigl(2 f_c (n-\alpha)\bigr),\quad
 *   \alpha = (N-1)/2,\quad
 *   \mathrm{sinc}(x)=\sin(\pi x)/(\pi x)
 * @f]
 * with the removable singularity @f$ h_d[\alpha]= 2 f_c @f$ when @f$ n = \alpha @f$.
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
 * @brief Scale taps b[0…N−1]so a measured gain @p g becomes 1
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
 * @brief The window design at a cutoff @p fc in cycles per sample, on (0, 0.5) (Nyquist 0.5): the one
 *        implementation behind design::fir and matlab::fir1
 *
 * Truncates the ideal impulse response to @p n_taps and multiplies it by the window. A Highpass
 * with an even @p n_taps takes the nearest odd length ≤ MaxTaps (Type I linear phase needs a
 * centre tap for spectral inversion). The taps are scaled so the passband-centre gain is 1.
 *
 * @return The taps; refused (invalid_parameter) on an out-of-range length or cutoff or a
 *         two-cutoff type, singular if the normalizing gain vanishes
 */
template<size_t MaxTaps, typename T>
[[nodiscard]] constexpr FirDesignResult<MaxTaps, T> fir_cycles(size_t n_taps, T fc, FirType type, FirWindow window) {
    using Result = FirDesignResult<MaxTaps, T>;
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
        // Spectral inversion: h_hp = δ[n−α]− h_lp  → exact DC zero when sum(h_lp)=1
        const size_t alpha_i = (N - 1) / 2;
        for (size_t n = 0; n < N; ++n) {
            result.b[n] = -result.b[n];
        }
        result.b[alpha_i] += T{1};

        // Unit gain at Nyquist (preserves the DC null)
        const T g = fir_passband_gain<MaxTaps, T>(result.b, N, static_cast<T>(0.5));
        if (!scale_to_unit_gain(result.b, N, g)) {
            return refused<Result>(DesignStatus::singular);
        }
    }

    result.n_taps = N;
    return set_status(result, DesignStatus::ok);
}

/**
 * @brief The window design at two cutoffs @p f_lo < @p f_hi in cycles per sample, on (0, 0.5):
 *        Bandpass or Bandstop, behind design::fir and matlab::fir1
 *
 * A Bandstop's length is forced odd (Type I). The passband-centre gain is 1 (a bandpass's midband,
 * a bandstop's DC).
 *
 * @return The taps; refused (invalid_parameter) on an out-of-range length or band or a
 *         single-cutoff type, singular if the normalizing gain vanishes
 */
template<size_t MaxTaps, typename T>
[[nodiscard]] constexpr FirDesignResult<MaxTaps, T> fir_cycles(size_t n_taps, T f_lo, T f_hi, FirType type, FirWindow window) {
    using Result = FirDesignResult<MaxTaps, T>;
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
    return set_status(result, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Window-method FIR design from a cutoff in Hz and the sample time
 *
 * Designs a linear-phase FIR by truncating the ideal impulse response and multiplying it by a
 * window, at the cutoff @p fc_hz of a filter sampled every @p Ts. A Highpass with an even
 * @p n_taps takes the nearest odd length ≤ MaxTaps (Type I linear phase needs a centre tap for
 * spectral inversion); Bandpass and Bandstop take two cutoffs. The taps are scaled so the
 * passband-centre gain is 1 (DC for a low-pass, Nyquist for a high-pass).
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kFir = design::fir<64>(31, 100.0, kTs);  // 31 taps, 100 Hz low-pass at 1 kHz
 * static constinit FirFilter<64, float> fir{kFir};        // a failed design does not compile
 * @endcode
 *
 * @note Compare with MATLAB®'s fir1(n_taps − 1, 2·fc_hz·Ts), spelled matlab::fir1 with its order
 *       and Wn (1 = Nyquist).
 * @see "Discrete-Time Signal Processing" (Oppenheim & Schafer), FIR window method
 *
 * @tparam MaxTaps Coefficient storage capacity
 * @tparam T       Scalar type (deduced from fc_hz and Ts)
 * @param n_taps   Number of taps (1…MaxTaps)
 * @param fc_hz    [Hz]Cutoff, 0 < fc_hz < 1/(2·Ts)
 * @param Ts       [s]Sample time (finite and positive)
 * @param type     Lowpass or Highpass (Bandpass and Bandstop take two cutoffs)
 * @param window   Window family (default Hamming)
 * @return FirDesignResult; refused with invalid_sample_time for a Ts that is not finite and
 *         positive, with invalid_parameter for an out-of-range length or cutoff or a two-cutoff
 *         type, and singular if the normalizing gain vanishes
 */
template<size_t MaxTaps, typename T = double>
[[nodiscard]] constexpr FirDesignResult<MaxTaps, T> fir(
    size_t    n_taps,
    T         fc_hz,
    T         Ts,
    FirType   type = FirType::Lowpass,
    FirWindow window = FirWindow::Hamming
) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirDesignResult<MaxTaps, T>>(DesignStatus::invalid_sample_time);
    }
    return detail::fir_cycles<MaxTaps, T>(n_taps, fc_hz * Ts, type, window);
}

/**
 * @brief Window-method FIR design with two cutoffs in Hz (Bandpass or Bandstop), @p f_lo_hz <
 *        @p f_hi_hz below 1/(2·Ts), sampled every @p Ts [s]; refused as the one-cutoff form
 */
template<size_t MaxTaps, typename T = double>
[[nodiscard]] constexpr FirDesignResult<MaxTaps, T> fir(
    size_t    n_taps,
    T         f_lo_hz,
    T         f_hi_hz,
    T         Ts,
    FirType   type = FirType::Bandpass,
    FirWindow window = FirWindow::Hamming
) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirDesignResult<MaxTaps, T>>(DesignStatus::invalid_sample_time);
    }
    return detail::fir_cycles<MaxTaps, T>(n_taps, f_lo_hz * Ts, f_hi_hz * Ts, type, window);
}

} // namespace design

namespace detail {

/**
 * @brief Σₖ b[k]·x[newest − k]for k = 0 … n − 1, x a ring of n samples whose newest is at @p newest
 *
 * Two contiguous stretches of the ring, newest first: x[newest]down to x[0], then x[n − 1]down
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

/**
 * @brief Direct-form FIR filter runtime (tapped delay line + dot product)
 *
 * Implements
 * @f[
 *   y[n]= \sum_{k=0}^{N-1} b[k]\,x[n-k]
 * @f]
 * with a fixed-capacity circular buffer. @p MaxTaps bounds storage at compile
 * time; the active length @p N may be set at runtime with @p N ≤ MaxTaps.
 *
 * Pair with @ref design::fir for coefficients, or
 * load an arbitrary coefficient array.
 *
 * @tparam MaxTaps Maximum number of taps (buffer capacity)
 * @tparam T       Scalar type (default float for embedded)
 */
template<size_t MaxTaps, typename T = float>
class FirFilter {
public:
    static_assert(MaxTaps >= 1, "FirFilter needs MaxTaps >= 1");

    /** @brief Zero output (single tap b0 = 0) until @ref init */
    constexpr FirFilter() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FirFilter(const design::FirDesignResult<MaxTaps, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FirFilter(result.template as<T>()) {}

    /** @brief Construct from a design result (at run time a failed design leaves zero taps, zero output; constant-evaluated, it does not compile) */
    constexpr FirFilter(const design::FirDesignResult<MaxTaps, T>& des) : FirFilter() { // NOLINT(google-explicit-constructor): assign-from-design
        if (!des.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(des.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        (void)init(des);
    }

    /**
     * @brief Load coefficients from a design result
     * @return true if des.success and length is valid
     */
    constexpr bool init(const design::FirDesignResult<MaxTaps, T>& des) {
        if (!des.success || des.n_taps < 1 || des.n_taps > MaxTaps) {
            return false;
        }
        return init(des.b, des.n_taps);
    }

    /**
     * @brief Load @p n coefficients from an array (clamped to [1, MaxTaps])
     * @param coeffs Coefficient array (at least @p n valid entries)
     * @param n      Active length
     * @return true if n is in range
     */
    constexpr bool init(const damp::array<T, MaxTaps>& coeffs, size_t n) {
        if (n < 1 || n > MaxTaps) {
            return false;
        }
        n_taps_ = n;
        for (size_t i = 0; i < n; ++i) {
            b_[i] = coeffs[i];
        }
        for (size_t i = n; i < MaxTaps; ++i) {
            b_[i] = T{0};
        }
        reset();
        return true;
    }

    /**
     * @brief Process one sample
     *
     * The taps run newest first in two contiguous stretches of the delay line, from the newest
     * sample down to x_[0], then from x_[N−1]down past the newest, the coefficients carrying on
     * across both: no wrap test and no division per tap, and the sum in the same order as one pass.
     */
    constexpr T operator()(T x) {
        x_[write_] = x;
        const T y = detail::fir_dot(b_, x_, write_, n_taps_);
        write_ = detail::ring_next(write_, n_taps_ - 1);
        return y;
    }

    /** @brief Clear the delay line (coefficients unchanged) */
    constexpr void reset() {
        x_ = {};
        write_ = 0;
    }

    [[nodiscard]] constexpr size_t n_taps() const { return n_taps_; }

    /** @brief Read coefficient b[k](0 if k ≥ n_taps) */
    [[nodiscard]] constexpr T coefficient(size_t k) const {
        return (k < n_taps_) ? b_[k] : T{0};
    }

private:
    damp::array<T, MaxTaps> b_{};
    damp::array<T, MaxTaps> x_{};
    size_t                  n_taps_{1};
    size_t                  write_{0};
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t MaxTaps, typename T>
FirFilter(const design::FirDesignResult<MaxTaps, T>&) -> FirFilter<MaxTaps, T>;

/**
 * @brief Normalized LMS adaptive FIR filter
 *
 * Updates coefficients each sample with the normalized LMS rule
 * @f[
 *   \mathbf{b} \leftarrow \mathbf{b} + \frac{\mu\,e[n]}
 *     {\varepsilon + \|\mathbf{x}\|^2}\,\mathbf{x},\quad
 *   e[n]= d[n]- \mathbf{b}^\top\mathbf{x}
 * @f]
 * where @p d is the desired response and @p x is the tapped input vector.
 * Useful for system identification, adaptive noise cancellation, and line
 * enhancement. With the default ε = 0 the update is independent of the input
 * scale; a sample whose tapped input is all zero leaves the weights unchanged.
 *
 * @tparam MaxTaps Maximum taps
 * @tparam T       Scalar type
 *
 * @see "Adaptive Filter Theory" (Haykin), NLMS algorithm
 */
template<size_t MaxTaps, typename T = float>
class NlmsFilter {
public:
    static_assert(MaxTaps >= 1, "NlmsFilter needs MaxTaps >= 1");

    constexpr NlmsFilter() = default;

    /**
     * @brief Configure length and step size
     * @param n_taps Active taps (clamped to [1, MaxTaps])
     * @param mu     Step size, typically in (0, 2) for NLMS stability
     * @param eps    Regularization ε ≥ 0 in the input's units squared (default 0; a negative value means 0)
     */
    constexpr void init(size_t n_taps, T mu = static_cast<T>(0.5), T eps = T{0}) {
        n_taps_ = damp::clamp(n_taps, size_t{1}, MaxTaps);
        mu_ = mu;
        eps_ = (eps > T{0}) ? eps : T{0};
        reset();
    }

    /**
     * @brief Filter @p x toward desired @p d; update weights; return output y
     *
     * @param x Input sample (pushed into the tapped delay line)
     * @param d Desired response for this sample
     * @return Filter output y = bᵀx before the weight update
     */
    constexpr T operator()(T x, T d) {
        x_[write_] = x;

        // y = b · x and ‖x‖², newest first in the ring's two stretches (as FirFilter's detail::fir_dot)
        T      y = T{0};
        T      power = T{0};
        size_t k = 0;
        for (size_t j = write_ + 1; j-- > 0; ++k) {
            y += b_[k] * x_[j];
            power += x_[j] * x_[j];
        }
        for (size_t j = n_taps_; j-- > write_ + 1; ++k) {
            y += b_[k] * x_[j];
            power += x_[j] * x_[j];
        }

        const T e = d - y;
        const T denom = eps_ + power;
        if (denom > T{0}) {
            const T step = (mu_ * e) / denom;
            k = 0;
            for (size_t j = write_ + 1; j-- > 0; ++k) {
                b_[k] += step * x_[j];
            }
            for (size_t j = n_taps_; j-- > write_ + 1; ++k) {
                b_[k] += step * x_[j];
            }
        }

        write_ = detail::ring_next(write_, n_taps_ - 1);
        last_error_ = e;
        return y;
    }

    /** @brief Zero coefficients and delay line */
    constexpr void reset() {
        b_ = {};
        x_ = {};
        write_ = 0;
        last_error_ = T{0};
    }

    [[nodiscard]] constexpr size_t n_taps() const { return n_taps_; }
    [[nodiscard]] constexpr T      last_error() const { return last_error_; }
    [[nodiscard]] constexpr T      coefficient(size_t k) const {
        return (k < n_taps_) ? b_[k] : T{0};
    }

    /** @brief Copy coefficients into a fixed FIR (freeze adaptation) */
    [[nodiscard]] constexpr design::FirDesignResult<MaxTaps, T> coefficients() const {
        design::FirDesignResult<MaxTaps, T> out{};
        for (size_t i = 0; i < n_taps_; ++i) {
            out.b[i] = b_[i];
        }
        out.n_taps = n_taps_;
        return detail::set_status(out, design::DesignStatus::ok);
    }

private:
    damp::array<T, MaxTaps> b_{};
    damp::array<T, MaxTaps> x_{};
    size_t                  n_taps_{MaxTaps};
    size_t                  write_{0};
    T                       mu_{static_cast<T>(0.5)};
    T                       eps_{T{0}};
    T                       last_error_{T{0}};
};

} // namespace damp
