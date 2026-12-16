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
 * constexpr auto des = design::fir<64>({.taps = 31, .cutoff = 100.0, .window = design::FirWindow::Hamming}, kTs);
 * static constinit FirFilter<64, float> fir{des.as<float>()}; // a failed design does not compile
 * // In ISR: float y = fir.step(x);
 * @endcode
 */


#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/systems/state_space.hpp"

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
    Rectangular, ///< w[n] = 1 (narrowest main lobe, highest sidelobes)
    Hann,        ///< raised-cosine, 0 endpoints (a.k.a. Hanning)
    Hamming,     ///< 0.54 − 0.46 cos (MATLAB® fir1 default)
    Blackman     ///< three-term cosine window
};

/**
 * @struct FirSpec
 * @brief Sets a low-pass or high-pass FIR: its length, its cutoff and its window.
 */
template<typename T = double>
struct FirSpec {
    size_t    taps{0};                    ///< The number of taps, 1 to MaxTaps: more are steeper and later, by (taps − 1)/2 samples
    T         cutoff{};                   ///< [Hz] The cutoff, > 0 and below Nyquist
    FirType   type{FirType::Lowpass};     ///< Lowpass (left out) or Highpass
    FirWindow window{FirWindow::Hamming}; ///< The window (left out, Hamming)
};

/**
 * @struct FirBandSpec
 * @brief Sets a band-pass or band-stop FIR: its length, its band and its window.
 */
template<typename T = double>
struct FirBandSpec {
    size_t    taps{0};                    ///< The number of taps, 1 to MaxTaps
    T         lower{};                    ///< [Hz] The band's lower edge, > 0
    T         upper{};                    ///< [Hz] Its upper edge, above the lower one and below Nyquist
    FirType   type{FirType::Bandpass};    ///< Bandpass (left out) or Bandstop
    FirWindow window{FirWindow::Hamming}; ///< The window (left out, Hamming)
};

/**
 * @brief Window-method FIR design result
 *
 * Coefficients are stored b[0]…b[n_taps−1] with b[0] on the newest sample
 * (same convention as @ref FirFilter). Passband gain is normalized to ≈ 1.
 *
 * @tparam MaxTaps Storage capacity for coefficients
 * @tparam T       Scalar type
 */
template<size_t MaxTaps, typename T = double>
struct [[nodiscard]] FirResult {
    damp::array<T, MaxTaps> b{};                                 ///< FIR coefficients (only first n_taps used)
    size_t                  n_taps{0};                           ///< Active length (1…MaxTaps when success)
    T                       Ts{};                                ///< [s] The sample time, > 0
    bool                    success{false};                      ///< status == DesignStatus::ok
    DesignStatus            status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Convert coefficients to a different scalar type
     * @tparam U Target scalar type
     */
    template<typename U>
    [[nodiscard]] constexpr FirResult<MaxTaps, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief The filter as a discrete state-space block: the last MaxTaps − 1 inputs as its state. */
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
[[nodiscard]] constexpr FirResult<MaxTaps, T> fir_cycles(size_t n_taps, T fc, FirType type, FirWindow window, T Ts) {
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
        // Spectral inversion: h_hp = δ[n−α] − h_lp  → exact DC zero when sum(h_lp)=1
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
[[nodiscard]] constexpr FirResult<MaxTaps, T> fir_cycles(size_t n_taps, T f_lo, T f_hi, FirType type, FirWindow window, T Ts) {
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
 * @brief Window-method FIR design from a cutoff in Hz and the sample time
 *
 * Designs a linear-phase FIR by truncating the ideal impulse response and multiplying it by a
 * window, at the cutoff of a filter sampled every @p Ts. A Highpass with an even
 * number of taps takes the nearest odd length ≤ MaxTaps (Type I linear phase needs a centre tap for
 * spectral inversion); Bandpass and Bandstop take a FirBandSpec. The taps are scaled so the
 * passband-centre gain is 1 (DC for a low-pass, Nyquist for a high-pass).
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kFir = design::fir<64>({.taps = 31, .cutoff = 100.0}, kTs);  // 31 taps, 100 Hz low-pass at 1 kHz
 * static constinit FirFilter<64, float> fir{kFir};        // a failed design does not compile
 * @endcode
 *
 * @note Compare with MATLAB®'s fir1(n_taps − 1, 2·cutoff·Ts), spelled matlab::fir1 with its order
 *       and Wn (1 = Nyquist).
 * @see "Discrete-Time Signal Processing" (Oppenheim & Schafer), FIR window method
 *
 * @tparam MaxTaps Coefficient storage capacity
 * @tparam T       Scalar type (deduced from Ts)
 * @param spec     The length, the cutoff, the type and the window
 * @param Ts       [s] Sample time (finite and positive)
 * @return FirResult; refused with invalid_sample_time for a Ts that is not finite and
 *         positive, with invalid_parameter for an out-of-range length or cutoff or a two-cutoff
 *         type, and singular if the normalizing gain vanishes
 */
template<size_t MaxTaps, typename T = double>
[[nodiscard]] constexpr FirResult<MaxTaps, T> fir(const FirSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirResult<MaxTaps, T>>(DesignStatus::invalid_sample_time);
    }
    return detail::fir_cycles<MaxTaps, T>(spec.taps, spec.cutoff * Ts, spec.type, spec.window, Ts);
}

/**
 * @brief Window-method FIR design of a band in Hz (Bandpass or Bandstop), sampled every @p Ts [s]:
 *        `design::fir<64>(design::FirBandSpec{.taps = 51, .lower = 50.0, .upper = 150.0}, kTs)`;
 *        refused as the one-cutoff form
 */
template<size_t MaxTaps, typename T = double>
[[nodiscard]] constexpr FirResult<MaxTaps, T> fir(const FirBandSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirResult<MaxTaps, T>>(DesignStatus::invalid_sample_time);
    }
    return detail::fir_cycles<MaxTaps, T>(spec.taps, spec.lower * Ts, spec.upper * Ts, spec.type, spec.window, Ts);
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
template<size_t MaxTaps, typename T, bool Checked = false>
struct FirSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    size_t n_taps{1}; ///< How many are in force
    T      Ts{};      ///< [s] The sample time
    // b last in the set, and the set last in the filter: with a member after the taps g++ keeps a
    // counter in the tick's first loop, one more instruction a tap (checks/codegen/fir.cpp)
    damp::array<T, MaxTaps> b{}; ///< The taps, b[0] on the newest sample
};

/** @brief The taps of the design @p r in the scalar @p T, in storage for @p Capacity of them: nullopt for a failed one, one longer than that, a tap that is not finite, or a Ts that is not finite and positive. */
template<size_t Capacity, typename T, bool Checked = false, size_t MaxTaps, typename U>
[[nodiscard]] constexpr damp::optional<FirSet<Capacity, T, Checked>> fir_set(const design::FirResult<MaxTaps, U>& r) {
    if (!r.success || r.n_taps < 1 || r.n_taps > Capacity || r.n_taps > MaxTaps) {
        return damp::nullopt;
    }
    FirSet<Capacity, T, Checked> set{.n_taps = r.n_taps, .Ts = static_cast<T>(r.Ts)};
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
 * @brief Direct-form FIR filter runtime (tapped delay line + dot product)
 *
 * Implements
 * @f[
 *   y[n] = \sum_{k=0}^{N-1} b[k]\,x[n-k]
 * @f]
 * with a fixed-capacity circular buffer. @p MaxTaps bounds storage at compile
 * time; the active length @p N may be set at runtime with @p N ≤ MaxTaps.
 *
 * Pair with @ref design::fir for coefficients, or
 * load an arbitrary coefficient array.
 *
 * @note A sample that is not finite is filtered as it is, with no test on the tick: the output is NaN until it has left the delay line, n_taps() samples later, or until reset(). The application checks its readings, with damp::isfinite.
 *
 * @tparam MaxTaps Maximum number of taps (buffer capacity)
 * @tparam T       Scalar type (default float for embedded)
 * @tparam Gains Where the coefficients live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<size_t MaxTaps, typename T = float, typename Gains = void>
class FirFilter {
    using Store = detail::gain_store_t<Gains, detail::FirSet<MaxTaps, T>>; ///< The taps' storage
    static constexpr bool kHeld = !Store::constant;                        ///< They are members: set_gains changes them

public:
    static_assert(MaxTaps >= 1, "FirFilter needs MaxTaps >= 1");

    /** @brief Zero output (a single tap b0 = 0), and not valid(), until it is assigned a design or set_gains installs one. */
    constexpr FirFilter() = default;

    /** @brief From a design result in any scalar, of any capacity its taps fit. A design set_gains refuses does not compile when constant-evaluated; at run time it leaves a zero tap, zero output, and the filter is not valid(). */
    template<size_t M, typename U>
    constexpr FirFilter(const design::FirResult<M, U>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result)));
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    /** @brief Whether it runs a design: false default-constructed, and on one it refused, whose output is 0. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief The taps in force and their period, as set_gains takes them: a failed design where the filter is not valid(). */
    [[nodiscard]] constexpr design::FirResult<MaxTaps, T> gains() const {
        design::FirResult<MaxTaps, T> out{.b = k_->b, .n_taps = k_->n_taps, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief [s] The period its design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Install the taps of another design, in any scalar: of the same length the delay line is
     *        kept, of another it is cleared
     * @return false, nothing changed, for a failed design, one longer than MaxTaps, a tap that is
     *         not finite, or a Ts that is not finite and positive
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

    /**
     * @brief Process one sample
     *
     * The taps run newest first in two contiguous stretches of the delay line, from the newest
     * sample down to x_[0], then from x_[N−1] down past the newest, the coefficients carrying on
     * across both: no wrap test and no division per tap, and the sum in the same order as one pass.
     */
    constexpr T step(T x) {
        x_[write_] = x;
        const T y = detail::fir_dot(k_->b, x_, write_, k_->n_taps);
        write_ = detail::ring_next(write_, k_->n_taps - 1);
        return y;
    }

    /** @brief Clear the delay line (coefficients unchanged) */
    constexpr void reset() {
        x_ = {};
        write_ = 0;
    }

    [[nodiscard]] constexpr size_t n_taps() const { return k_->n_taps; }

    /** @brief Read coefficient b[k] (0 if k ≥ n_taps) */
    [[nodiscard]] constexpr T coefficient(size_t k) const {
        return (k < k_->n_taps) ? k_->b[k] : T{0};
    }

private:
    damp::array<T, MaxTaps>                                     x_{};          ///< The delay line, a ring
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false}; ///< It runs a design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
    size_t                                                      write_{0};     ///< Its next slot
    [[no_unique_address]] Store                                 k_{};          ///< The taps: members, or no storage on a `constexpr` design's Law<kRes, T>
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t MaxTaps, typename T>
FirFilter(const design::FirResult<MaxTaps, T>&) -> FirFilter<MaxTaps, T>;

namespace design {

/**
 * @struct NlmsSpec
 * @brief Sets a normalized LMS filter: how many weights it learns and how fast.
 *
 * NlmsFilter's gains and set_gains read and write it.
 */
template<typename T = double>
struct NlmsSpec {
    size_t                   taps{0};                        ///< The number of weights, 1 to MaxTaps
    T                        step_size{static_cast<T>(0.5)}; ///< The step size μ, ≥ 0, below 2 for stability: larger adapts faster and follows more noise, 0 holds the weights; left out, 0.5
    damp::type_identity_t<T> regularization{};               ///< ε, ≥ 0 in the input's units squared: it bounds the step on a small input; left out, 0
};

} // namespace design

/**
 * @brief Normalized LMS adaptive FIR filter
 *
 * Updates coefficients each sample with the normalized LMS rule
 * @f[
 *   \mathbf{b} \leftarrow \mathbf{b} + \frac{\mu\,e[n]}
 *     {\varepsilon + \|\mathbf{x}\|^2}\,\mathbf{x},\quad
 *   e[n] = d[n] - \mathbf{b}^\top\mathbf{x}
 * @f]
 * where @p d is the desired response and @p x is the tapped input vector.
 * Useful for system identification, adaptive noise cancellation, and line
 * enhancement. With the default ε = 0 the update is independent of the input
 * scale; a sample whose tapped input is all zero leaves the weights unchanged.
 *
 * It is a primitive with no design: it learns its weights, and set_gains(spec) sets how many and how
 * fast (MaxTaps at μ = 0.5 until then). coefficients(Ts) freezes them as a design a FirFilter runs.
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

    /** @brief The length, the step size and the regularization in force. */
    [[nodiscard]] constexpr design::NlmsSpec<T> gains() const { return gains_; }

    /**
     * @brief Set the length, the step size and the regularization: at the same length the weights and
     *        the delay line are kept, at another they are cleared
     * @return false, nothing changed, for a length outside 1 to MaxTaps, or a step size or a
     *         regularization that is negative or not finite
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
     * @brief Filter @p x toward desired @p d; update weights; return output y
     *
     * @param x Input sample (pushed into the tapped delay line)
     * @param d Desired response for this sample
     * @return Filter output y = bᵀx before the weight update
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

    /** @brief Zero coefficients and delay line */
    constexpr void reset() {
        b_ = {};
        x_ = {};
        write_ = 0;
        last_error_ = T{0};
    }

    [[nodiscard]] constexpr size_t n_taps() const { return gains_.taps; }
    [[nodiscard]] constexpr T      last_error() const { return last_error_; }
    [[nodiscard]] constexpr T      coefficient(size_t k) const {
        return (k < gains_.taps) ? b_[k] : T{0};
    }

    /** @brief The weights as they are now, as the design a FirFilter runs at the period @p Ts [s], which the adaptation does not need. */
    [[nodiscard]] constexpr design::FirResult<MaxTaps, T> coefficients(T Ts) const {
        design::FirResult<MaxTaps, T> out{.n_taps = gains_.taps, .Ts = Ts};
        for (size_t i = 0; i < gains_.taps; ++i) {
            out.b[i] = b_[i];
        }
        return detail::set_status(out, design::DesignStatus::ok);
    }

private:
    damp::array<T, MaxTaps> b_{};
    damp::array<T, MaxTaps> x_{};
    design::NlmsSpec<T>     gains_{.taps = MaxTaps}; ///< The length, μ and ε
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
    [[nodiscard]] static constexpr auto gain_set() { return fir_set<damp::max(size_t{1}, Res.n_taps), T, true>(Res); }
};

} // namespace detail

} // namespace damp
