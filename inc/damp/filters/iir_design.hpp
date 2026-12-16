// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file iir_design.hpp
 * @brief Designs of IIR filters from a spec in Hz: first-order and second-order shapes, Butterworth
 *        low-pass and high-pass of any order, and to_coeffs from a model
 *
 * The runtimes and the results they run are in filters/first_order_section.hpp, filters/biquad.hpp and
 * filters/lowpass.hpp, which this header exports: a runtime's own header reaches no design.
 */

#include "damp/backend.hpp"
#include "damp/design/model_result.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/biquad.hpp"              // IWYU pragma: export
#include "damp/filters/first_order_section.hpp" // IWYU pragma: export
#include "damp/filters/lowpass.hpp"             // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

namespace damp {
namespace design {

/**
 * @defgroup filters Filter Design
 * @brief IIR/FIR coefficient design and related discrete filter helpers
 *
 * Functions for designing common filters used in control systems.
 * Filters can be designed in continuous-time or discrete-time, with
 * compile-time and runtime support through constexpr evaluation. Runtime
 * filter objects live in the sibling filter headers in this folder.
 */

// ---- What the designs take ---------------------------------------------------

/**
 * @struct CutoffSpec
 * @brief Sets the cutoff of a first-order or a Butterworth design, whose Q follows from its order.
 */
template<typename T = double>
struct CutoffSpec {
    T cutoff{}; ///< [Hz] The −3 dB frequency, > 0 and below Nyquist where the design is sampled
};

/** @brief CutoffSpec{…}: the scalar is its first field's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
CutoffSpec(T) -> CutoffSpec<detail::literal_scalar_t<T>>;

/**
 * @struct SecondOrderSpec
 * @brief Sets a second-order low-pass's or high-pass's cutoff and quality factor.
 */
template<typename T = double>
struct SecondOrderSpec {
    T                        cutoff{};                         ///< [Hz] The corner ω₀/2π, > 0 and below Nyquist where the design is sampled
    damp::type_identity_t<T> Q{damp::numbers::inv_sqrt2_v<T>}; ///< The quality factor, > 0; left out, 1/√2, the Butterworth response
};

/** @brief SecondOrderSpec{…}: the scalar is its first field's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
SecondOrderSpec(T) -> SecondOrderSpec<detail::literal_scalar_t<T>>;
/** @brief The same, with the field after it. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
SecondOrderSpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> SecondOrderSpec<detail::literal_scalar_t<T>>;

/**
 * @struct ResonanceSpec
 * @brief Sets the center and quality factor of a notch, a band-pass or an all-pass.
 *
 * The −3 dB bandwidth of a notch or a band-pass is center/Q, sampled or not. A sampled one needs it
 * below Nyquist, as it needs the center.
 */
template<typename T = double>
struct ResonanceSpec {
    T                        center{}; ///< [Hz] The center frequency, > 0 and below Nyquist where the design is sampled
    damp::type_identity_t<T> Q{};      ///< The quality factor, > 0: higher is narrower
};

/** @brief ResonanceSpec{…}: the scalar is its first field's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
ResonanceSpec(T) -> ResonanceSpec<detail::literal_scalar_t<T>>;
/** @brief The same, with the field after it. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
ResonanceSpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> ResonanceSpec<detail::literal_scalar_t<T>>;

/**
 * @struct EqualizerSpec
 * @brief Sets a peaking or shelving section: where it acts, by how much and how sharply.
 */
template<typename T = double>
struct EqualizerSpec {
    T                        frequency{};                      ///< [Hz] The peak's center or the shelf's corner, > 0 and below Nyquist
    damp::type_identity_t<T> gain_db{};                        ///< [dB] The gain at the peak or on the shelf: positive boosts, negative cuts
    damp::type_identity_t<T> Q{damp::numbers::inv_sqrt2_v<T>}; ///< The quality factor, > 0: higher is narrower; left out, 1/√2
};

/** @brief EqualizerSpec{…}: the scalar is its first field's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
EqualizerSpec(T) -> EqualizerSpec<detail::literal_scalar_t<T>>;
/** @brief The same, with the field after it. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
EqualizerSpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> EqualizerSpec<detail::literal_scalar_t<T>>;
/** @brief The same, with the field after it. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
EqualizerSpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>, damp::type_identity_t<detail::literal_scalar_t<T>>) -> EqualizerSpec<detail::literal_scalar_t<T>>;

// ---- Coefficients from a model ---------------------------------------------

/**
 * @brief Convert StateSpace system to first-order DSP coefficients
 *
 * Assumes the system is first-order (1 state). If continuous-time, discretizes first.
 *
 * @param sys State-space system
 * @param Ts Sample time (only used if sys is continuous)
 * @return FirstOrderSectionResult\<T\> DSP coefficients
 */
template<typename T = float>
[[nodiscard]] constexpr FirstOrderSectionResult<T> to_coeffs(const StateSpace<1, 1, 1, T>& sys, T Ts = T{0}) {
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::invalid_sample_time); // no time domain
    }
    StateSpace<1, 1, 1, T> sys_d = sys;
    if (sys.is_continuous()) {
        if (!damp::finite_positive(Ts)) {
            return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::invalid_sample_time);
        }
        auto opt = discretize(sys, Ts, DiscretizationMethod::Tustin);
        if (!opt) {
            return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::singular);
        }
        sys_d = *opt;
    }

    return FirstOrderSectionResult<T>{
        .b0 = sys_d.D(0, 0),
        .b1 = (sys_d.C(0, 0) * sys_d.B(0, 0)) - (sys_d.D(0, 0) * sys_d.A(0, 0)),
        .a1 = -sys_d.A(0, 0),
        .Ts = sys_d.Ts,
    };
}

/**
 * @brief Convert TransferFunction to first-order DSP coefficients
 *
 * Assumes the transfer function is first-order. Discretizes using bilinear transform.
 *
 * @param tf Transfer function
 * @param Ts Sample time
 * @return FirstOrderSectionResult\<T\> DSP coefficients
 */
template<typename T = float>
[[nodiscard]] constexpr FirstOrderSectionResult<T> to_coeffs(const TransferFunction<1, 2, T>& tf, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::invalid_sample_time);
    }
    const auto sys_c = tf.to_state_space();
    if (!sys_c) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::singular);
    }
    const auto sys_d = discretize(*sys_c, Ts, DiscretizationMethod::Tustin);
    if (!sys_d) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::singular);
    }
    return to_coeffs(*sys_d);
}

/**
 * @brief Convert a proper first-order TransferFunction to DSP coefficients (Tustin)
 *
 * @param tf Transfer function (highest power of s first)
 * @param Ts Sample time [s]
 * @return FirstOrderSectionResult\<T\> DSP coefficients; refused if @p Ts ≤ 0 (invalid_sample_time) or the realization fails (singular)
 */
template<typename T = float>
[[nodiscard]] constexpr FirstOrderSectionResult<T> to_coeffs(const TransferFunction<2, 2, T>& tf, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::invalid_sample_time);
    }
    const auto sys_c = tf.to_state_space();
    if (!sys_c) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::singular);
    }
    const auto sys_d = discretize(*sys_c, Ts, DiscretizationMethod::Tustin);
    if (!sys_d) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::singular);
    }
    return to_coeffs(*sys_d);
}

/**
 * @brief Convert StateSpace system to second-order DSP coefficients
 *
 * Assumes the system is second-order (2 states). If continuous-time, discretizes first.
 *
 * @param sys State-space system
 * @param Ts Sample time (only used if sys is continuous)
 * @return BiquadResult\<T\> DSP coefficients
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> to_coeffs(const StateSpace<2, 1, 1, T>& sys, T Ts = T{0}) {
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return detail::refused<BiquadResult<T>>(DesignStatus::invalid_sample_time); // no time domain
    }
    StateSpace<2, 1, 1, T> sys_d = sys;
    if (sys.is_continuous()) {
        if (!damp::finite_positive(Ts)) {
            return detail::refused<BiquadResult<T>>(DesignStatus::invalid_sample_time);
        }
        auto opt = discretize(sys, Ts, DiscretizationMethod::Tustin);
        if (!opt) {
            return detail::refused<BiquadResult<T>>(DesignStatus::singular);
        }
        sys_d = *opt;
    }

    const T A00 = sys_d.A(0, 0);
    const T A01 = sys_d.A(0, 1);
    const T A10 = sys_d.A(1, 0);
    const T A11 = sys_d.A(1, 1);
    const T B_0 = sys_d.B(0, 0);
    const T B_1 = sys_d.B(1, 0);
    const T C0 = sys_d.C(0, 0);
    const T C1 = sys_d.C(0, 1);
    const T D0 = sys_d.D(0, 0);

    // H(z) = D + C·adj(zI−A)·B / det(zI−A). Denominator is the characteristic
    // polynomial (a1 = −trace, a2 = det); the numerator is the full expansion,
    // not just C·B — the D·trace / D·det and cross terms matter whenever D ≠ 0
    // (e.g. any Tustin-discretized system).
    const T a1 = -(A00 + A11);
    const T a2 = (A00 * A11) - (A01 * A10);
    return BiquadResult<T>{
        .b0 = D0,
        .b1 = (C0 * B_0) + (C1 * B_1) + (D0 * a1),
        .b2 = (D0 * a2) + (C0 * ((A01 * B_1) - (A11 * B_0))) + (C1 * ((A10 * B_0) - (A00 * B_1))),
        .a1 = a1,
        .a2 = a2,
        .Ts = sys_d.Ts,
    };
}

/**
 * @brief Convert TransferFunction to second-order DSP coefficients
 *
 * Assumes the transfer function is second-order. Discretizes using bilinear transform.
 *
 * @param tf Transfer function
 * @param Ts Sample time
 * @return BiquadResult\<T\> DSP coefficients
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> to_coeffs(const TransferFunction<3, 3, T>& tf, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<BiquadResult<T>>(DesignStatus::invalid_sample_time);
    }
    const auto sys_c = tf.to_state_space();
    if (!sys_c) {
        return detail::refused<BiquadResult<T>>(DesignStatus::singular);
    }
    const auto sys_d = discretize(*sys_c, Ts, DiscretizationMethod::Tustin);
    if (!sys_d) {
        return detail::refused<BiquadResult<T>>(DesignStatus::singular);
    }
    return to_coeffs(*sys_d);
}

// ---- Shared helpers --------------------------------------------------------

namespace detail {
/**
 * @brief True when @p f [Hz] is strictly inside (0, Nyquist) for sample time @p Ts.
 *
 * Nyquist = 1/(2·Ts). Invalid designs are refused (no division by zero / NaN poles).
 */
template<typename T>
[[nodiscard]] constexpr bool valid_cutoff(T f, T Ts) {
    return damp::finite_positive(Ts) && damp::finite_positive(f) && ((T{2} * f * Ts) < T{1});
}

/** @brief Why a discrete design was refused: invalid_sample_time if @p Ts is the cause, else invalid_parameter. */
template<typename T>
[[nodiscard]] constexpr DesignStatus cutoff_status(T Ts) {
    return ((Ts > T{0}) && damp::isfinite(Ts)) ? DesignStatus::invalid_parameter : DesignStatus::invalid_sample_time;
}

/** @brief A model refused for an out-of-domain parameter (fc ≤ 0, Q ≤ 0, ζ ≤ 0, delay < 0). */
template<typename Result>
[[nodiscard]] constexpr Result invalid() {
    return refused<Result>(DesignStatus::invalid_parameter);
}

template<typename T>
[[nodiscard]] constexpr bool valid_Q(T Q) {
    return damp::finite_positive(Q);
}

/**
 * @brief Prewarped bilinear gain k = ω / tan(ω·Ts/2), ω = 2π·f
 *
 * With s ← k·(1 − z⁻¹)/(1 + z⁻¹) the analog response at ω lands exactly on the
 * digital frequency ω (plain Tustin, k = 2/Ts, compresses it toward DC). Requires
 * valid_cutoff(f, Ts).
 */
template<typename T>
[[nodiscard]] constexpr T prewarped_bilinear_gain(T f, T Ts) {
    const T omega = T{2} * damp::numbers::pi_v<T> * f;
    return omega / damp::tan(omega * Ts / T{2});
}

/**
 * @brief α = tan(π·bw·Ts) of a sampled resonance of −3 dB bandwidth bw = center/Q, on the denominator
 *        1 + α, −2cosω₀, 1 − α: nullopt where the center or the bandwidth is not inside (0, Nyquist)
 *
 * The two half-power frequencies of such a section are 2·atan(α) apart [rad/sample] wherever the center
 * is, so this α gives the bandwidth exactly. The cookbook's α = sin ω₀ / (2Q) gives it only far below
 * Nyquist, and a quarter less at a fifth of the sample rate.
 *
 * @see "Discrete-Time Signal Processing" (Oppenheim and Schafer, 3rd ed., 2010), §7.1.2, the bilinear map
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> resonance_alpha(const ResonanceSpec<T>& spec, T Ts) {
    if (!valid_cutoff(spec.center, Ts) || !valid_Q(spec.Q) || !valid_cutoff(spec.center / spec.Q, Ts)) {
        return damp::nullopt;
    }
    return damp::tan(damp::numbers::pi_v<T> * (spec.center / spec.Q) * Ts);
}

// Biquad (second-order IIR) designs from the RBJ audio-EQ cookbook formulas: the discrete
// notch, band-pass and second-order high-pass, and the EQ section at the end.
//
// Coefficients use the normalized difference equation
//   y[n] = b0·x[n] + b1·x[n-1] + b2·x[n-2] − a1·y[n-1] − a2·y[n-2]
// matching BiquadResult and the Biquad runtime. Frequencies are designed
// directly in the digital domain: ω₀ = 2π·f·Ts. Quality factor Q controls
// bandwidth (BW in octaves ≈ asinh(1/2Q)·2/ln2 near ω₀); larger Q is narrower.
template<typename T>
[[nodiscard]] constexpr BiquadResult<T> normalize_biquad(T b0, T b1, T b2, T a0, T a1, T a2, T Ts) {
    // Every caller's a0 is a sum of positive terms (> 0 for valid f/Q/gain): the degenerate
    // zero is refused, and a spec so extreme that a coefficient overflows T.
    if (!damp::isfinite(a0)) {
        return refused<BiquadResult<T>>(DesignStatus::invalid_parameter);
    }
    if (!(damp::abs(a0) > T{0})) {
        return refused<BiquadResult<T>>(DesignStatus::singular);
    }
    const T               inv = T{1} / a0;
    const BiquadResult<T> out{.b0 = b0 * inv, .b1 = b1 * inv, .b2 = b2 * inv, .a1 = a1 * inv, .a2 = a2 * inv, .Ts = Ts};
    const bool            finite = damp::isfinite(out.b0) && damp::isfinite(out.b1) && damp::isfinite(out.b2) && damp::isfinite(out.a1) && damp::isfinite(out.a2);
    return finite ? out : refused<BiquadResult<T>>(DesignStatus::invalid_parameter);
}

/** @brief The cookbook's A = 10^(gain/40) of an equalizer's gain [dB]: nullopt for a gain that is not finite, or past what A holds in T (pow saturates at T's largest value, or gives 0). */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> shelf_amplitude(T gain_db) {
    if (!damp::isfinite(gain_db)) {
        return damp::nullopt;
    }
    const T A = damp::pow(T{10}, gain_db / T{40});
    return (damp::finite_positive(A) && A < damp::numeric_limits<T>::max()) ? damp::optional<T>{A} : damp::nullopt;
}
} // namespace detail

// ---- First-order low-pass --------------------------------------------------

/**
 * @brief First-order low-pass filter design (continuous-time)
 *
 * H(s) = 1 / (τs + 1) with τ = 1/(2π fc) (unit DC gain, pole at −1/τ).
 * Coefficients are highest power of s first.
 * A cutoff fc ≤ 0 is refused with DesignStatus::invalid_parameter.
 *
 * @param spec The cutoff
 * @return TransferFunctionResult<2, 2, T> with the continuous-time transfer function; refused (invalid_parameter) for an out-of-domain input
 */
template<typename T = double>
[[nodiscard]] constexpr TransferFunctionResult<2, 2, T> lowpass_1st(const CutoffSpec<T>& spec) {
    const T fc = spec.cutoff;
    if (!damp::finite_positive(fc)) {
        return detail::invalid<TransferFunctionResult<2, 2, T>>();
    }
    const T tau = T{1} / (T{2} * damp::numbers::pi_v<T> * fc);
    // num = 1, den = τs + 1  →  H = 1/(τs+1)
    return detail::designed(TransferFunction<2, 2, T>{{T{0}, T{1}}, {tau, T{1}}});
}

/**
 * @brief First-order low-pass filter design
 *
 * Bilinear (Tustin) discretization of H(s) = ωc/(s + ωc), prewarped so the
 * −3 dB corner sits exactly at @p fc. Returns DSP coefficients ready for runtime use.
 *
 * @param spec The cutoff
 * @param Ts Sample time [s] (must be > 0)
 * @return FirstOrderSectionResult\<T\> DSP coefficients; refused (invalid_parameter / invalid_sample_time) if @p fc / @p Ts invalid, or fc so far below the sample rate that 1 + a1 rounds to 0 in T
 * @note Compare with MATLAB®'s butter(1, 2*fc*Ts).
 */
template<typename T = float>
[[nodiscard]] constexpr FirstOrderSectionResult<T> lowpass_1st(const CutoffSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    if (!detail::valid_cutoff(fc, Ts)) {
        return detail::refused<FirstOrderSectionResult<T>>(detail::cutoff_status(Ts));
    }
    // Bilinear: s ← k (1 − z⁻¹)/(1 + z⁻¹), k prewarped to ωc.
    // Pole gives a1; numerator is forced to unit DC by construction so
    // (b0 + b1) = (1 + a1) holds under -ffast-math reassociation (same pattern
    // as lowpass_2nd).
    const T omega_c = T{2} * damp::numbers::pi_v<T> * fc;
    const T k = detail::prewarped_bilinear_gain(fc, Ts);
    const T denom = omega_c + k;

    const T a1 = (omega_c - k) / denom;
    const T dc_sum = detail::dc_denominator(a1, T{0}); // = b0 + b1 for H(1) = 1
    if (!damp::finite_positive(dc_sum)) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::invalid_parameter);
    }
    return FirstOrderSectionResult<T>{
        .b0 = dc_sum / T{2},
        .b1 = dc_sum / T{2},
        .a1 = a1,
        .Ts = Ts,
    };
}

// ---- First-order high-pass -------------------------------------------------

/**
 * @brief First-order high-pass filter design (continuous-time)
 *
 * H(s) = s / (s + ωc) with ωc = 2π fc (DC gain 0, high-frequency gain 1).
 * Coefficients are highest power of s first.
 * A cutoff fc ≤ 0 is refused with DesignStatus::invalid_parameter.
 *
 * @param spec The cutoff
 * @return TransferFunctionResult<2, 2, T> with the continuous-time transfer function; refused (invalid_parameter) for an out-of-domain input
 * @note Compare with MATLAB®'s butter(1, 2*pi*fc, 'high', 's').
 * @see highpass_1st({.cutoff = fc}, Ts) for the discrete Tustin coefficient form
 */
template<typename T = double>
[[nodiscard]] constexpr TransferFunctionResult<2, 2, T> highpass_1st(const CutoffSpec<T>& spec) {
    const T fc = spec.cutoff;
    if (!damp::finite_positive(fc)) {
        return detail::invalid<TransferFunctionResult<2, 2, T>>();
    }
    const T omega_c = T{2} * damp::numbers::pi_v<T> * fc;
    // num = s, den = s + ωc  →  H = s/(s+ωc)
    return detail::designed(TransferFunction<2, 2, T>{{T{1}, T{0}}, {T{1}, omega_c}});
}

/**
 * @brief First-order high-pass filter design (Tustin / bilinear)
 *
 * Discrete form of H(s) = s / (s + ωc), ωc = 2π·fc, prewarped so the −3 dB
 * corner sits exactly at @p fc. Pair with @ref FirstOrderSection or a first-order
 * difference equation. Invalid @p fc / @p Ts are refused.
 *
 * @param spec The cutoff
 * @param Ts Sample time [s] (> 0)
 * @return FirstOrderSectionResult\<T\> DSP coefficients
 * @note Compare with MATLAB®'s butter(1, 2*fc*Ts, 'high').
 * @see lowpass_1st()
 */
template<typename T = float>
[[nodiscard]] constexpr FirstOrderSectionResult<T> highpass_1st(const CutoffSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    if (!detail::valid_cutoff(fc, Ts)) {
        return detail::refused<FirstOrderSectionResult<T>>(detail::cutoff_status(Ts));
    }
    // Prewarped bilinear of H(s) = s/(s+ωc). Pin a1 from the pole; force exact
    // DC null (b1 = −b0) and unit Nyquist gain H(−1) = 1 by construction:
    //   (b0 − b1)/(1 − a1) = 1 with b1 = −b0  ⇒  b0 = (1 − a1)/2.
    const T omega_c = T{2} * damp::numbers::pi_v<T> * fc;
    const T k = detail::prewarped_bilinear_gain(fc, Ts);
    const T denom = omega_c + k;
    const T a1 = (omega_c - k) / denom;
    const T b0 = (T{1} - a1) / T{2};
    return FirstOrderSectionResult<T>{
        .b0 = b0,
        .b1 = -b0,
        .a1 = a1,
        .Ts = Ts,
    };
}

// ---- Second-order low-pass -------------------------------------------------

/**
 * @brief Second-order low-pass filter design (continuous-time)
 *
 * H(s) = ω₀² / (s² + (ω₀/Q) s + ω₀²), ω₀ = 2π fc (damping ratio ζ = 1/(2Q)).
 * Coefficients are highest power of s first (den[0] = 1: monic s²).
 *
 * A trailing Ts, `lowpass_2nd({.cutoff = fc, .Q = Q}, Ts)`, is the discrete (Tustin) coefficient form.
 *
 * @param spec The cutoff and Q
 * @return TransferFunctionResult<3, 3, T> with the continuous-time transfer function; refused (invalid_parameter) for an out-of-domain input
 */
template<typename T = double>
[[nodiscard]] constexpr TransferFunctionResult<3, 3, T> lowpass_2nd(const SecondOrderSpec<T>& spec) {
    const T fc = spec.cutoff;
    const T Q = spec.Q;
    if (!damp::finite_positive(fc) || !detail::valid_Q(Q)) {
        return detail::invalid<TransferFunctionResult<3, 3, T>>();
    }
    const T omega_0 = T{2} * damp::numbers::pi_v<T> * fc;
    const T omega_0_sq = omega_0 * omega_0;
    const T omega_over_Q = omega_0 / Q;

    return detail::designed(TransferFunction<3, 3, T>{
        {T{0}, T{0}, omega_0_sq},        // num: ω₀²
        {T{1}, omega_over_Q, omega_0_sq} // den: s² + (ω₀/Q) s + ω₀²
    });
}

/**
 * @brief Second-order low-pass filter design
 *
 * Bilinear discretization of H(s) = ω₀² / (s² + (ω₀/Q)s + ω₀²), prewarped at
 * @p fc so the digital response at fc equals the analog one (−3 dB for the
 * Butterworth Q = 1/√2). Equivalent to the RBJ cookbook low-pass.
 *
 * Far below the sample rate 1 + a1 + a2 ≈ (2π·fc·Ts)² is what is left of terms of size 2, and in
 * float it rounds away below about fc·Ts = 1e-4: such a design is refused. A little above that, a
 * section designed in double and deployed in float is off at DC (15 % at 1e-4), so design it in float,
 * or use @ref lowpass, which keeps its DC gain through the cast.
 *
 * @param spec The cutoff and Q
 * @param Ts Sample time [s] (> 0)
 * @return BiquadResult\<T\> DSP coefficients; refused (invalid_parameter / invalid_sample_time) if arguments invalid, or 1 + a1 + a2 is not positive in T
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> lowpass_2nd(const SecondOrderSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    const T Q = spec.Q;
    if (!detail::valid_cutoff(fc, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    // Discretize H(s) = ω₀² / (s² + (ω₀/Q)s + ω₀²) with the bilinear transform
    // s ← k·(1 − z⁻¹)/(1 + z⁻¹), k prewarped to ω₀. Clearing (1 + z⁻¹)² gives a
    // numerator proportional to (1 + z⁻¹)² (tap shape 1 : 2 : 1) over a
    // denominator with a0 = k² + (ω₀/Q)k + ω₀².
    const T omega_0 = T{2} * damp::numbers::pi_v<T> * fc;
    const T k = detail::prewarped_bilinear_gain(fc, Ts);
    const T k_sq = k * k;
    const T omega_0_sq = omega_0 * omega_0;
    const T omega_over_Q = omega_0 / Q;

    const T a0 = k_sq + omega_over_Q * k + omega_0_sq;

    const T a1 = (T{2} * omega_0_sq - T{2} * k_sq) / a0;
    const T a2 = (k_sq - omega_over_Q * k + omega_0_sq) / a0;

    // The numerator is ω₀²·(1 + z⁻¹)², so the taps are in fixed ratio 1 : 2 : 1 and
    // their only free parameter is the overall scale. Pin that scale from the
    // unit-DC-gain identity H(1) = 1 ⇔ (b0 + b1 + b2) = (1 + a1 + a2): deriving the
    // taps from that sum makes unity DC gain hold *by construction*, so it survives
    // -ffast-math reassociation in downstream builds instead of depending on the raw
    // bilinear numerator/denominator terms cancelling exactly.
    const T dc_sum = detail::dc_denominator(a1, a2);
    if (!damp::finite_positive(dc_sum)) {
        return detail::refused<BiquadResult<T>>(DesignStatus::invalid_parameter);
    }
    return BiquadResult<T>{
        .b0 = dc_sum / T{4},
        .b1 = dc_sum / T{2},
        .b2 = dc_sum / T{4},
        .a1 = a1,
        .a2 = a2,
        .Ts = Ts,
    };
}

// ---- Second-order high-pass ------------------------------------------------

/**
 * @brief Second-order high-pass filter design (continuous-time)
 *
 * H(s) = s² / (s² + (ω₀/Q) s + ω₀²), ω₀ = 2π fc.
 * Coefficients are highest power of s first (den[0] = 1: monic s²).
 *
 * A trailing Ts, `highpass_2nd({.cutoff = fc, .Q = Q}, Ts)`, is the discrete (RBJ) coefficient form.
 *
 * @param spec The cutoff and Q
 * @return TransferFunctionResult<3, 3, T> with the continuous-time transfer function; refused (invalid_parameter) for an out-of-domain input
 * @note Compare with MATLAB®'s butter(2, 2*pi*fc, 'high', 's') (Q = 1/√2).
 * @see highpass_2nd({.cutoff = fc, .Q = Q}, Ts) for the discrete RBJ coefficient form
 */
template<typename T = double>
[[nodiscard]] constexpr TransferFunctionResult<3, 3, T> highpass_2nd(const SecondOrderSpec<T>& spec) {
    const T fc = spec.cutoff;
    const T Q = spec.Q;
    if (!damp::finite_positive(fc) || !detail::valid_Q(Q)) {
        return detail::invalid<TransferFunctionResult<3, 3, T>>();
    }
    const T omega_0 = T{2} * damp::numbers::pi_v<T> * fc;
    const T omega_0_sq = omega_0 * omega_0;
    const T omega_over_Q = omega_0 / Q;

    return detail::designed(TransferFunction<3, 3, T>{
        {T{1}, T{0}, T{0}},              // num: s²
        {T{1}, omega_over_Q, omega_0_sq} // den: s² + (ω₀/Q) s + ω₀²
    });
}

/**
 * @brief Second-order high-pass filter (RBJ).
 *
 * Counterpart to lowpass_2nd, parameterized by Q
 * (= 1 / 2ζ); the default Q = 1/√2 is the maximally-flat (Butterworth) response.
 *
 * @param spec The cutoff and Q
 * @param Ts Sample time [s]
 * @return BiquadResult\<T\> normalized biquad coefficients
 * @see lowpass_2nd()
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> highpass_2nd(const SecondOrderSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    const T Q = spec.Q;
    if (!detail::valid_cutoff(fc, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const T w0 = T{2} * damp::numbers::pi_v<T> * fc * Ts;
    const auto [s, c] = damp::sincos(w0);
    const T alpha = s / (T{2} * Q);
    // RBJ highpass: num taps ∝ (1+cos) · {1, −2, 1} → exact DC null by shape.
    // Normalize a0; DC identity H(1) = 0 holds independent of -ffast-math.
    const T b0 = (T{1} + c) / T{2};
    return detail::normalize_biquad<T>(b0, -(T{1} + c), b0, T{1} + alpha, T{-2} * c, T{1} - alpha, Ts);
}

// ---- Band-pass -------------------------------------------------------------

/**
 * @brief Second-order band-pass filter design (continuous-time)
 *
 * H(s) = (ω₀/Q) s / (s² + (ω₀/Q) s + ω₀²), ω₀ = 2π f0 (unit gain at ω₀).
 * Coefficients are highest power of s first (den[0] = 1: monic s²).
 * A trailing Ts, `bandpass({.center = f0, .Q = Q}, Ts)`, is the discrete (RBJ) coefficient form.
 *
 * @param spec The center frequency and Q
 * @return TransferFunctionResult<3, 3, T> with the continuous-time transfer function; refused (invalid_parameter) for an out-of-domain input
 * @note Compare with MATLAB®'s iirpeak analog prototype (constant 0 dB peak).
 * @see bandpass({.center = f0, .Q = Q}, Ts) for the discrete RBJ coefficient form
 */
template<typename T = double>
[[nodiscard]] constexpr TransferFunctionResult<3, 3, T> bandpass(const ResonanceSpec<T>& spec) {
    const T f0 = spec.center;
    const T Q = spec.Q;
    if (!damp::finite_positive(f0) || !detail::valid_Q(Q)) {
        return detail::invalid<TransferFunctionResult<3, 3, T>>();
    }
    const T omega_0 = T{2} * damp::numbers::pi_v<T> * f0;
    const T omega_0_sq = omega_0 * omega_0;
    const T omega_over_Q = omega_0 / Q;

    return detail::designed(TransferFunction<3, 3, T>{
        {T{0}, omega_over_Q, T{0}},      // num: (ω₀/Q) s
        {T{1}, omega_over_Q, omega_0_sq} // den: s² + (ω₀/Q) s + ω₀²
    });
}

/**
 * @brief Second-order band-pass filter (constant 0 dB peak gain).
 *
 * Passes a band around f0 (gain → 1 at f0), rejecting DC and high frequencies. Its −3 dB bandwidth
 * is f0/Q at any center:
 *
 *     H(z) = α(1 − z⁻²) / ((1 + α) − 2cosω₀ z⁻¹ + (1 − α) z⁻²),
 *     ω₀ = 2π·f0·Ts,  α = tan(π·f0·Ts/Q)
 *
 * @note Compare with MATLAB®'s iirpeak(w0, bw).
 * @param spec The center frequency and Q
 * @param Ts Sample time [s]
 * @return BiquadResult\<T\> normalized biquad coefficients; refused (invalid_parameter / invalid_sample_time) where the center or f0/Q is not inside (0, Nyquist)
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> bandpass(const ResonanceSpec<T>& spec, T Ts) {
    const auto alpha = detail::resonance_alpha(spec, Ts);
    if (!alpha) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const T c = damp::cos(T{2} * damp::numbers::pi_v<T> * spec.center * Ts);
    return detail::normalize_biquad<T>(*alpha, T{0}, -*alpha, T{1} + *alpha, T{-2} * c, T{1} - *alpha, Ts);
}

// ---- Notch (band-reject) ---------------------------------------------------

/**
 * @brief Second-order band-reject (notch) filter design (continuous-time)
 *
 * H(s) = (s² + ω₀²) / (s² + (ω₀/Q) s + ω₀²), ω₀ = 2π f0 (null at ω₀, unit DC/HF).
 * Coefficients are highest power of s first (den[0] = 1: monic s²).
 * A trailing Ts, `notch({.center = f0, .Q = Q}, Ts)`, is the discrete (RBJ) coefficient form.
 *
 * @param spec The center frequency and Q
 * @return TransferFunctionResult<3, 3, T> with the continuous-time transfer function; refused (invalid_parameter) for an out-of-domain input
 * @note Compare with MATLAB®'s iirnotch analog prototype.
 * @see notch({.center = f0, .Q = Q}, Ts) for the discrete RBJ coefficient form
 */
template<typename T = double>
[[nodiscard]] constexpr TransferFunctionResult<3, 3, T> notch(const ResonanceSpec<T>& spec) {
    const T f0 = spec.center;
    const T Q = spec.Q;
    if (!damp::finite_positive(f0) || !detail::valid_Q(Q)) {
        return detail::invalid<TransferFunctionResult<3, 3, T>>();
    }
    const T omega_0 = T{2} * damp::numbers::pi_v<T> * f0;
    const T omega_0_sq = omega_0 * omega_0;
    const T omega_over_Q = omega_0 / Q;

    return detail::designed(TransferFunction<3, 3, T>{
        {T{1}, T{0}, omega_0_sq},        // num: s² + ω₀²
        {T{1}, omega_over_Q, omega_0_sq} // den: s² + (ω₀/Q) s + ω₀²
    });
}

/**
 * @brief Second-order band-reject (notch) filter.
 *
 * Rejects a narrow band around f0 (gain → 0 at f0) while passing the rest
 * (gain → 1). Its −3 dB bandwidth is f0/Q at any center. Transfer function:
 *
 *     H(z) = (1 − 2cosω₀ z⁻¹ + z⁻²) / ((1 + α) − 2cosω₀ z⁻¹ + (1 − α) z⁻²),
 *     ω₀ = 2π·f0·Ts,  α = tan(π·f0·Ts/Q)
 *
 * @note Compare with MATLAB®'s iirnotch(w0, bw).
 * @param spec The center frequency and Q
 * @param Ts Sample time [s]
 * @return BiquadResult\<T\> normalized biquad coefficients; refused (invalid_parameter / invalid_sample_time) where the center or f0/Q is not inside (0, Nyquist)
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> notch(const ResonanceSpec<T>& spec, T Ts) {
    const auto alpha = detail::resonance_alpha(spec, Ts);
    if (!alpha) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const T c = damp::cos(T{2} * damp::numbers::pi_v<T> * spec.center * Ts);
    return detail::normalize_biquad<T>(T{1}, T{-2} * c, T{1}, T{1} + *alpha, T{-2} * c, T{1} - *alpha, Ts);
}

// ---- All-pass --------------------------------------------------------------

/**
 * @brief Second-order all-pass filter design (continuous-time)
 *
 * H(s) = (s² − (ω₀/Q) s + ω₀²) / (s² + (ω₀/Q) s + ω₀²), ω₀ = 2π f0.
 * |H(jω)| = 1 for all ω; phase lags through 180° around ω₀ (Q sets the slope).
 * Coefficients are highest power of s first (den[0] = 1: monic s²).
 *
 * @param spec The center frequency and Q
 * @return TransferFunctionResult<3, 3, T> with the continuous-time transfer function; refused (invalid_parameter) for an out-of-domain input
 * @note Compare with MATLAB®'s tf([1, −ω₀/Q, ω₀²], [1, ω₀/Q, ω₀²]).
 * @see allpass({.center = f0, .Q = Q}, Ts) for the discrete RBJ coefficient form
 */
template<typename T = double>
[[nodiscard]] constexpr TransferFunctionResult<3, 3, T> allpass(const ResonanceSpec<T>& spec) {
    const T f0 = spec.center;
    const T Q = spec.Q;
    if (!damp::finite_positive(f0) || !detail::valid_Q(Q)) {
        return detail::invalid<TransferFunctionResult<3, 3, T>>();
    }
    const T omega_0 = T{2} * damp::numbers::pi_v<T> * f0;
    const T omega_0_sq = omega_0 * omega_0;
    const T omega_over_Q = omega_0 / Q;

    return detail::designed(TransferFunction<3, 3, T>{
        {T{1}, -omega_over_Q, omega_0_sq}, // num: s² − (ω₀/Q) s + ω₀²
        {T{1}, omega_over_Q, omega_0_sq}   // den: s² + (ω₀/Q) s + ω₀²
    });
}

/**
 * @brief Second-order all-pass filter (RBJ cookbook), phase −180° at f0
 *
 * RBJ all-pass at ω₀ = 2π f0 Ts, α = sin ω₀ / (2Q): the bilinear map of allpass(ResonanceSpec{.center = f0, .Q = Q})
 * prewarped at f0, so the phase is −180° exactly at @p f0. The numerator is the normalized
 * denominator mirrored (b0 = a2, b1 = a1, b2 = 1), so |H| = 1 at every frequency holds for
 * the rounded coefficients too.
 *
 * @param spec The center frequency and Q
 * @param Ts Sample time [s] (> 0)
 * @return BiquadResult\<T\> DSP coefficients; refused (invalid_parameter / invalid_sample_time) if arguments invalid
 * @see allpass(ResonanceSpec{.center = f0, .Q = Q}) for the continuous prototype
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> allpass(const ResonanceSpec<T>& spec, T Ts) {
    const T f0 = spec.center;
    const T Q = spec.Q;
    if (!detail::valid_cutoff(f0, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto [s, c] = damp::sincos(T{2} * damp::numbers::pi_v<T> * f0 * Ts);
    const T alpha = s / (T{2} * Q);
    // Fenced, so the numerator holds these two values: under -ffast-math clang may divide once for
    // b0 and b1 and again, with a reciprocal estimate, for a1 and a2.
    const T a1 = detail::assoc_barrier((T{-2} * c) / (T{1} + alpha));
    const T a2 = detail::assoc_barrier((T{1} - alpha) / (T{1} + alpha));
    return BiquadResult<T>{.b0 = a2, .b1 = a1, .b2 = T{1}, .a1 = a1, .a2 = a2, .Ts = Ts};
}
// ---- Butterworth low-pass and high-pass of order N --------------------------

namespace detail {

/** @brief Qₖ of the Butterworth pair k (1 ≤ k ≤ N/2): 1 / (2 sin((2k − 1)π / 2N)). */
template<typename T>
[[nodiscard]] constexpr T butterworth_Q(size_t k, size_t N) {
    return T{1} / (T{2} * damp::sin(static_cast<T>((2 * k) - 1) * damp::numbers::pi_v<T> / static_cast<T>(2 * N)));
}

/** @brief A first-order section as a BiquadResult, b₂ = a₂ = 0. */
template<typename T>
[[nodiscard]] constexpr BiquadResult<T> first_order_section(const FirstOrderSectionResult<T>& c) {
    return BiquadResult<T>{.b0 = c.b0, .b1 = c.b1, .b2 = T{0}, .a1 = c.a1, .a2 = T{0}, .Ts = c.Ts, .success = c.success, .status = c.status};
}

} // namespace detail

/**
 * @brief Nth-order Butterworth low-pass at cutoff @p fc as second-order sections, any order
 *
 * Each section is the prewarped Tustin @ref lowpass_2nd at the same corner, Qₖ = 1/(2 sin((2k − 1)π/2N)),
 * with a @ref lowpass_1st section for odd N, so the cascade is MATLAB®'s butter(N, 2·fc·Ts) and the
 * −3 dB corner lands on @p fc. The sections run from the lowest Q to the highest ('up'), each with
 * unity DC gain.
 *
 * @code
 * constexpr float kTs = 1.0f / 10000.0f;
 * static constinit BiquadCascade<3, float> lpf{design::lowpass_sections<6>({.cutoff = 200.0f}, kTs)};
 * @endcode
 *
 * @note Compare with MATLAB®'s [z, p, k] = butter(N, 2*fc*Ts); sos = zp2sos(z, p, k).
 *
 * @tparam N Filter order (≥ 1)
 * @param spec The cutoff
 * @param Ts [s] Sample time, > 0
 * @return ⌈N/2⌉ sections; invalid_sample_time if Ts ≤ 0, invalid_parameter if fc is outside (0, Nyquist)
 */
template<size_t N, typename T = double>
    requires(N >= 1)
[[nodiscard]] constexpr SecondOrderSectionsResult<(N + 1) / 2, T> lowpass_sections(const CutoffSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    using Result = SecondOrderSectionsResult<(N + 1) / 2, T>;
    if (!detail::valid_cutoff(fc, Ts)) {
        return detail::refused<Result>(detail::cutoff_status(Ts));
    }
    Result out{.Ts = Ts};
    size_t s = 0;
    if constexpr (N % 2 == 1) {
        out.sections[s++] = detail::first_order_section(lowpass_1st({.cutoff = fc}, Ts));
    }
    for (size_t k = N / 2; k >= 1; --k) {
        out.sections[s++] = lowpass_2nd({.cutoff = fc, .Q = detail::butterworth_Q<T>(k, N)}, Ts);
    }
    for (const auto& c : out.sections) {
        if (!c.success) {
            return detail::refused<Result>(c.status);
        }
    }
    return detail::set_status(out, DesignStatus::ok);
}

/**
 * @brief Nth-order Butterworth high-pass at cutoff @p fc as second-order sections, any order
 *
 * The high-pass counterpart of `lowpass_sections`: @ref highpass_2nd sections at
 * the Butterworth Qₖ and a @ref highpass_1st section for odd N, each with unity gain at Nyquist.
 *
 * @note Compare with MATLAB®'s [z, p, k] = butter(N, 2*fc*Ts, 'high'); sos = zp2sos(z, p, k).
 *
 * @tparam N Filter order (≥ 1)
 * @param spec The cutoff
 * @param Ts [s] Sample time, > 0
 * @return ⌈N/2⌉ sections; invalid_sample_time if Ts ≤ 0, invalid_parameter if fc is outside (0, Nyquist)
 */
template<size_t N, typename T = double>
    requires(N >= 1)
[[nodiscard]] constexpr SecondOrderSectionsResult<(N + 1) / 2, T> highpass_sections(const CutoffSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    using Result = SecondOrderSectionsResult<(N + 1) / 2, T>;
    if (!detail::valid_cutoff(fc, Ts)) {
        return detail::refused<Result>(detail::cutoff_status(Ts));
    }
    Result out{.Ts = Ts};
    size_t s = 0;
    if constexpr (N % 2 == 1) {
        out.sections[s++] = detail::first_order_section(highpass_1st({.cutoff = fc}, Ts));
    }
    for (size_t k = N / 2; k >= 1; --k) {
        out.sections[s++] = highpass_2nd({.cutoff = fc, .Q = detail::butterworth_Q<T>(k, N)}, Ts);
    }
    for (const auto& c : out.sections) {
        if (!c.success) {
            return detail::refused<Result>(c.status);
        }
    }
    return detail::set_status(out, DesignStatus::ok);
}

namespace detail {

/** @brief p(x)·(x² + c₁x + c₂), or p(x)·(x + c₁) for c₂ = 0, highest power first: @p p holds the product so far and zeros after it. */
template<size_t N, typename T>
constexpr void multiply_section(damp::array<T, N>& p, T c1, T c2) {
    for (size_t k = N - 1; k >= 1; --k) {
        p[k] += (c1 * p[k - 1]) + ((k >= 2) ? c2 * p[k - 2] : T{0});
    }
}

} // namespace detail

/**
 * @brief Nth-order Butterworth low-pass filter design (continuous-time)
 *
 * H(s) = ω_cᴺ / B(s), ω_c = 2π fc, B the product of s² + (ω_c/Qₖ)s + ω_c², Qₖ = 1/(2 sin((2k − 1)π/2N)),
 * and of s + ω_c for an odd N. Coefficients are highest power of s first, den[0] = 1. A trailing
 * Ts, `lowpass<N>({.cutoff = fc}, Ts)`, is the discrete direct form.
 *
 * @tparam N Filter order (1–4)
 * @param spec The cutoff
 * @return TransferFunctionResult<N + 1, N + 1, T>; refused (invalid_parameter) if fc is not finite and positive
 * @note Compare with MATLAB®'s butter(N, 2*pi*fc, 's').
 */
template<size_t N, typename T = double>
    requires(N >= 1 && N <= 4)
[[nodiscard]] constexpr TransferFunctionResult<N + 1, N + 1, T> lowpass(const CutoffSpec<T>& spec) {
    if (!damp::finite_positive(spec.cutoff)) {
        return detail::invalid<TransferFunctionResult<N + 1, N + 1, T>>();
    }
    const T                           omega_c = T{2} * damp::numbers::pi_v<T> * spec.cutoff;
    TransferFunction<N + 1, N + 1, T> tf{.num = {}, .den = {T{1}}};
    if constexpr (N % 2 == 1) {
        detail::multiply_section(tf.den, omega_c, T{0});
    }
    for (size_t k = 1; k <= N / 2; ++k) {
        detail::multiply_section(tf.den, omega_c / detail::butterworth_Q<T>(k, N), omega_c * omega_c);
    }
    tf.num[N] = tf.den[N]; // unit DC gain
    return detail::designed(tf);
}

/**
 * @brief Nth-order Butterworth low-pass at cutoff @p fc, prewarped Tustin, as one direct form for LowPass
 *
 * The filter `lowpass_sections<N>` designs, its sections' denominators multiplied out. Tustin puts
 * every zero at z = −1, so the numerator is (1 + z⁻¹)^N scaled to unit DC gain on the
 * rounded denominator, as lowpass_2nd pins its taps.
 *
 * Status: invalid_sample_time if Ts ≤ 0; invalid_parameter if fc is outside (0, Nyquist), or
 * (N = 3, 4) too close to 0 or Nyquist for a stable direct form in T: use lowpass_sections, which
 * takes any order.
 *
 * @tparam N Filter order (1–4)
 * @param spec The cutoff
 * @param Ts [s] Sample time
 * @return LowPassResult for LowPass\<N\>
 * @note Compare with MATLAB®'s butter(N, 2*fc*Ts).
 */
template<size_t N, typename T = double>
    requires(N >= 1 && N <= 4)
[[nodiscard]] constexpr LowPassResult<N, T> lowpass(const CutoffSpec<T>& spec, T Ts) {
    using Result = LowPassResult<N, T>;
    const auto sos = lowpass_sections<N>(spec, Ts);
    if (!sos.success) {
        return detail::refused<Result>(sos.status);
    }
    damp::array<T, N + 1> den{T{1}};
    for (const auto& c : sos.sections) {
        detail::multiply_section(den, c.a1, c.a2);
    }
    // Certify the coefficients as rounded to T: near fc = 0 or Nyquist a float direct form
    // cannot hold the poles inside the unit circle, even from exact coefficients.
    if (!detail::schur_stable(den)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    // b = g·(1 + z⁻¹)^N with Σb = 1 + Σa: unit DC gain by construction, as in lowpass_2nd.
    // Summed in double: 1 + Σa nearly cancels, and in float -ffast-math's summation order alone
    // moves the DC gain by a percent.
    double dc_sum = 0.0;
    for (const T d : den) {
        dc_sum += static_cast<double>(d);
    }
    const T g = static_cast<T>(dc_sum / static_cast<double>(size_t{1} << N));
    Result  out{.Ts = Ts};
    T       binomial{1};
    for (size_t k = 0; k <= N; ++k) {
        out.b[k] = binomial * g;
        binomial = binomial * static_cast<T>(N - k) / static_cast<T>(k + 1);
    }
    for (size_t k = 0; k < N; ++k) {
        out.a[k] = den[k + 1];
    }
    return detail::set_status(out, DesignStatus::ok);
}

// ---- Audio EQ (RBJ cookbook): peaking, low shelf, high shelf ---------------

/**
 * @brief Peaking (bell) EQ filter: boost or cut a band around f0.
 *
 * @param spec The frequency, the gain there and Q
 * @param Ts      Sample time [s]
 * @return BiquadResult\<T\> normalized biquad coefficients
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> peaking(const EqualizerSpec<T>& spec, T Ts) {
    const T f0 = spec.frequency;
    const T Q = spec.Q;
    const T gain_db = spec.gain_db;
    if (!detail::valid_cutoff(f0, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto amplitude = detail::shelf_amplitude(gain_db);
    if (!amplitude) {
        return detail::refused<BiquadResult<T>>(DesignStatus::invalid_parameter);
    }
    const T A = *amplitude;
    const T w0 = T{2} * damp::numbers::pi_v<T> * f0 * Ts;
    const auto [s, c] = damp::sincos(w0);
    const T alpha = s / (T{2} * Q);
    return detail::normalize_biquad<T>(
        T{1} + (alpha * A), T{-2} * c, T{1} - (alpha * A),
        T{1} + (alpha / A), T{-2} * c, T{1} - (alpha / A),
        Ts
    );
}

/**
 * @brief Low-shelf EQ filter: boost or cut everything below fc.
 *
 * @param spec The frequency, the gain there and Q
 * @param Ts      Sample time [s]
 * @return BiquadResult\<T\> normalized biquad coefficients
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> lowshelf(const EqualizerSpec<T>& spec, T Ts) {
    const T fc = spec.frequency;
    const T gain_db = spec.gain_db;
    const T Q = spec.Q;
    if (!detail::valid_cutoff(fc, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto amplitude = detail::shelf_amplitude(gain_db);
    if (!amplitude) {
        return detail::refused<BiquadResult<T>>(DesignStatus::invalid_parameter);
    }
    const T A = *amplitude;
    const T w0 = T{2} * damp::numbers::pi_v<T> * fc * Ts;
    const auto [s, c] = damp::sincos(w0);
    const T alpha = s / (T{2} * Q);
    const T tsa = T{2} * damp::sqrt(A) * alpha;
    const T Ap = A + T{1};
    const T Am = A - T{1};
    return detail::normalize_biquad<T>(
        A * (Ap - (Am * c) + tsa),
        T{2} * A * (Am - (Ap * c)),
        A * (Ap - (Am * c) - tsa),
        Ap + (Am * c) + tsa,
        T{-2} * (Am + (Ap * c)),
        Ap + (Am * c) - tsa,
        Ts
    );
}

/**
 * @brief High-shelf EQ filter: boost or cut everything above fc.
 *
 * @param spec The frequency, the gain there and Q
 * @param Ts      Sample time [s]
 * @return BiquadResult\<T\> normalized biquad coefficients
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
[[nodiscard]] constexpr BiquadResult<T> highshelf(const EqualizerSpec<T>& spec, T Ts) {
    const T fc = spec.frequency;
    const T gain_db = spec.gain_db;
    const T Q = spec.Q;
    if (!detail::valid_cutoff(fc, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto amplitude = detail::shelf_amplitude(gain_db);
    if (!amplitude) {
        return detail::refused<BiquadResult<T>>(DesignStatus::invalid_parameter);
    }
    const T A = *amplitude;
    const T w0 = T{2} * damp::numbers::pi_v<T> * fc * Ts;
    const auto [s, c] = damp::sincos(w0);
    const T alpha = s / (T{2} * Q);
    const T tsa = T{2} * damp::sqrt(A) * alpha;
    const T Ap = A + T{1};
    const T Am = A - T{1};
    return detail::normalize_biquad<T>(
        A * (Ap + (Am * c) + tsa),
        T{-2} * A * (Am + (Ap * c)),
        A * (Ap + (Am * c) - tsa),
        Ap - (Am * c) + tsa,
        T{2} * (Am - (Ap * c)),
        Ap - (Am * c) - tsa,
        Ts
    );
}
} // namespace design

} // namespace damp
