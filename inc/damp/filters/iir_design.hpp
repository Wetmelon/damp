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
 * @brief Sets the cutoff of a first-order filter or a Butterworth filter.
 *
 * There is no Q to set. A first-order filter has none, and the Qs of a Butterworth filter follow from
 * its order. `SecondOrderSpec` sets one.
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
 * @brief Sets the cutoff and the quality factor of a second-order low-pass or high-pass.
 *
 * The gain at the cutoff is Q: −3 dB at the default, 1/√2, which is the Butterworth response. Above
 * 1/√2 the filter resonates near the cutoff. The damping ratio is ζ = 1/(2Q).
 */
template<typename T = double>
struct SecondOrderSpec {
    T                        cutoff{};                         ///< [Hz] The cutoff ω₀/2π, > 0 and below Nyquist where the design is sampled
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

namespace detail {

/**
 * @brief The initializer of a ResonanceSpec's Q that the braces leave out: refused at compile time
 *
 * Q is the width of a notch or a band-pass and the slope of an all-pass's phase: no value stands for one
 * left out. So it is required, and this, its default member initializer, does not compile where it is
 * used: the error is at the braces that leave Q out.
 */
template<typename T>
[[nodiscard]] constexpr T required_resonance_q() {
    static_assert(damp::is_same_v<T, void>, "ResonanceSpec's .Q is required: the quality factor, the center over the -3 dB bandwidth. No value stands for one left out: give both, {.center = ..., .Q = ...}.");
    return T{};
}

} // namespace detail

/**
 * @struct ResonanceSpec
 * @brief Sets the center and the quality factor of a notch, a band-pass, or an all-pass.
 *
 * The −3 dB bandwidth of a notch or a band-pass is center/Q, sampled or not. A sampled one needs it
 * below Nyquist, as it needs the center. On an all-pass, Q sets how steeply the phase falls through the
 * center. Q is required: braces that leave it out do not compile.
 */
template<typename T = double>
struct ResonanceSpec {
    T                        center{};                              ///< [Hz] The center frequency, > 0 and below Nyquist where the design is sampled
    damp::type_identity_t<T> Q = detail::required_resonance_q<T>(); ///< The quality factor, > 0: higher is narrower (required)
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
 * @brief Sets the frequency, the gain, and the quality factor of a peaking or shelving section.
 *
 * A peaking section reaches `gain_db` at `frequency`. Its band, between the two frequencies where the
 * gain is half of `gain_db`, is frequency/Q wide, and narrower close to Nyquist: 7 % narrower at a tenth
 * of the sample rate and a quarter narrower at a fifth.
 *
 * A shelf reaches half of `gain_db` at `frequency`, its corner, and approaches all of it beyond. The
 * default Q of 1/√2 is the steepest shelf whose gain does not overshoot next to the corner.
 */
template<typename T = double>
struct EqualizerSpec {
    T                        frequency{};                      ///< [Hz] The center of the peak or the corner of the shelf, > 0 and below Nyquist
    damp::type_identity_t<T> gain_db{};                        ///< [dB] The gain at the peak or on the shelf: positive boosts, negative cuts
    damp::type_identity_t<T> Q{damp::numbers::inv_sqrt2_v<T>}; ///< The quality factor, > 0: a higher one narrows a peak and steepens a shelf; left out, 1/√2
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

namespace detail {

/** @brief The section @p c, refused (singular) when one of its coefficients is not finite, as an entry of the model that is not finite makes them. */
template<typename Section>
[[nodiscard]] constexpr Section finite_section(const Section& c) {
    bool finite = damp::isfinite(c.b0) && damp::isfinite(c.b1) && damp::isfinite(c.a1);
    if constexpr (requires { c.a2; }) {
        finite = finite && damp::isfinite(c.b2) && damp::isfinite(c.a2);
    }
    return finite ? c : refused<Section>(DesignStatus::singular);
}

} // namespace detail

/**
 * @brief Converts a model with one state to the coefficients of a first-order section.
 *
 * Converts a first-order or second-order model to the coefficients of the section that runs it. Use it
 * for a filter or a compensator that you have as a state-space model or as a transfer function in s. A
 * first-order model runs as a `FirstOrderSection`, a second-order one as a `Biquad`.
 *
 * A continuous model is discretized with the bilinear (Tustin) transform at `Ts`, without prewarping.
 * A corner or a notch then lands below its frequency in s, by 3 % at a tenth of the sample rate. The
 * filter designs that take `Ts`, such as `design::notch`, prewarp theirs. A discrete model is converted
 * as it is, and `Ts` is not read.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr TransferFunction<2, 2> lead{.num = {0.02, 1.0}, .den = {0.002, 1.0}}; // (0.02 s + 1)/(0.002 s + 1)
 * constexpr auto kLead = design::to_coeffs(lead, kTs);
 * static constinit Law<kLead, float> section; // each tick: y = section.step(x);
 * @endcode
 *
 * @param sys The model, with one state: discrete, or continuous with `Ts` given.
 * @param Ts The sample time [s] of a continuous model, finite and positive. A discrete model keeps its own.
 * @return The coefficients of the section and its sample time (@ref FirstOrderSectionResult). The
 *         second-order forms return a BiquadResult, which adds b2 and a2.
 *
 * @par Errors
 * - `invalid_sample_time`: the model is continuous and `Ts` is not finite and positive, or the model has
 *   a sample time of its own that is negative or not finite.
 * - `singular`: the leading denominator coefficient of a transfer function is 0, an entry of the
 *   model is not finite, or the transform does not exist at `Ts`, which needs a pole at s = 2/Ts.
 *
 * @par Algorithm
 * The first-order section @f$H(z) = D + C (z - A)^{-1} B@f$ has
 * @f[
 *   b_0 = D,\qquad b_1 = C B - D A,\qquad a_1 = -A.
 * @f]
 *
 * @note Compare with MATLAB®'s `[b, a] = tfdata(c2d(sys, Ts, 'tustin'), 'v')`.
 */
template<typename T = float>
constexpr FirstOrderSectionResult<T> to_coeffs(const StateSpace<1, 1, 1, T>& sys, T Ts = T{0}) {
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

    return detail::finite_section(FirstOrderSectionResult<T>{
        .b0 = sys_d.D(0, 0),
        .b1 = (sys_d.C(0, 0) * sys_d.B(0, 0)) - (sys_d.D(0, 0) * sys_d.A(0, 0)),
        .a1 = -sys_d.A(0, 0),
        .Ts = sys_d.Ts,
    });
}

/**
 * @brief Converts a transfer function with a constant numerator and a first-order denominator.
 *
 * The transfer function is in s. It is refused as the state-space form is. For one in z, use
 * `design::second_order_sections`.
 *
 * @param tf The transfer function in s, highest power first.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref FirstOrderSectionResult).
 */
template<typename T = float>
constexpr FirstOrderSectionResult<T> to_coeffs(const TransferFunction<1, 2, T>& tf, T Ts) {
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
 * @brief Converts a transfer function with a first-order numerator and denominator.
 *
 * The transfer function is in s, and it is refused as the state-space form is.
 *
 * @param tf The transfer function in s, highest power first.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref FirstOrderSectionResult).
 */
template<typename T = float>
constexpr FirstOrderSectionResult<T> to_coeffs(const TransferFunction<2, 2, T>& tf, T Ts) {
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
 * @brief Converts a model with two states to the coefficients of a second-order section.
 *
 * It is discretized and refused as the model with one state is.
 *
 * @param sys The model, with two states: discrete, or continuous with `Ts` given.
 * @param Ts The sample time [s] of a continuous model, finite and positive. A discrete model keeps its own.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Algorithm
 * The second-order section @f$H(z) = D + C\,\mathrm{adj}(z I - A)\,B / \det(z I - A)@f$ has
 * @f[
 *   a_1 = -\mathrm{tr}\,A,\qquad a_2 = \det A,
 * @f]
 * and its numerator is the full expansion of @f$D \det(z I - A) + C\,\mathrm{adj}(z I - A)\,B@f$.
 */
template<typename T = float>
constexpr BiquadResult<T> to_coeffs(const StateSpace<2, 1, 1, T>& sys, T Ts = T{0}) {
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
    return detail::finite_section(BiquadResult<T>{
        .b0 = D0,
        .b1 = (C0 * B_0) + (C1 * B_1) + (D0 * a1),
        .b2 = (D0 * a2) + (C0 * ((A01 * B_1) - (A11 * B_0))) + (C1 * ((A10 * B_0) - (A00 * B_1))),
        .a1 = a1,
        .a2 = a2,
        .Ts = sys_d.Ts,
    });
}

/**
 * @brief Converts a second-order transfer function to the coefficients of a second-order section.
 *
 * The transfer function is in s, and it is refused as the state-space form is. Pad a shorter numerator
 * with leading zeros, `{0.0, 0.0, w0 * w0}`.
 *
 * @param tf The transfer function in s, highest power first, with three coefficients in each polynomial.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 */
template<typename T = float>
constexpr BiquadResult<T> to_coeffs(const TransferFunction<3, 3, T>& tf, T Ts) {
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
constexpr DesignStatus cutoff_status(T Ts) {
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
 * @brief α = tan(π·bw·Ts) of a sampled resonance of −3 dB bandwidth bw = center/Q, on the denominator
 *        1 + α, −2cosω₀, 1 − α: nullopt where the center or the bandwidth is not inside (0, Nyquist)
 *
 * The two half-power frequencies of such a section are 2·atan(α) apart [rad/sample] wherever the center
 * is, so this α gives the bandwidth exactly. The cookbook's α = sin ω₀ / (2Q) gives it only far below
 * Nyquist, and a quarter less at a fifth of the sample rate.
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> resonance_alpha(const ResonanceSpec<T>& spec, T Ts) {
    if (!valid_cutoff(spec.center, Ts) || !valid_Q(spec.Q) || !valid_cutoff(spec.center / spec.Q, Ts)) {
        return damp::nullopt;
    }
    return damp::tan(damp::numbers::pi_v<T> * (spec.center / spec.Q) * Ts);
}

/** @brief The pole of a first-order section: a1, and 1 + a1 as the design forms it, which a1 holds only to ε. */
template<typename T>
struct FirstOrderPole {
    T a1{}; ///< The tap
    T dc{}; ///< 1 + a1, without a1's rounding
};

/** @brief The pole of the first-order bilinear section with its corner at @p f [Hz], a1 = (t − 1)/(t + 1) with t = tan(π·f·Ts): nullopt where T does not hold it off the unit circle. Requires valid_cutoff(f, Ts). */
template<typename T>
[[nodiscard]] constexpr damp::optional<FirstOrderPole<T>> first_order_pole(T f, T Ts) {
    const auto [s, c] = damp::sincos(damp::numbers::pi_v<T> * f * Ts);
    // 1 + a1 and 1 − a1 without a cancellation, and a1 rounded once, from the smaller of them.
    const T    dc = (T{2} * s) / (s + c);
    const T    nyquist = (T{2} * c) / (s + c);
    const T    a1 = assoc_barrier((dc < nyquist) ? dc - T{1} : T{1} - nyquist);
    const auto held = section_margins(a1, T{0});
    return (within_half(dc, held.dc) && within_half(nyquist, held.nyquist)) ? damp::optional<FirstOrderPole<T>>{FirstOrderPole<T>{.a1 = a1, .dc = dc}} : damp::nullopt;
}

/**
 * @brief low·(1 + z⁻¹)² + mid·(1 − z⁻²) + high·(1 − z⁻¹)², a polynomial of a second-order bilinear section
 *
 * The prewarped transform of p + m·s + q·s², s in units of ω₀, has low = p·sin²θ, mid = m·sinθ·cosθ and
 * high = q·cos²θ, θ = ω₀·Ts/2. At z = 1 it is 4·low and at z = −1 4·high, with no cancellation, where its
 * coefficients in z⁻¹ are sums of terms of size 2.
 */
template<typename T>
struct BilinearPolynomial {
    T low{};  ///< The constant term's
    T mid{};  ///< The term's in s
    T high{}; ///< The term's in s²
};

/** @brief sin²θ, sinθ·cosθ and cos²θ, θ = π·f·Ts: what the polynomials of a section at @p f [Hz] are built from. */
template<typename T>
[[nodiscard]] constexpr BilinearPolynomial<T> bilinear_basis(T f, T Ts) {
    const auto [s, c] = damp::sincos(damp::numbers::pi_v<T> * f * Ts);
    return {.low = s * s, .mid = s * c, .high = c * c};
}

/**
 * @brief The section num/den as its taps, on y[n] = b0·x[n] + b1·x[n−1] + b2·x[n−2] − a1·y[n−1] − a2·y[n−2]
 *
 * a2 comes from 1 − a2, and a1 from 1 + a1 + a2 or 1 − a1 + a2, whichever is smaller, so that each tap is
 * rounded once and the poles next to the unit circle stay as near their places as T can hold them. The
 * numerator's b1 comes from its sum the same way, which keeps the gain at DC and at Nyquist.
 *
 * The sums at z = 1 the result carries are 4·low over the polynomials' sum, as T holds them, not the taps'
 * sums: far below the sample rate those are a few ε of taps near 1 and 2 (#528). So is 1 − a2, 2·mid over it.
 *
 * Refused (invalid_parameter) where a tap is not finite in T, or where the rounded taps lose the poles: one
 * of the three margins is off by half or more, which a pole on or outside the circle always is (#513).
 */
template<typename T>
constexpr BiquadResult<T> bilinear_section(const BilinearPolynomial<T>& num, const BilinearPolynomial<T>& den, T Ts) {
    const T a0 = den.low + den.mid + den.high;
    if (!damp::finite_positive(a0)) {
        return refused<BiquadResult<T>>(DesignStatus::invalid_parameter);
    }
    const T                 inv = T{1} / a0;
    const SectionMargins<T> exact{.dc = T{4} * den.low * inv, .nyquist = T{4} * den.high * inv, .loss = T{2} * den.mid * inv};

    const T a2 = assoc_barrier(T{1} - exact.loss);
    const T loss = assoc_barrier(T{1} - a2); // as a2 holds it: 1 + a2 = 2 − loss
    const T a1 = assoc_barrier((exact.dc < exact.nyquist) ? assoc_barrier(exact.dc + loss) - T{2} : T{2} - assoc_barrier(exact.nyquist + loss));

    const T b0 = assoc_barrier((num.low + num.mid + num.high) * inv);
    const T b2 = assoc_barrier((num.low - num.mid + num.high) * inv);
    const T ends = assoc_barrier(b0 + b2);
    const T b1 = (num.low < num.high) ? (T{4} * num.low * inv) - ends : ends - (T{4} * num.high * inv);

    const T b_dc = T{4} * num.low * inv; // the numerator at z = 1, which b0 + b1 + b2 holds only to ε (#528)

    const auto held = section_margins(a1, a2);
    const bool finite = damp::isfinite(b0) && damp::isfinite(b1) && damp::isfinite(b2) && damp::isfinite(a1) && damp::isfinite(a2) && damp::isfinite(b_dc) && damp::isfinite(exact.dc) && damp::isfinite(exact.nyquist);
    const bool kept = within_half(exact.dc, held.dc) && within_half(exact.nyquist, held.nyquist) && within_half(exact.loss, held.loss);
    return (finite && kept) ? BiquadResult<T>{.b0 = b0, .b1 = b1, .b2 = b2, .a1 = a1, .a2 = a2, .b_dc = b_dc, .a_dc = exact.dc, .one_minus_a2 = exact.loss, .Ts = Ts} : refused<BiquadResult<T>>(DesignStatus::invalid_parameter);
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
 * @brief Designs the continuous first-order low-pass, for an analysis in s.
 *
 * Designs a first-order low-pass, which smooths a signal and rolls off at 20 dB per decade above its
 * cutoff. The DC gain is 1, and the step response rises without overshoot with the time constant
 * 1/(2π·cutoff).
 *
 * The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.
 *
 * @param spec The cutoff [Hz], finite and positive.
 * @return The filter as a transfer function in s, in `tf` (@ref TransferFunctionResult). With `Ts`, the
 *         coefficients of the sampled filter, in a FirstOrderSectionResult.
 *
 * @par Errors
 * - `invalid_parameter`: the cutoff is not finite and positive.
 *
 * @par Algorithm
 * The continuous filter is
 * @f[
 *   H(s) = \frac{1}{\tau s + 1},\qquad \tau = \frac{1}{2 \pi f_c}.
 * @f]
 *
 * @note Compare with MATLAB®'s `butter(1, 2 * pi * fc, 's')`.
 */
template<typename T = double>
constexpr TransferFunctionResult<2, 2, T> lowpass_1st(const CutoffSpec<T>& spec) {
    const T fc = spec.cutoff;
    if (!damp::finite_positive(fc)) {
        return detail::invalid<TransferFunctionResult<2, 2, T>>();
    }
    const T tau = T{1} / (T{2} * damp::numbers::pi_v<T> * fc);
    // num = 1, den = τs + 1  →  H = 1/(τs+1)
    return detail::designed(TransferFunction<2, 2, T>{{T{0}, T{1}}, {tau, T{1}}});
}

/**
 * @brief Designs the sampled first-order low-pass, which FirstOrderSection runs.
 *
 * With `Ts`, the gain at the cutoff is −3 dB exactly, however close the cutoff is to Nyquist.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kSmooth = design::lowpass_1st({.cutoff = 20.0}, kTs);
 * static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
 * @endcode
 *
 * @param spec The cutoff [Hz], inside (0, Nyquist).
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref FirstOrderSectionResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the cutoff is not inside (0, Nyquist), or is so far below the sample rate that
 *   `T` does not hold the pole off z = 1.
 *
 * @par Algorithm
 * The sampled filter is the bilinear (Tustin) transform of @f$H(s)@f$, prewarped at the cutoff
 * @f$\omega_c = 2 \pi f_c@f$:
 * @f[
 *   s \leftarrow k\,\frac{1 - z^{-1}}{1 + z^{-1}},\qquad k = \frac{\omega_c}{\tan(\omega_c T_s / 2)}.
 * @f]
 * The numerator is set from the rounded denominator, @f$b_0 = b_1 = (1 + a_1)/2@f$, so the DC gain is 1 on
 * the rounded coefficients too.
 *
 * @note Compare with MATLAB®'s `butter(1, 2 * fc * Ts)`.
 */
template<typename T = float>
constexpr FirstOrderSectionResult<T> lowpass_1st(const CutoffSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    if (!detail::valid_cutoff(fc, Ts)) {
        return detail::refused<FirstOrderSectionResult<T>>(detail::cutoff_status(Ts));
    }
    const auto pole = detail::first_order_pole(fc, Ts);
    if (!pole) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::invalid_parameter);
    }
    const T dc_sum = detail::dc_denominator(pole->a1, T{0}); // = b0 + b1 for H(1) = 1, on the rounded pole
    return FirstOrderSectionResult<T>{
        .b0 = dc_sum / T{2},
        .b1 = dc_sum / T{2},
        .a1 = pole->a1,
        .b_dc = pole->dc, // H(1) = 1 on the sums the filter runs on
        .a_dc = pole->dc,
        .Ts = Ts,
    };
}

// ---- First-order high-pass -------------------------------------------------

/**
 * @brief Designs the continuous first-order high-pass, for an analysis in s.
 *
 * Designs a first-order high-pass (a washout), which removes the DC part and the slow drift of a signal
 * and passes its fast changes. The gain is 0 at DC and 1 far above the cutoff.
 *
 * The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.
 *
 * @param spec The cutoff [Hz], finite and positive.
 * @return The filter as a transfer function in s, in `tf` (@ref TransferFunctionResult). With `Ts`, the
 *         coefficients of the sampled filter, in a FirstOrderSectionResult.
 *
 * @par Errors
 * - `invalid_parameter`: the cutoff is not finite and positive.
 *
 * @par Algorithm
 * The continuous filter is
 * @f[
 *   H(s) = \frac{s}{s + \omega_c},\qquad \omega_c = 2 \pi f_c.
 * @f]
 *
 * @note Compare with MATLAB®'s `butter(1, 2 * pi * fc, 'high', 's')`.
 */
template<typename T = double>
constexpr TransferFunctionResult<2, 2, T> highpass_1st(const CutoffSpec<T>& spec) {
    const T fc = spec.cutoff;
    if (!damp::finite_positive(fc)) {
        return detail::invalid<TransferFunctionResult<2, 2, T>>();
    }
    const T omega_c = T{2} * damp::numbers::pi_v<T> * fc;
    // num = s, den = s + ωc  →  H = s/(s+ωc)
    return detail::designed(TransferFunction<2, 2, T>{{T{1}, T{0}}, {T{1}, omega_c}});
}

/**
 * @brief Designs the sampled first-order high-pass, which FirstOrderSection runs.
 *
 * With `Ts`, the gain at the cutoff is −3 dB exactly, however close the cutoff is to Nyquist.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kWashout = design::highpass_1st({.cutoff = 2.0}, kTs);
 * static constinit Law<kWashout, float> washout; // each tick: y = washout.step(x);
 * @endcode
 *
 * @param spec The cutoff [Hz], inside (0, Nyquist).
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref FirstOrderSectionResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the cutoff is not inside (0, Nyquist), or is so far below the sample rate that
 *   `T` does not hold the pole off z = 1.
 *
 * @par Algorithm
 * The sampled filter is the bilinear (Tustin) transform of @f$H(s)@f$, prewarped at the cutoff:
 * @f[
 *   s \leftarrow k\,\frac{1 - z^{-1}}{1 + z^{-1}},\qquad k = \frac{\omega_c}{\tan(\omega_c T_s / 2)}.
 * @f]
 * The numerator is set from the rounded denominator, @f$b_0 = -b_1 = (1 - a_1)/2@f$, so the gain is 0 at DC
 * and 1 at Nyquist on the rounded coefficients too.
 *
 * @note Compare with MATLAB®'s `butter(1, 2 * fc * Ts, 'high')`.
 */
template<typename T = float>
constexpr FirstOrderSectionResult<T> highpass_1st(const CutoffSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    if (!detail::valid_cutoff(fc, Ts)) {
        return detail::refused<FirstOrderSectionResult<T>>(detail::cutoff_status(Ts));
    }
    const auto pole = detail::first_order_pole(fc, Ts);
    if (!pole) {
        return detail::refused<FirstOrderSectionResult<T>>(DesignStatus::invalid_parameter);
    }
    // An exact DC null (b1 = −b0) and a unit gain at Nyquist, (b0 − b1)/(1 − a1) = 1, on the rounded pole.
    const T b0 = (T{1} - pole->a1) / T{2};
    return FirstOrderSectionResult<T>{
        .b0 = b0,
        .b1 = -b0,
        .a1 = pole->a1,
        .b_dc = T{0},
        .a_dc = pole->dc,
        .Ts = Ts,
    };
}

// ---- Second-order low-pass -------------------------------------------------

/**
 * @brief Designs the continuous second-order low-pass, for an analysis in s.
 *
 * Designs a second-order low-pass with a quality factor you set, which rolls off at 40 dB per
 * decade above its cutoff. The default Q is the Butterworth response, the flattest passband. The DC gain
 * is 1. For a Butterworth low-pass of another order, use `design::lowpass` or `design::lowpass_sections`.
 *
 * The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.
 *
 * @param spec The cutoff [Hz] and Q, each finite and positive.
 * @return The filter as a transfer function in s, in `tf` (@ref TransferFunctionResult). With `Ts`, the
 *         coefficients of the sampled filter, in a BiquadResult.
 *
 * @par Errors
 * - `invalid_parameter`: the cutoff or Q is not finite and positive.
 *
 * @par Algorithm
 * The continuous filter is
 * @f[
 *   H(s) = \frac{\omega_0^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_c.
 * @f]
 *
 * @note Compare with MATLAB®'s `butter(2, 2 * pi * fc, 's')`, at Q = 1/√2.
 */
template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> lowpass_2nd(const SecondOrderSpec<T>& spec) {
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
 * @brief Designs the sampled second-order low-pass, which `Biquad` runs.
 *
 * With `Ts`, the gain at the cutoff is the continuous filter's exactly, −3 dB for the default Q.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kSmooth = design::lowpass_2nd({.cutoff = 50.0}, kTs);
 * static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
 * @endcode
 *
 * A cutoff far below the sample rate needs care in float. The denominator at DC, 1 + a1 + a2, is about
 * (2π·fc·Ts)², the small remainder of terms of size 2. At fc·Ts = 1e-4 float holds it to about 15 %, which
 * moves the cutoff by up to 7 %. Below about 5e-5 half of it can be lost, and the design is refused, made in
 * float or converted with `.as<float>()`. A section designed in double and converted has a DC gain as far off
 * as that remainder. A design made in float keeps the DC gain at 1, and so does `design::lowpass`, which
 * rescales its numerator when it is converted. Run a cutoff that low in double.
 *
 * @param spec The cutoff [Hz], inside (0, Nyquist), and Q, finite and positive.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the cutoff is not inside (0, Nyquist), Q is not finite and positive, or `T` does
 *   not hold the poles inside the unit circle, as below about fc·Ts = 5e-5 in float.
 *
 * @par Algorithm
 * The sampled filter is the bilinear (Tustin) transform of @f$H(s)@f$, prewarped at the cutoff:
 * @f[
 *   s \leftarrow k\,\frac{1 - z^{-1}}{1 + z^{-1}},\qquad k = \frac{\omega_0}{\tan(\omega_0 T_s / 2)}.
 * @f]
 * It is the same filter as the low-pass of the audio EQ cookbook. The numerator is
 * @f$g\,(1 + z^{-1})^2@f$ with @f$g = (1 + a_1 + a_2)/4@f$ from the rounded denominator, so the DC gain is 1
 * on the rounded coefficients too.
 *
 * @note Compare with MATLAB®'s `butter(2, 2 * fc * Ts)`, at Q = 1/√2.
 */
template<typename T = float>
constexpr BiquadResult<T> lowpass_2nd(const SecondOrderSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    const T Q = spec.Q;
    if (!detail::valid_cutoff(fc, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto h = detail::bilinear_basis(fc, Ts);
    auto       out = detail::bilinear_section({.low = h.low}, {.low = h.low, .mid = h.mid / Q, .high = h.high}, Ts);
    if (out.success) {
        // The numerator is g·(1 + z⁻¹)², and g = (1 + a1 + a2)/4 on the rounded taps makes H(1) = 1 on them too.
        const T dc_sum = detail::dc_denominator(out.a1, out.a2);
        out.b0 = dc_sum / T{4};
        out.b1 = dc_sum / T{2};
        out.b2 = dc_sum / T{4};
        out.b_dc = out.a_dc; // H(1) = 1 on the sums the filter runs on
    }
    return out;
}

// ---- Second-order high-pass ------------------------------------------------

/**
 * @brief Designs the continuous second-order high-pass, for an analysis in s.
 *
 * Designs a second-order high-pass with a quality factor you set, which removes the DC part and
 * the slow drift of a signal. Below its cutoff it rolls off at 40 dB per decade. The default Q is the
 * Butterworth response, the flattest passband. The gain is 1 far above the cutoff. For a Butterworth
 * high-pass of another order, use `design::highpass_sections`.
 *
 * The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.
 *
 * @param spec The cutoff [Hz] and Q, each finite and positive.
 * @return The filter as a transfer function in s, in `tf` (@ref TransferFunctionResult). With `Ts`, the
 *         coefficients of the sampled filter, in a BiquadResult.
 *
 * @par Errors
 * - `invalid_parameter`: the cutoff or Q is not finite and positive.
 *
 * @par Algorithm
 * The continuous filter is
 * @f[
 *   H(s) = \frac{s^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_c.
 * @f]
 *
 * @note Compare with MATLAB®'s `butter(2, 2 * pi * fc, 'high', 's')`, at Q = 1/√2.
 */
template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> highpass_2nd(const SecondOrderSpec<T>& spec) {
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
 * @brief Designs the sampled second-order high-pass, which `Biquad` runs.
 *
 * With `Ts`, the gain at the cutoff is the continuous filter's exactly, −3 dB for the default Q.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kWashout = design::highpass_2nd({.cutoff = 2.0}, kTs);
 * static constinit Law<kWashout, float> washout; // each tick: y = washout.step(x);
 * @endcode
 *
 * In float, a cutoff far below the sample rate moves by up to 7 % at fc·Ts = 1e-4, and below about 5e-5 the
 * design is refused, as `design::lowpass_2nd` explains.
 *
 * @param spec The cutoff [Hz], inside (0, Nyquist), and Q, finite and positive.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the cutoff is not inside (0, Nyquist), Q is not finite and positive, or `T` does
 *   not hold the poles inside the unit circle, as below about fc·Ts = 5e-5 in float.
 *
 * @par Algorithm
 * The sampled filter is the high-pass of the audio EQ cookbook, which is the bilinear transform of
 * @f$H(s)@f$ prewarped at the cutoff:
 * @f[
 *   H(z) = \frac{\tfrac{1 + \cos\omega}{2}\,(1 - z^{-1})^2}{(1 + \alpha) - 2\cos\omega\, z^{-1} + (1 - \alpha)\, z^{-2}},\qquad
 *   \omega = 2 \pi f_c T_s,\qquad \alpha = \frac{\sin\omega}{2 Q}.
 * @f]
 *
 * @note Compare with MATLAB®'s `butter(2, 2 * fc * Ts, 'high')`, at Q = 1/√2.
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
constexpr BiquadResult<T> highpass_2nd(const SecondOrderSpec<T>& spec, T Ts) {
    const T fc = spec.cutoff;
    const T Q = spec.Q;
    if (!detail::valid_cutoff(fc, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto h = detail::bilinear_basis(fc, Ts);
    return detail::bilinear_section({.high = h.high}, {.low = h.low, .mid = h.mid / Q, .high = h.high}, Ts);
}

// ---- Band-pass -------------------------------------------------------------

/**
 * @brief Designs the continuous second-order band-pass, for an analysis in s.
 *
 * Designs a second-order band-pass, which passes a band around one frequency and rejects DC and high
 * frequencies. At the center the gain is 1 and the phase 0. The −3 dB bandwidth is center/Q.
 *
 * The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.
 *
 * @param spec The center [Hz] and Q, each finite and positive.
 * @return The filter as a transfer function in s, in `tf` (@ref TransferFunctionResult). With `Ts`, the
 *         coefficients of the sampled filter, in a BiquadResult.
 *
 * @par Errors
 * - `invalid_parameter`: the center or Q is not finite and positive.
 *
 * @par Algorithm
 * The continuous filter is
 * @f[
 *   H(s) = \frac{(\omega_0/Q)\,s}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_0.
 * @f]
 *
 * @note Compare with MATLAB®'s `tf([w0/Q 0], [1 w0/Q w0^2])`.
 */
template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> bandpass(const ResonanceSpec<T>& spec) {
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
 * @brief Designs the sampled second-order band-pass, which `Biquad` runs.
 *
 * With `Ts`, the center and the −3 dB bandwidth center/Q are exact, however close the center is to
 * Nyquist.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kBand = design::bandpass({.center = 50.0, .Q = 5.0}, kTs); // 50 Hz, 10 Hz wide
 * static constinit Law<kBand, float> band; // each tick: y = band.step(x);
 * @endcode
 *
 * @param spec The center [Hz] and Q. The center and the bandwidth center/Q are each inside (0, Nyquist).
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the center or the bandwidth center/Q is not inside (0, Nyquist), Q is not finite
 *   and positive, or `T` does not hold the poles inside the unit circle. In float that is a center below
 *   about 5e-5 of the sample rate, or a bandwidth below about 1e-8 of it.
 *
 * @par Algorithm
 * The sampled filter is
 * @f[
 *   H(z) = \frac{\alpha\,(1 - z^{-2})}{(1 + \alpha) - 2\cos\omega\, z^{-1} + (1 - \alpha)\, z^{-2}},\qquad
 *   \omega = 2 \pi f_0 T_s,\qquad \alpha = \tan\frac{\pi f_0 T_s}{Q}.
 * @f]
 * The cookbook's @f$\alpha = \sin\omega/(2Q)@f$ gives the bandwidth only far below Nyquist. This
 * @f$\alpha@f$ gives it exactly at any center.
 *
 * @note Compare with MATLAB®'s `iirpeak(w0, bw)`, with `w0 = 2 * f0 * Ts` and `bw = w0/Q`.
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
constexpr BiquadResult<T> bandpass(const ResonanceSpec<T>& spec, T Ts) {
    const auto alpha = detail::resonance_alpha(spec, Ts);
    if (!alpha) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto h = detail::bilinear_basis(spec.center, Ts);
    return detail::bilinear_section({.mid = *alpha}, {.low = h.low, .mid = *alpha, .high = h.high}, Ts);
}

// ---- Notch (band-reject) ---------------------------------------------------

/**
 * @brief Designs the continuous notch, for an analysis in s.
 *
 * Designs a notch, which removes a narrow band around one frequency. Use it on a mechanical resonance or
 * on mains interference at 50 or 60 Hz. The gain is 0 at the center and 1 at DC and at high frequencies, and the −3 dB
 * bandwidth is center/Q.
 *
 * The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.
 *
 * @param spec The center [Hz] and Q, each finite and positive.
 * @return The filter as a transfer function in s, in `tf` (@ref TransferFunctionResult). With `Ts`, the
 *         coefficients of the sampled filter, in a BiquadResult.
 *
 * @par Errors
 * - `invalid_parameter`: the center or Q is not finite and positive.
 *
 * @par Algorithm
 * The continuous filter is
 * @f[
 *   H(s) = \frac{s^2 + \omega_0^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_0.
 * @f]
 *
 * @note Compare with MATLAB®'s `tf([1 0 w0^2], [1 w0/Q w0^2])`.
 */
template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> notch(const ResonanceSpec<T>& spec) {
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
 * @brief Designs the sampled notch, which `Biquad` runs.
 *
 * With `Ts`, the center and the −3 dB bandwidth center/Q are exact, however close the center is to
 * Nyquist. To follow a resonance that moves, design again and give the result to `Biquad::set_gains`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTs); // 50 Hz, 10 Hz wide
 * static constinit Law<kNotch, float> notch; // each tick: y = notch.step(x);
 * @endcode
 *
 * @param spec The center [Hz] and Q. The center and the bandwidth center/Q are each inside (0, Nyquist).
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the center or the bandwidth center/Q is not inside (0, Nyquist), Q is not finite
 *   and positive, or `T` does not hold the poles inside the unit circle. In float that is a center below
 *   about 5e-5 of the sample rate, or a bandwidth below about 1e-8 of it.
 *
 * @par Algorithm
 * The sampled filter is
 * @f[
 *   H(z) = \frac{1 - 2\cos\omega\, z^{-1} + z^{-2}}{(1 + \alpha) - 2\cos\omega\, z^{-1} + (1 - \alpha)\, z^{-2}},\qquad
 *   \omega = 2 \pi f_0 T_s,\qquad \alpha = \tan\frac{\pi f_0 T_s}{Q}.
 * @f]
 * The cookbook's @f$\alpha = \sin\omega/(2Q)@f$ gives the bandwidth only far below Nyquist. This
 * @f$\alpha@f$ gives it exactly at any center.
 *
 * @note Compare with MATLAB®'s `iirnotch(w0, bw)`, with `w0 = 2 * f0 * Ts` and `bw = w0/Q`.
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
constexpr BiquadResult<T> notch(const ResonanceSpec<T>& spec, T Ts) {
    const auto alpha = detail::resonance_alpha(spec, Ts);
    if (!alpha) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto h = detail::bilinear_basis(spec.center, Ts);
    return detail::bilinear_section({.low = h.low, .high = h.high}, {.low = h.low, .mid = *alpha, .high = h.high}, Ts);
}

// ---- All-pass --------------------------------------------------------------

/**
 * @brief Designs the continuous second-order all-pass, for an analysis in s.
 *
 * Designs a second-order all-pass, which shifts the phase around one frequency and leaves the gain at 1.
 * The phase falls from 0 at DC to −360° at high frequencies and is −180° at the center. A higher Q makes
 * it fall more steeply there.
 *
 * The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.
 *
 * @param spec The center [Hz] and Q, each finite and positive.
 * @return The filter as a transfer function in s, in `tf` (@ref TransferFunctionResult). With `Ts`, the
 *         coefficients of the sampled filter, in a BiquadResult.
 *
 * @par Errors
 * - `invalid_parameter`: the center or Q is not finite and positive.
 *
 * @par Algorithm
 * The continuous filter is
 * @f[
 *   H(s) = \frac{s^2 - (\omega_0/Q)\,s + \omega_0^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_0.
 * @f]
 *
 * @note Compare with MATLAB®'s `tf([1 -w0/Q w0^2], [1 w0/Q w0^2])`.
 */
template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> allpass(const ResonanceSpec<T>& spec) {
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
 * @brief Designs the sampled second-order all-pass, which `Biquad` runs.
 *
 * With `Ts`, the phase is −180° at the center exactly, and it reaches −360° at Nyquist.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kShift = design::allpass({.center = 50.0, .Q = 1.0}, kTs);
 * static constinit Law<kShift, float> shift; // each tick: y = shift.step(x);
 * @endcode
 *
 * @param spec The center [Hz], inside (0, Nyquist), and Q, finite and positive.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the center is not inside (0, Nyquist), Q is not finite and positive, or `T` does
 *   not hold the poles inside the unit circle, as at a center below about 5e-5 of the sample rate in float.
 *
 * @par Algorithm
 * The sampled filter is the all-pass of the audio EQ cookbook, which is the bilinear transform of
 * @f$H(s)@f$ prewarped at the center:
 * @f[
 *   a_1 = \frac{-2\cos\omega}{1 + \alpha},\qquad a_2 = \frac{1 - \alpha}{1 + \alpha},\qquad
 *   \omega = 2 \pi f_0 T_s,\qquad \alpha = \frac{\sin\omega}{2 Q}.
 * @f]
 * The numerator is the denominator in reverse order, @f$b_0 = a_2@f$, @f$b_1 = a_1@f$, and @f$b_2 = 1@f$, so the
 * gain is 1 at every frequency for the rounded coefficients too.
 *
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
constexpr BiquadResult<T> allpass(const ResonanceSpec<T>& spec, T Ts) {
    const T f0 = spec.center;
    const T Q = spec.Q;
    if (!detail::valid_cutoff(f0, Ts) || !detail::valid_Q(Q)) {
        return detail::refused<BiquadResult<T>>(detail::cutoff_status(Ts));
    }
    const auto h = detail::bilinear_basis(f0, Ts);
    auto       out = detail::bilinear_section({.low = h.low, .mid = -h.mid / Q, .high = h.high}, {.low = h.low, .mid = h.mid / Q, .high = h.high}, Ts);
    if (out.success) {
        out.b0 = out.a2; // the denominator reversed, to the bit
        out.b1 = out.a1;
        out.b2 = T{1};
        out.b_dc = out.a_dc;
    }
    return out;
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
constexpr BiquadResult<T> first_order_section(const FirstOrderSectionResult<T>& c) {
    return BiquadResult<T>{.b0 = c.b0, .b1 = c.b1, .b2 = T{0}, .a1 = c.a1, .a2 = T{0}, .b_dc = c.b_dc, .a_dc = c.a_dc, .Ts = c.Ts, .success = c.success, .status = c.status};
}

} // namespace detail

/**
 * @brief Designs a Butterworth low-pass of order N as a cascade of sections, which BiquadCascade runs.
 *
 * Designs a Butterworth low-pass of any order as a cascade of second-order sections. The passband is
 * flat, the gain at the cutoff is −3 dB exactly, and above it the filter rolls off at 20·N dB per decade.
 * The DC gain of each section is 1.
 *
 * `design::lowpass` designs the same filter for orders 1 to 4 as one difference equation. Choose the
 * sections instead in two cases:
 * - The order is above 4.
 * - The order is 3 or 4, the filter runs in float, and the cutoff is below about a hundredth of the
 *   sample rate. The rounding of one difference equation then moves its poles far enough to distort the
 *   filter or make it unstable. Each section holds only its own pole pair, which the rounding moves little.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto   kSmooth = design::lowpass_sections<6>({.cutoff = 200.0}, kTs); // 3 sections
 * static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
 * @endcode
 *
 * @tparam N The order of the filter, 1 or more.
 * @param spec The cutoff [Hz], inside (0, Nyquist).
 * @param Ts The sample time [s], finite and positive.
 * @return The sections, (N + 1) / 2 of them, and their sample time (@ref SecondOrderSectionsResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the cutoff is not inside (0, Nyquist), or is so far below the sample rate that
 *   `T` does not hold the poles of a section (`design::lowpass_2nd` gives the limit).
 *
 * @par Algorithm
 * Section @f$k@f$ is the prewarped Tustin design of `design::lowpass_2nd` at the same cutoff, with
 * @f[
 *   Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},\qquad k = 1 \dots \lfloor N/2 \rfloor.
 * @f]
 * An odd order adds a `design::lowpass_1st` section, which comes first. The others run from the lowest Q
 * to the highest.
 *
 * @note Compare with MATLAB®'s `[z, p, k] = butter(N, 2 * fc * Ts); sos = zp2sos(z, p, k)`.
 */
template<size_t N, typename T = double>
    requires(N >= 1)
constexpr SecondOrderSectionsResult<(N + 1) / 2, T> lowpass_sections(const CutoffSpec<T>& spec, T Ts) {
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
 * @brief Designs a Butterworth high-pass of order N as a cascade of sections, which BiquadCascade runs.
 *
 * Designs a Butterworth high-pass of any order as a cascade of second-order sections. The gain is 0 at
 * DC, −3 dB at the cutoff exactly, and 1 at Nyquist. Below the cutoff the filter rolls off at 20·N dB per
 * decade.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto   kWashout = design::highpass_sections<4>({.cutoff = 20.0}, kTs); // 2 sections
 * static constinit Law<kWashout, float> washout; // each tick: y = washout.step(x);
 * @endcode
 *
 * In float, a cutoff far below the sample rate moves by up to 7 % at fc·Ts = 1e-4, and below about 5e-5 the
 * design is refused, as `design::lowpass_2nd` explains.
 *
 * @tparam N The order of the filter, 1 or more.
 * @param spec The cutoff [Hz], inside (0, Nyquist).
 * @param Ts The sample time [s], finite and positive.
 * @return The sections, (N + 1) / 2 of them, and their sample time (@ref SecondOrderSectionsResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the cutoff is not inside (0, Nyquist), or is so far below the sample rate that
 *   `T` does not hold the poles of a section (`design::lowpass_2nd` gives the limit).
 *
 * @par Algorithm
 * Section @f$k@f$ is the design of `design::highpass_2nd` at the same cutoff, with
 * @f[
 *   Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},\qquad k = 1 \dots \lfloor N/2 \rfloor.
 * @f]
 * An odd order adds a `design::highpass_1st` section, which comes first. The others run from the lowest Q
 * to the highest.
 *
 * @note Compare with MATLAB®'s `[z, p, k] = butter(N, 2 * fc * Ts, 'high'); sos = zp2sos(z, p, k)`.
 */
template<size_t N, typename T = double>
    requires(N >= 1)
constexpr SecondOrderSectionsResult<(N + 1) / 2, T> highpass_sections(const CutoffSpec<T>& spec, T Ts) {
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
 * @brief Designs the continuous Butterworth low-pass of order N, for an analysis in s.
 *
 * Designs a Butterworth low-pass of order 1 to 4, the filter with the flattest passband for its order.
 * The DC gain is 1, the gain at the cutoff is −3 dB, and above it the filter rolls off at 20·N dB per
 * decade. For a higher order, or a low cutoff in float, use `design::lowpass_sections`.
 *
 * The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.
 *
 * @tparam N The order of the filter, 1 to 4.
 * @param spec The cutoff [Hz], finite and positive.
 * @return The filter as a transfer function in s, in `tf` (@ref TransferFunctionResult). With `Ts`, the
 *         coefficients of the sampled filter, in a LowPassResult.
 *
 * @par Errors
 * - `invalid_parameter`: the cutoff is not finite and positive.
 *
 * @par Algorithm
 * The continuous filter is
 * @f[
 *   H(s) = \frac{\omega_c^N}{(s + \omega_c)^{N \bmod 2}\, \prod_{k=1}^{\lfloor N/2 \rfloor} \left(s^2 + (\omega_c/Q_k)\,s + \omega_c^2\right)},\qquad
 *   Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},
 * @f]
 * with @f$\omega_c = 2 \pi f_c@f$.
 *
 * @note Compare with MATLAB®'s `butter(N, 2 * pi * fc, 's')`.
 */
template<size_t N, typename T = double>
    requires(N >= 1 && N <= 4)
constexpr TransferFunctionResult<N + 1, N + 1, T> lowpass(const CutoffSpec<T>& spec) {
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
 * @brief Designs the sampled Butterworth low-pass of order N as one difference equation, which LowPass
 *        runs.
 *
 * With `Ts`, the gain at the cutoff is −3 dB exactly, however close the cutoff is to Nyquist.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kSmooth = design::lowpass<2>({.cutoff = 20.0}, kTs);
 * static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
 * @endcode
 *
 * `design::lowpass_sections` designs the same filter as a cascade of sections. Choose it for an order
 * above 4, and for order 3 or 4 in float with a cutoff below about a hundredth of the sample rate. The
 * rounding of one difference equation moves poles near z = 1 far more than it moves them in a section.
 * In float, an order-3 design can be refused below about fc·Ts = 1e-3, and an order-4 design below about
 * 4e-3.
 *
 * @tparam N The order of the filter, 1 to 4.
 * @param spec The cutoff [Hz], inside (0, Nyquist).
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the difference equation and its sample time (@ref LowPassResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the cutoff is not inside (0, Nyquist), or is so close to 0 or to Nyquist that
 *   the coefficients rounded to `T` do not give a stable filter.
 *
 * @par Algorithm
 * The sampled filter is the cascade of `design::lowpass_sections` with its denominators multiplied out.
 * The bilinear transform puts every zero at @f$z = -1@f$, so the numerator is @f$g\,(1 + z^{-1})^N@f$, and
 * @f$g@f$ is set from the rounded denominator for a DC gain of 1. The design then checks that the rounded
 * denominator has every root inside the unit circle.
 *
 * @note Compare with MATLAB®'s `butter(N, 2 * fc * Ts)`.
 */
template<size_t N, typename T = double>
    requires(N >= 1 && N <= 4)
constexpr LowPassResult<N, T> lowpass(const CutoffSpec<T>& spec, T Ts) {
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
 * @brief Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs.
 *
 * Designs a peaking section, which boosts or cuts a band around one frequency. The gain is `gain_db` at
 * the center and 0 dB at DC and at Nyquist. A cut undoes a boost of the same size, center, and Q.
 *
 * @code
 * constexpr double kTs = 1.0 / 48000.0;
 * constexpr auto   kPeak = design::peaking({.frequency = 1000.0, .gain_db = 6.0, .Q = 2.0}, kTs);
 * static constinit Law<kPeak, float> peak; // each tick: y = peak.step(x);
 * @endcode
 *
 * @param spec The frequency [Hz], inside (0, Nyquist), the gain there [dB], and Q, finite and positive.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the frequency is not inside (0, Nyquist), Q is not finite and positive, the gain
 *   is not finite or too extreme for `T`, or `T` does not hold the poles inside the unit circle, as at a
 *   frequency below about 5e-5 of the sample rate in float.
 *
 * @par Algorithm
 * The section is the bilinear transform of the cookbook's prototype, prewarped at the spec's frequency
 * @f$f_0@f$. With @f$s@f$ in units of @f$2 \pi f_0@f$ the prototype is
 * @f[
 *   H(s) = \frac{s^2 + (A/Q)\,s + 1}{s^2 + s/(A\,Q) + 1},\qquad A = 10^{g/40},
 * @f]
 * where @f$g@f$ is the gain in dB.
 *
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
constexpr BiquadResult<T> peaking(const EqualizerSpec<T>& spec, T Ts) {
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
    const T    A = *amplitude;
    const auto h = detail::bilinear_basis(f0, Ts);
    const T    alpha = h.mid / Q;
    return detail::bilinear_section({.low = h.low, .mid = alpha * A, .high = h.high}, {.low = h.low, .mid = alpha / A, .high = h.high}, Ts);
}

/**
 * @brief Designs a low shelf from its corner, its gain, and its Q, which `Biquad` runs.
 *
 * Designs a low shelf, which boosts or cuts every frequency below a corner. The gain is `gain_db` at DC,
 * half of it (in dB) at the corner, and 0 dB at Nyquist.
 *
 * @code
 * constexpr double kTs = 1.0 / 48000.0;
 * constexpr auto   kBass = design::lowshelf({.frequency = 200.0, .gain_db = 6.0}, kTs);
 * static constinit Law<kBass, float> bass; // each tick: y = bass.step(x);
 * @endcode
 *
 * @param spec The frequency [Hz], inside (0, Nyquist), the gain there [dB], and Q, finite and positive.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the frequency is not inside (0, Nyquist), Q is not finite and positive, the gain
 *   is not finite or too extreme for `T`, or `T` does not hold the poles inside the unit circle, as at a
 *   frequency below about 5e-5 of the sample rate in float.
 *
 * @par Algorithm
 * The section is the bilinear transform of the cookbook's prototype, prewarped at the spec's frequency
 * @f$f_0@f$. With @f$s@f$ in units of @f$2 \pi f_0@f$ the prototype is
 * @f[
 *   H(s) = A\,\frac{s^2 + (\sqrt{A}/Q)\,s + A}{A\,s^2 + (\sqrt{A}/Q)\,s + 1},\qquad A = 10^{g/40},
 * @f]
 * where @f$g@f$ is the gain in dB.
 *
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
constexpr BiquadResult<T> lowshelf(const EqualizerSpec<T>& spec, T Ts) {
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
    const T    A = *amplitude;
    const auto h = detail::bilinear_basis(fc, Ts);
    const T    mid = damp::sqrt(A) * h.mid / Q;
    return detail::bilinear_section({.low = A * A * h.low, .mid = A * mid, .high = A * h.high}, {.low = h.low, .mid = mid, .high = A * h.high}, Ts);
}

/**
 * @brief Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs.
 *
 * Designs a high shelf, which boosts or cuts every frequency above a corner. The gain is 0 dB at DC, half
 * of `gain_db` (in dB) at the corner, and `gain_db` at Nyquist.
 *
 * @code
 * constexpr double kTs = 1.0 / 48000.0;
 * constexpr auto   kTreble = design::highshelf({.frequency = 5000.0, .gain_db = -6.0}, kTs);
 * static constinit Law<kTreble, float> treble; // each tick: y = treble.step(x);
 * @endcode
 *
 * @param spec The frequency [Hz], inside (0, Nyquist), the gain there [dB], and Q, finite and positive.
 * @param Ts The sample time [s], finite and positive.
 * @return The coefficients of the section and its sample time (@ref BiquadResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the frequency is not inside (0, Nyquist), Q is not finite and positive, the gain
 *   is not finite or too extreme for `T`, or `T` does not hold the poles inside the unit circle, as at a
 *   frequency below about 5e-5 of the sample rate in float.
 *
 * @par Algorithm
 * The section is the bilinear transform of the cookbook's prototype, prewarped at the spec's frequency
 * @f$f_0@f$. With @f$s@f$ in units of @f$2 \pi f_0@f$ the prototype is
 * @f[
 *   H(s) = A\,\frac{A\,s^2 + (\sqrt{A}/Q)\,s + 1}{s^2 + (\sqrt{A}/Q)\,s + A},\qquad A = 10^{g/40},
 * @f]
 * where @f$g@f$ is the gain in dB.
 *
 * @see "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
 */
template<typename T = float>
constexpr BiquadResult<T> highshelf(const EqualizerSpec<T>& spec, T Ts) {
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
    const T    A = *amplitude;
    const auto h = detail::bilinear_basis(fc, Ts);
    const T    mid = damp::sqrt(A) * h.mid / Q;
    return detail::bilinear_section({.low = A * h.low, .mid = A * mid, .high = A * A * h.high}, {.low = A * h.low, .mid = mid, .high = h.high}, Ts);
}
} // namespace design

} // namespace damp
