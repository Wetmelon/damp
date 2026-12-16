// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file first_order_section.hpp
 * @brief First-order IIR section runtime (the first-order counterpart of Biquad)
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

namespace detail {

/**
 * @brief 1 + a1 + a2, a section's denominator at DC, as the sum the section's own taps hold: (1 + a2) first, its terms of one size
 *
 * Fenced, so -ffast-math does not cancel it against what a1 and a2 were formed from: it is 0 where the
 * rounded taps have lost the poles next to z = 1, and a low-pass scaled by it would output 0 (#503).
 */
template<typename T>
[[nodiscard]] constexpr T dc_denominator(T a1, T a2) {
    return assoc_barrier(T{1} + assoc_barrier(a2)) + assoc_barrier(a1);
}

/**
 * @brief Whether a section keeps its poles next to z = 1 when its taps round from T to U: 1 + a1 + a2 is off by less than half
 *
 * The sum is the DC gain's denominator, so past that a low-pass's gain is off by a third or more. One
 * that T does not resolve itself, as a pole on z = 1 has, is not judged.
 */
template<typename U, typename T>
[[nodiscard]] constexpr bool keeps_slow_poles(T a1, T a2) {
    const T dc = dc_denominator(a1, a2);
    const T rounded = static_cast<T>(dc_denominator(static_cast<U>(a1), static_cast<U>(a2)));
    return !(dc > T{8} * eps<T>()) || (damp::abs(rounded - dc) < dc / T{2});
}

} // namespace detail

/**
 * @brief DSP coefficients for first-order IIR filter
 */
template<typename T = float>
struct [[nodiscard]] FirstOrderSectionResult {
    T b0{0}, b1{0}, a1{0};
    T Ts{}; ///< [s] The sample time the coefficients are for, > 0

    bool         success{true};            ///< status == DesignStatus::ok (a hand-built set is a valid design)
    DesignStatus status{DesignStatus::ok}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Convert coefficients to different scalar type
     *
     * Refused (invalid_parameter) where U loses a pole next to z = 1, as a low-pass's far below the sample
     * rate: 1 + a1 is off by half or more.
     *
     * @tparam U Target scalar type
     * @return FirstOrderSectionResult\<U\> with converted coefficients
     */
    template<typename U>
    [[nodiscard]] constexpr FirstOrderSectionResult<U> as() const {
        return (success && !detail::keeps_slow_poles<U>(a1, T{0})) ? detail::refused<FirstOrderSectionResult<U>>(DesignStatus::invalid_parameter) : detail::convert<T, U>(*this);
    }

    /**
     * @brief Discrete state-space realization (controllable canonical form).
     *
     * Returns the z-domain biquad H(z) = (b0 + b1·z⁻¹)/(1 + a1·z⁻¹) as a discrete
     * StateSpace<1,1,1> (Ts > 0) so the design drops into the discrete analysis /
     * simulation tooling. Inverse of `to_coeffs`.
     */
    [[nodiscard]] constexpr StateSpace<1, 1, 1, T> to_state_space() const {
        return StateSpace{
            .A = Matrix<1, 1, T>{{-a1}},
            .B = Matrix<1, 1, T>{{T{1}}},
            .C = Matrix<1, 1, T>{{b1 - (a1 * b0)}},
            .D = Matrix<1, 1, T>{{b0}},
            .Ts = Ts,
        };
    }
};
} // namespace design

namespace detail {

/** @brief A first-order section's coefficients and its period: the members a FirstOrderSection holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, bool Checked = false>
struct FirstOrderSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    T b0{T{0}}; ///< On x[n]
    T b1{T{0}}; ///< On x[n−1]
    T a1{T{0}}; ///< On −y[n−1]
    T Ts{T{0}}; ///< [s] The sample time
};

/** @brief The coefficients of the design @p c in the scalar @p T: nullopt for a failed one, an entry that is not finite, or a Ts that is not finite and positive. */
template<typename T, bool Checked = false, typename U>
[[nodiscard]] constexpr damp::optional<FirstOrderSet<T, Checked>> first_order_set(const design::FirstOrderSectionResult<U>& c) {
    const FirstOrderSet<T, Checked> set{.b0 = static_cast<T>(c.b0), .b1 = static_cast<T>(c.b1), .a1 = static_cast<T>(c.a1), .Ts = static_cast<T>(c.Ts)};
    const bool                      runs = c.success && damp::finite_positive(set.Ts) && damp::isfinite(set.b0) && damp::isfinite(set.b1) && damp::isfinite(set.a1);
    return runs ? damp::optional{set} : damp::nullopt;
}

} // namespace detail

/**
 * @brief First-order IIR section runtime, Direct Form I.
 *
 * Runs any first-order design (design::FirstOrderSectionResult):
 *
 *   y[n] = b0·x[n] + b1·x[n−1] − a1·y[n−1]
 *
 * The design names the shape: design::highpass_1st gives the washout H(s) = s/(s+ωc)
 * (zero DC gain, "remove the DC / slow drift, keep the changes"), design::lowpass_1st
 * the first-order low-pass. A refused design (fc ≤ 0, fc ≥ Nyquist or Ts ≤ 0) does not
 * compile under constant evaluation and outputs 0 at run time.
 *
 * Use the washout to drift-compensate an integrating sensor, AC-couple a signal, or
 * extract a perturbation from its operating point (the same role the
 * extremum-seeking controller uses internally).
 *
 * @code
 * constexpr float kTs = 1.0f / 1000.0f;
 * FirstOrderSection<float> hp{design::highpass_1st({.cutoff = 2.0f}, kTs)}; // 2 Hz washout @ 1 kHz
 * float ac = hp.step(sample);
 * @endcode
 *
 * @note A sample that is not finite is filtered as it is, with no test on the tick: its NaN stays in the delay line, and in every output, until reset(). The application checks its readings, with damp::isfinite.
 *
 * @see design::highpass_1st, design::lowpass_1st, Biquad
 *
 * @tparam Gains Where the coefficients live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Gains = void>
class FirstOrderSection {
    using Store = detail::gain_store_t<Gains, detail::FirstOrderSet<T>>; ///< The coefficients' storage
    static constexpr bool kHeld = !Store::constant;                      ///< They are members: set_gains changes them

public:
    /** @brief Outputs 0, and is not valid(), until it is assigned a design or set_gains installs one. */
    constexpr FirstOrderSection() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FirstOrderSection(const design::FirstOrderSectionResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FirstOrderSection(result.template as<T>()) {}

    /** @brief Construct from first-order design coefficients (design::highpass_1st, design::lowpass_1st). One set_gains refuses does not compile when constant-evaluated; at run time it outputs 0 and is not valid(). */
    constexpr FirstOrderSection(const design::FirstOrderSectionResult<T>& c) // NOLINT(google-explicit-constructor): assign-from-design
    {
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(c.success, c.status, set_gains(c))); // a refused design leaves zero coefficients: the output is 0
        } else {
            static_cast<void>(detail::design_runs(c.success, c.status));
        }
    }

    /** @brief Whether it runs a design: false default-constructed, and on one it refused, whose output is 0. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief The coefficients in force and their period, as set_gains takes them: a failed design where the filter is not valid(). */
    [[nodiscard]] constexpr design::FirstOrderSectionResult<T> gains() const {
        design::FirstOrderSectionResult<T> out{.b0 = k_->b0, .b1 = k_->b1, .a1 = k_->a1, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief [s] The period its design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /** @brief Install the coefficients of another design, in any scalar, the delay line kept: false, nothing changed, for a failed one, an entry that is not finite or a Ts that is not finite and positive. */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::FirstOrderSectionResult<U>& c) {
        const auto set = detail::first_order_set<T, Store::Set::checked>(c);
        if (set) {
            k_.set = *set;
            valid_ = true;
        }
        return set.has_value();
    }

    /** @brief Process one sample (Direct Form I). */
    constexpr T step(T x) {
        const T y = (k_->b0 * x) + (k_->b1 * x1_) - (k_->a1 * y1_);
        x1_ = x;
        y1_ = y;
        return y;
    }

    /** @brief Clear the delay line, the coefficients kept. */
    constexpr void reset() {
        x1_ = T{0};
        y1_ = T{0};
    }

private:
    [[no_unique_address]] Store k_{}; ///< The coefficients: members, or no storage on a `constexpr` design's Law<kRes, T>

    T x1_{T{0}}, y1_{T{0}};

    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false}; ///< It runs a design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
FirstOrderSection(const design::FirstOrderSectionResult<T>&) -> FirstOrderSection<T>;

namespace detail {

/** @brief A first-order filter design deploys as FirstOrderSection. */
template<typename U>
struct law_family<design::FirstOrderSectionResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = FirstOrderSection<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return first_order_set<T, true>(Res);
    }
};

} // namespace detail

} // namespace damp
