// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file first_order_section.hpp
 * @brief Runs a first-order IIR section: FirstOrderSection, and the design result it runs
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace detail {

/**
 * @brief 1 + a1 + a2, a section's denominator at DC, exact for the taps as they are where it is small
 *
 * The two terms that cancel are added first. Fenced, so -ffast-math does not cancel the sum against what a1
 * and a2 were formed from: it is 0 where the rounded taps have lost the poles next to z = 1, and a low-pass
 * scaled by it would output 0 (#503).
 */
template<typename T>
[[nodiscard]] constexpr T dc_denominator(T a1, T a2) {
    a1 = assoc_barrier(a1);
    a2 = assoc_barrier(a2);
    return (a1 < T{-0.5}) ? assoc_barrier(T{1} + a1) + a2 : assoc_barrier(T{1} + a2) + a1;
}

/** @brief A section's distances from the edges of the stability triangle: its poles are inside the unit circle exactly where all three are positive. */
template<typename T>
struct SectionMargins {
    T dc{};      ///< 1 + a1 + a2: 0 with a pole on z = 1
    T nyquist{}; ///< 1 − a1 + a2: 0 with a pole on z = −1
    T loss{};    ///< 1 − a2: 0 with a complex pair on the circle
};

/** @brief The margins that the taps a1 and a2 hold. */
template<typename T>
[[nodiscard]] constexpr SectionMargins<T> section_margins(T a1, T a2) {
    return {.dc = dc_denominator(a1, a2), .nyquist = dc_denominator(-a1, a2), .loss = T{1} - assoc_barrier(a2)};
}

/** @brief Whether a margin that rounded taps hold is off from the exact one by less than half, so a stable section stays stable and its poles stay near their places. False where the exact one is 0. */
template<typename T>
[[nodiscard]] constexpr bool within_half(T exact, T held) {
    return damp::abs(held - exact) < exact / T{2};
}

/** @brief within_half(exact, held), or true for a margin that T does not resolve itself, as a pole on the circle has. */
template<typename T>
[[nodiscard]] constexpr bool margin_kept(T exact, T held) {
    return !(exact > T{8} * eps<T>()) || within_half(exact, held);
}

/** @brief Whether a section keeps its poles when its taps round from T to U (margin_kept on each margin). */
template<typename U, typename T>
[[nodiscard]] constexpr bool keeps_poles(T a1, T a2) {
    const auto exact = section_margins(a1, a2);
    const auto held = section_margins(static_cast<T>(assoc_barrier(static_cast<U>(a1))), static_cast<T>(assoc_barrier(static_cast<U>(a2)))); // fenced: clang's fast-math folds T → U → T to nothing
    return margin_kept(exact.dc, held.dc) && margin_kept(exact.nyquist, held.nyquist) && margin_kept(exact.loss, held.loss);
}

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::dc_denominator;
using ::damp::detail::keeps_poles;
using ::damp::detail::section_margins;
using ::damp::detail::SectionMargins;
using ::damp::detail::within_half;

} // namespace detail

/**
 * @brief Holds the coefficients of a first-order section, which FirstOrderSection runs.
 *
 * The section is
 * @f[
 *   y[n] = b_0\,x[n] + b_1\,x[n-1] - a_1\,y[n-1],\qquad H(z) = \frac{b_0 + b_1 z^{-1}}{1 + a_1 z^{-1}}.
 * @f]
 * a1 is the coefficient of the denominator, as in MATLAB®, and the recursion subtracts it. Some filter
 * libraries store the negated value: negate a1 for them.
 */
template<typename T = float>
struct [[nodiscard]] FirstOrderSectionResult {
    T b0{0}, /**< Coefficient of x[n] */ b1{0}, /**< Coefficient of x[n−1] */ a1{0}; ///< Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹: the tick subtracts a1·y[n−1]

    T Ts{}; ///< [s] The sample time the coefficients are for, > 0

    bool         success{true};            ///< status == DesignStatus::ok (a hand-built set is a valid design)
    DesignStatus status{DesignStatus::ok}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Converts the coefficients to the scalar U.
     *
     * Refused (invalid_parameter) where U loses a pole next to the unit circle, as of a filter far below the
     * sample rate: 1 + a1 or 1 − a1 is off by half or more.
     *
     * @tparam U The scalar to convert to
     * @return The same design in U
     */
    template<typename U>
    [[nodiscard]] constexpr FirstOrderSectionResult<U> as() const {
        return (success && !detail::keeps_poles<U>(a1, T{0})) ? detail::refused<FirstOrderSectionResult<U>>(DesignStatus::invalid_parameter) : detail::convert<T, U>(*this);
    }

    /**
     * @brief Returns the section as a discrete state-space model, in controllable canonical form.
     *
     * The model is H(z) = (b0 + b1·z⁻¹)/(1 + a1·z⁻¹) at the design's Ts, for an analysis or a simulation in
     * discrete time. `design::to_coeffs` is the inverse.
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

/** @brief The coefficients of the design @p design in the scalar @p T: nullopt for a failed one, one whose pole T loses (FirstOrderSectionResult::as), an entry that is not finite, or a Ts that is not finite and positive. */
template<typename T, bool Checked = false, typename U>
[[nodiscard]] constexpr damp::optional<FirstOrderSet<T, Checked>> first_order_set(const design::FirstOrderSectionResult<U>& design) {
    const auto                      c = design.template as<T>();
    const FirstOrderSet<T, Checked> set{.b0 = c.b0, .b1 = c.b1, .a1 = c.a1, .Ts = c.Ts};
    const bool                      runs = c.success && damp::finite_positive(set.Ts) && damp::isfinite(set.b0) && damp::isfinite(set.b1) && damp::isfinite(set.a1);
    return runs ? damp::optional{set} : damp::nullopt;
}

} // namespace detail

/**
 * @brief Runs a first-order IIR section, such as a high-pass (washout) or a low-pass.
 *
 * Call `step(x)` once per sample period. The design sets the shape: `design::highpass_1st` removes the DC
 * part and the slow drift of a signal, `design::lowpass_1st` smooths it, and `design::to_coeffs` converts
 * a first-order model of your own. Use a high-pass to remove the drift of an integrating sensor, to
 * AC-couple a signal, or to take a perturbation from its operating point.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kWashout = design::highpass_1st({.cutoff = 2.0}, kTs); // 2 Hz at 1 kHz
 *
 * static constinit Law<kWashout, float> washout; // the coefficients are constants of the type
 * float ac = washout.step(sample);               // once per sample
 *
 * static constinit FirstOrderSection<float> tunable{kWashout}; // the coefficients are members, which set_gains changes
 * @endcode
 *
 * The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time
 * the filter outputs 0 and valid() is false.
 *
 * @note The tick does not test its input. A sample that is not finite stays in the delay line, and in
 *       every output, until reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @par Algorithm
 * The section runs in Direct Form I:
 * @f[
 *   y[n] = b_0\,x[n] + b_1\,x[n-1] - a_1\,y[n-1].
 * @f]
 *
 * @see design::highpass_1st, design::lowpass_1st, Biquad
 *
 * @tparam T Scalar type, float or double.
 * @tparam Gains Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the
 *               constants of its design.
 */
template<typename T = float, typename Gains = void>
class FirstOrderSection {
    using Store = detail::gain_store_t<Gains, detail::FirstOrderSet<T>>; ///< The coefficients' storage
    static constexpr bool kHeld = !Store::constant;                      ///< They are members: set_gains changes them

public:
    /** @brief Constructs a filter with no design: it outputs 0 and is not valid() until set_gains installs one. */
    constexpr FirstOrderSection() = default;

    /** @brief Constructs the filter from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FirstOrderSection(const design::FirstOrderSectionResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FirstOrderSection(result.template as<T>()) {}

    /**
     * @brief Constructs the filter from its design.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the filter
     * outputs 0 and is not valid().
     */
    constexpr FirstOrderSection(const design::FirstOrderSectionResult<T>& c) // NOLINT(google-explicit-constructor): assign-from-design
    {
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(c.success, c.status, set_gains(c))); // a refused design leaves zero coefficients: the output is 0
        } else {
            static_cast<void>(detail::design_runs(c.success, c.status));
        }
    }

    /** @brief Returns true when the filter runs a design, false when default-constructed or built from a design it refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns the coefficients in force and their sample time, as set_gains takes them.
     *
     * Its `success` is false while the filter is not valid().
     */
    [[nodiscard]] constexpr design::FirstOrderSectionResult<T> gains() const {
        design::FirstOrderSectionResult<T> out{.b0 = k_->b0, .b1 = k_->b1, .a1 = k_->a1, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Installs the coefficients of another design, in any scalar, and keeps the delay line.
     *
     * @param c The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, one whose pole this
     *         scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.
     */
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

    /** @brief Filters one sample and returns the output. */
    constexpr T step(T x) {
        const T y = (k_->b0 * x) + (k_->b1 * x1_) - (k_->a1 * y1_);
        x1_ = x;
        y1_ = y;
        return y;
    }

    /** @brief Clears the delay line and keeps the coefficients. */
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
