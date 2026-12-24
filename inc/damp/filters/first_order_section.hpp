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
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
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

/** @brief b0 + b1 + b2, a section's numerator at DC, as its taps hold it: the first two added first, fenced as in dc_denominator. */
template<typename T>
[[nodiscard]] constexpr T dc_numerator(T b0, T b1, T b2 = T{0}) {
    return assoc_barrier(assoc_barrier(b0 + b1) + b2);
}

/** @brief A section's gain at DC from its sums at z = 1, @p b_dc/@p a_dc: exactly 1 where they are equal, and 0 with a pole at z = 1, which has none. */
template<typename T>
[[nodiscard]] constexpr T dc_gain(T b_dc, T a_dc) {
    return (a_dc != T{0}) ? b_dc / a_dc : T{0};
}

/** @brief Whether the coefficient @p c of a section on @p Store is a term: on a `constexpr` design's Law only where it is not exactly 0 (a first-order section's b₂ and a₂, a high-pass's numerator at z = 1). */
template<typename Store, typename T>
[[nodiscard]] consteval bool section_holds(T Store::Set::* c) {
    if constexpr (Store::constant) {
        return Store::set.*c != T{0};
    } else {
        static_cast<void>(c);
        return true;
    }
}

/** @brief The terms of a section's rise whose coefficients it holds (section_holds): on a `constexpr` design's Law, a term whose coefficient is exactly 0 is left out. */
enum class SectionTerms : uint8_t {
    none = 0,       ///< Neither: the rise is 0
    b_dc = 1U << 0, ///< β·x[n−1], β the numerator at z = 1
    b0 = 1U << 1,   ///< b₀·Δx[n]
};

/** @brief SectionTerms is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<SectionTerms> = true;

/** @brief A section's β·x[n−1] + b₀·Δx[n], of the terms in @p Terms alone: one whose coefficient is not held (section_holds) is exactly 0 on a `constexpr` design's Law. */
template<SectionTerms Terms, typename T>
[[nodiscard]] constexpr T section_rise(T b_dc, T b0, T x1, T dx) {
    constexpr bool kBdc = has(Terms, SectionTerms::b_dc);
    constexpr bool kB0 = has(Terms, SectionTerms::b0);
    if constexpr (kBdc && kB0) {
        return (b_dc * x1) + (b0 * dx);
    } else if constexpr (kBdc) {
        static_cast<void>(b0);
        static_cast<void>(dx);
        return b_dc * x1;
    } else if constexpr (kB0) {
        static_cast<void>(b_dc);
        static_cast<void>(x1);
        return b0 * dx;
    } else {
        static_cast<void>(b_dc);
        static_cast<void>(b0);
        static_cast<void>(x1);
        static_cast<void>(dx);
        return T{0};
    }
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
    // fenced: clang's fast-math folds T → U → T to nothing
    const auto held = section_margins(static_cast<T>(assoc_barrier(static_cast<U>(a1))), static_cast<T>(assoc_barrier(static_cast<U>(a2))));
    return margin_kept(exact.dc, held.dc) && margin_kept(exact.nyquist, held.nyquist) && margin_kept(exact.loss, held.loss);
}

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::dc_denominator;
using ::damp::detail::dc_numerator;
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
 *
 * Beside the taps it carries the numerator and the denominator at z = 1, b_dc = b0 + b1 and a_dc = 1 + a1,
 * which FirstOrderSection runs on; the filter's gain at DC is b_dc/a_dc. Far below the sample rate 1 + a1 is
 * small and a1 near −1, so the rounded a1 holds 1 + a1 only to ε/(1 + a1); the designs form both sums without
 * that rounding.
 *
 * Taps of your own need no sums: leave both out, and the section forms them from the taps. It does the same
 * where a sum disagrees with its taps by more than rounding, as after you change a tap of a design.
 */
template<typename T = float>
struct [[nodiscard]] FirstOrderSectionResult {
    T b0{0}, /**< Coefficient of x[n] */ b1{0}, /**< Coefficient of x[n−1] */ a1{0}; ///< Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹: the tick subtracts a1·y[n−1]

    T b_dc{detail::dc_numerator(b0, b1)};     ///< b0 + b1, the numerator at z = 1: filled by the design, without the taps' rounding. Leave it out with taps of your own
    T a_dc{detail::dc_denominator(a1, T{0})}; ///< 1 + a1, the denominator at z = 1: filled by the design, without the taps' rounding. Leave it out with taps of your own

    T Ts{}; ///< [s] The sample time the coefficients are for, > 0

    bool         success{true};            ///< status == DesignStatus::ok: true by default, so taps you fill in run as given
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
    constexpr FirstOrderSectionResult<U> as() const {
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

/**
 * @brief The sums at z = 1 a section runs on: the result's own b_dc and a_dc where they agree with its taps
 *        to the taps' rounding, else the taps' sums (taps changed after the design, or set one by one)
 *
 * A design forms the sums without its taps' rounding, which a float section far below the sample rate needs
 * (#528). Taps changed after it, `g.a1 *= 0.99f`, or a result filled member by member, would otherwise run on
 * sums that are not theirs, and the filter would keep a gain at DC its taps do not have. The tolerance is 16 ε
 * of the taps' magnitudes, far past what rounding a design's taps leaves and far below any change a user
 * makes to them; the numerator's at the scale of the gain at DC too, as a low-pass forms its numerator's taps
 * from its denominator's, and alone at a pole at z = 1, whose gain at DC is not finite. Each sum is kept or
 * taken from its taps on its own: a numerator changed without its b_dc keeps the design's a_dc. Scaling the
 * numerator of a section far below the sample rate stays within the numerator's tolerance: scale b_dc with them.
 *
 * @param d A BiquadResult or a FirstOrderSectionResult
 * @return The two sums, b and a, in the result's scalar
 */
template<typename R>
[[nodiscard]] constexpr auto kept_sums(const R& d) {
    using U = damp::remove_cvref_t<decltype(d.b0)>;
    U b = d.b0 + d.b1;
    U a = U{1} + d.a1;
    U nb = damp::abs(d.b0) + damp::abs(d.b1);
    U na = U{1} + damp::abs(d.a1);
    if constexpr (requires { d.b2; }) {
        b = b + d.b2;
        a = a + d.a2;
        nb = nb + damp::abs(d.b2);
        na = na + damp::abs(d.a2);
    }
    const U tol = U{16} * damp::numeric_limits<U>::epsilon();
    // The numerator's taps may be formed from the denominator's (a low-pass's b0 = b1 = (1 + a1)/2): their sum then
    // carries the denominator's rounding at the gain's scale, b_dc/a_dc. Compared multiplied through by a_dc, no
    // division; at a pole at z = 1 (a_dc = 0) that scale is not finite and no low-pass forms its taps so, and the
    // numerator is compared alone.
    const U    a_dc = damp::abs(d.a_dc);
    const U    off_b = damp::abs(d.b_dc - b);
    const bool kept_a = damp::abs(d.a_dc - a) <= tol * na;
    const bool kept_b = (a_dc == U{0}) ? off_b <= tol * nb : off_b * a_dc <= tol * ((nb * a_dc) + (damp::abs(d.b_dc) * na));
    struct Sums {
        U b; ///< b0 + b1 (+ b2)
        U a; ///< 1 + a1 (+ a2)
    };
    return Sums{kept_b ? d.b_dc : b, kept_a ? d.a_dc : a};
}

} // namespace detail

namespace design::detail {
using ::damp::detail::kept_sums;
} // namespace design::detail

namespace detail {

/**
 * @brief A first-order section's coefficients as its tick runs them, and its period: the members a FirstOrderSection holds, or the constants of a `constexpr` design's Law<kRes, T>.
 *
 * The numerator and the denominator at z = 1 in place of b1 and a1, as in BiquadSet.
 */
template<typename T, Checked C = Checked::at_run_time>
struct FirstOrderSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    T b0{T{0}};   ///< On x[n] − x[n−1]
    T b_dc{T{0}}; ///< b0 + b1, the numerator at z = 1, on x[n−1]
    T a_dc{T{1}}; ///< 1 + a1, the denominator at z = 1, on −y[n−1]
    T Ts{T{0}};   ///< [s] The sample time
};

/**
 * @brief The coefficients of the design @p result in the scalar @p T: nullopt for a failed one, one whose pole T loses (FirstOrderSectionResult::as), an entry that is not finite, or a Ts that is not finite and positive.
 *
 * The sums are the design's, b_dc and a_dc, rounded to T once. Refused, too, where T loses the margin
 * 1 − a1 = 2 − a_dc that the set holds (margin_kept).
 */
template<typename T, Checked C = Checked::at_run_time, typename U>
[[nodiscard]] constexpr damp::optional<FirstOrderSet<T, C>> first_order_set(const design::FirstOrderSectionResult<U>& result) {
    const auto                sums = kept_sums(result);
    const FirstOrderSet<T, C> set{.b0 = static_cast<T>(result.b0), .b_dc = static_cast<T>(sums.b), .a_dc = static_cast<T>(sums.a), .Ts = static_cast<T>(result.Ts)};
    const U                   nyquist = U{2} - static_cast<U>(assoc_barrier(set.a_dc));
    const bool                finite = damp::isfinite(set.b0) && damp::isfinite(set.b_dc) && damp::isfinite(set.a_dc);
    const bool                runs = damp::as<T>(result).success && damp::finite_positive(set.Ts) && finite && margin_kept(section_margins(result.a1, U{0}).nyquist, nyquist);
    return runs ? damp::optional{set} : damp::nullopt;
}

} // namespace detail

/**
 * @brief Runs a first-order IIR section, such as a high-pass (washout) or a low-pass.
 *
 * Call `step(x)` once per sample period. The design sets the shape: `design::lowpass_1st` smooths a signal, as
 * an RC filter or an exponential moving average does; `design::highpass_1st` removes its DC part and its slow
 * drift, as a DC blocker or a washout does; and `design::to_coeffs` converts a first-order model of your own,
 * such as a lead or a lag. Use a high-pass to remove the drift of an integrating sensor, to AC-couple a signal,
 * or to take a perturbation from its operating point.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kWashout = design::highpass_1st({.cutoff = 2.0}, kTs); // 2 Hz at 1 kHz
 *
 * static constinit Law<kWashout, float> washout; // the coefficients are constants of the type
 * float ac = washout.step(sample);               // once per sample, on each reading
 *
 * static constinit FirstOrderSection<float> tunable{kWashout}; // the coefficients are members, which set_gains changes
 * @endcode
 *
 * In float the section keeps its gain at DC to a few ulps, designed in float or in double, down to a cutoff of
 * about fs/10⁷.
 *
 * `set_gains` needs the coefficients as members: the runtime itself or `Law<kRes, T>::Tunable`. `Law<kRes, T>`
 * holds them as constants of its type and has no `set_gains`.
 *
 * The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not
 * compile where the filter is constant-evaluated, as above. At run time, and without a design, the filter
 * outputs 0 and valid() is false.
 *
 * @note The tick does not test its input. A sample that is not finite stays in the delay line, and in
 *       every output, until reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @par Algorithm
 * The section is the direct form written around z = 1, as Biquad's, with the numerator and the denominator
 * at z = 1, @f$\beta = b_0 + b_1@f$ and @f$\kappa = 1 + a_1@f$, and the rounding of the output fed back:
 * @f[
 *   d[n] = \beta\,x[n-1] + b_0\,\Delta x[n] - \kappa\,y[n-1] + e[n-1],\qquad
 *   y[n] = y[n-1] + d[n],\qquad e[n] = d[n] - (y[n] - y[n-1]),
 * @f]
 * with @f$\Delta x[n] = x[n] - x[n-1]@f$. Without e it is Direct Form I term for term,
 * @f$y[n] = b_0\,x[n] + b_1\,x[n-1] - a_1\,y[n-1]@f$. e is what the rounded sum y lost of d, exactly
 * (Fast2Sum, where |d| ≤ |y[n−1]|), and goes into the next increment: y and e hold the output to about ε²,
 * and the rounding of y moves it by an ulp at most.
 *
 * What it guards against. Far below the sample rate the pole sits next to z = 1, and each sample adds
 * κ·(x − y) to the output, which is lost to rounding once it is under half an ulp of y: without e, a float
 * section would stall about ε/κ off its gain at DC. Carried in e, the increments add up: it settles within a
 * few ulps of its gain at DC, from the rounding of βx and κy, down to fc = fs/10⁷. It costs four additions and
 * one word of state more than Direct Form I.
 *
 * @see "The implementation of recursive digital filters for high-fidelity audio" (Dattorro, 1988),
 *      J. Audio Eng. Soc. 36(11): error feedback, the rounding of the accumulator fed into the next sample
 * @see "A floating-point technique for extending the available precision" (Dekker, 1971), Numerische
 *      Mathematik 18(3): Fast2Sum, the rounding error of a sum, exact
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

    static constexpr bool kB0 = detail::section_holds<Store, T>(&Store::Set::b0);    ///< b₀ is a term
    static constexpr bool kBdc = detail::section_holds<Store, T>(&Store::Set::b_dc); ///< β is

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{}; ///< The coefficients: members, or no storage on a `constexpr` design's Law<kRes, T>

    T x1_{T{0}}; ///< x[n−1]
    T y1_{T{0}}; ///< y[n−1]
    T e1_{T{0}}; ///< What y[n−1] lost of its increment when it was rounded, carried into the next one

    /** @brief It runs a design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a filter with no design: it outputs 0 and is not valid() until set_gains installs one. */
    constexpr FirstOrderSection() = default;

    /**
     * @brief Constructs the filter from its design.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the filter
     * outputs 0 and is not valid().
     */
    constexpr FirstOrderSection(const design::FirstOrderSectionResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
    {
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result))); // a refused design leaves zero coefficients: the output is 0
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    /** @brief Constructs the filter from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr FirstOrderSection(const design::FirstOrderSectionResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : FirstOrderSection(damp::as<T>(result)) {}

    // ---- the tick -----------------------------------------------------------------------

    /** @brief Filters one sample and returns the output. */
    constexpr T step(T x) {
        const T d = rise(x1_, x - x1_) - (k_->a_dc * y1_) + e1_;
        const T y = detail::assoc_barrier(y1_ + d);
        e1_ = d - detail::assoc_barrier(y - y1_); // what y lost of d, fenced: -ffast-math would make it 0
        x1_ = x;
        y1_ = y;
        return y;
    }

    /** @brief Clears the delay line and keeps the coefficients. */
    constexpr void reset() {
        x1_ = T{0};
        y1_ = T{0};
        e1_ = T{0};
    }

    /**
     * @brief Starts the filter at rest on a constant input @p x: a step(x) gives @p x times the gain at DC, with no transient.
     *
     * Use it to start a sensor's filter on its first reading. A filter with a pole at z = 1 has no such rest,
     * and starts from an output of 0.
     *
     * @return True when it restarted. False, with nothing changed, for a value that is not finite.
     */
    [[nodiscard]] constexpr bool reset(T x) {
        if (!damp::isfinite(x)) {
            return false;
        }
        x1_ = x;
        y1_ = x * detail::dc_gain(k_->b_dc, k_->a_dc);
        e1_ = T{0};
        return true;
    }

    /** @brief Returns the last output, y[n−1] of the delay line. */
    [[nodiscard]] constexpr T last_output() const { return y1_; }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns true when the filter runs a design, false when default-constructed or built from a design it refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns the coefficients in force and their sample time, as set_gains takes them.
     *
     * Its `success` is false while the filter is not valid().
     */
    constexpr design::FirstOrderSectionResult<T> gains() const {
        const T                            b1 = k_->b_dc - k_->b0;
        const T                            a1 = k_->a_dc - T{1};
        design::FirstOrderSectionResult<T> out{.b0 = k_->b0, .b1 = b1, .a1 = a1, .b_dc = k_->b_dc, .a_dc = k_->a_dc, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Installs the coefficients of another design, in any scalar, and keeps the delay line.
     *
     * @param result The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, one whose pole this
     *         scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::FirstOrderSectionResult<U>& result) {
        const auto set = detail::first_order_set<T, Store::Set::checked>(result);
        if (set) {
            k_.set = *set;
            valid_ = true;
        }
        return set.has_value();
    }

private:
    // ---- the tick -----------------------------------------------------------------------

    /** @brief β·x[n−1] + b₀·Δx[n] (detail::section_rise). */
    [[nodiscard]] constexpr T rise(T x1, T dx) const {
        return detail::section_rise<detail::part_if(kBdc, detail::SectionTerms::b_dc) | detail::part_if(kB0, detail::SectionTerms::b0)>(k_->b_dc, k_->b0, x1, dx);
    }
    // ---- the library's internals --------------------------------------------------------

    friend struct detail::Access; // a composite moves the point its input is taken about

    /**
     * @brief Take the input, from the next tick on, as though it had always been @p dx higher: the delay line
     *        moves by dx, and the output by dx times the gain at DC, with no transient
     * @return How far the output moved
     */
    constexpr T shift_inputs(T dx) {
        const T dy = dx * detail::dc_gain(k_->b_dc, k_->a_dc);
        x1_ += dx;
        y1_ += dy;
        return dy;
    }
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
        return first_order_set<T, Checked::where_declared>(Res);
    }
};

} // namespace detail

} // namespace damp
