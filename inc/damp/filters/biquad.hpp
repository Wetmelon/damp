// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file biquad.hpp
 * @brief Runs second-order IIR sections, one or in series: Biquad and BiquadCascade, and the design results they run
 *
 * The designs are in filters/iir_design.hpp (the shapes, and a Butterworth low-pass or high-pass of
 * any order) and filters/second_order_sections.hpp (any transfer function in z).
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/filters/first_order_section.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace detail {

/** @brief Which of the biquad's optional members an Off stands in for (Off, maybe). */
enum class BiquadSlot : uint8_t {
    biquad_input,     ///< Biquad's x[n−1] − x[n−2] (a `constexpr` design's Law whose b₂ is 0)
    biquad_increment, ///< Biquad's y[n−1] − y[n−2], which set_gains re-weighs its held value by (a `constexpr` design's Law, which has no set_gains)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::BiquadSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {
namespace design {

/**
 * @brief Holds the coefficients of a second-order section, which Biquad runs.
 *
 * The section is
 * @f[
 *   y[n] = b_0\,x[n] + b_1\,x[n-1] + b_2\,x[n-2] - a_1\,y[n-1] - a_2\,y[n-2],\qquad
 *   H(z) = \frac{b_0 + b_1 z^{-1} + b_2 z^{-2}}{1 + a_1 z^{-1} + a_2 z^{-2}}.
 * @f]
 * a1 and a2 are the coefficients of the denominator, as in MATLAB®, and the recursion subtracts them.
 * Some filter libraries store the negated values: negate a1 and a2 for them.
 *
 * Beside the taps it carries three sums, which Biquad runs on: the numerator and the denominator at z = 1,
 * b_dc = b0 + b1 + b2 and a_dc = 1 + a1 + a2, and 1 − a2, the poles' distance in radius from the unit circle
 * (1 − r² for a pair). Far below the sample rate the taps are near 1 and 2, and hold these small sums only to
 * ε. The designs form them without the taps' rounding, and `as<U>()` rounds each once, so the section keeps its
 * gain at DC and its poles in float.
 *
 * Taps of your own need no sums: leave all three out, and the section forms them from the taps. It does the
 * same where a sum disagrees with its taps by more than rounding, as after you change a tap of a design.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr design::BiquadResult<double> kMine{.b0 = 0.1, .b1 = 0.2, .b2 = 0.1, .a1 = -1.0, .a2 = 0.4, .Ts = kTs};
 * static constinit Law<kMine, float> mine; // each tick: y = mine.step(x);
 * @endcode
 */
template<typename T = float>
struct [[nodiscard]] BiquadResult {
    T b0{0}; ///< Coefficient of x[n]
    T b1{0}; ///< Coefficient of x[n−1]
    T b2{0}; ///< Coefficient of x[n−2]
    T a1{0}; ///< Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹ + a2·z⁻²: the recursion subtracts a1·y[n−1]
    T a2{0}; ///< Coefficient of z⁻² in the denominator: the recursion subtracts a2·y[n−2]

    T b_dc{detail::dc_numerator(b0, b1, b2)}; ///< b0 + b1 + b2, the numerator at z = 1: filled by the design, without the taps' rounding. Leave it out with taps of your own
    T a_dc{detail::dc_denominator(a1, a2)};   ///< 1 + a1 + a2, the denominator at z = 1: filled by the design, without the taps' rounding. Leave it out with taps of your own
    T one_minus_a2{T{1} - a2};                ///< 1 − a2: filled by the design, without a2's rounding. Leave it out with taps of your own

    T Ts{}; ///< [s] The sample time the coefficients are for, > 0

    bool         success{true};            ///< status == DesignStatus::ok: true by default, so taps you fill in run as given
    DesignStatus status{DesignStatus::ok}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Converts the coefficients to the scalar U.
     *
     * Refused (invalid_parameter) where U loses the poles next to the unit circle, as of a filter far below
     * the sample rate or of a very high Q: 1 + a1 + a2, 1 − a1 + a2, or 1 − a2 is off by half or more.
     * The sums at z = 1, b_dc and a_dc, and 1 − a2 are rounded once, so the section keeps its gain at DC in U
     * where the rounded taps alone lose it.
     *
     * @tparam U The scalar to convert to
     * @return The same design in U
     */
    template<typename U>
    constexpr BiquadResult<U> as() const {
        return (success && !detail::keeps_poles<U>(a1, a2)) ? detail::refused<BiquadResult<U>>(DesignStatus::invalid_parameter) : detail::convert<T, U>(*this);
    }

    /**
     * @brief Returns the section as a discrete state-space model, in controllable canonical form.
     *
     * The model is H(z) = (b0 + b1·z⁻¹ + b2·z⁻²)/(1 + a1·z⁻¹ + a2·z⁻²) at the design's Ts, for an analysis or
     * a simulation in discrete time. `design::to_coeffs` is the inverse.
     */
    [[nodiscard]] constexpr StateSpace<2, 1, 1, T> to_state_space() const {
        return StateSpace{
            .A = Matrix<2, 2, T>{{-a1, -a2}, {T{1}, T{0}}},
            .B = Matrix<2, 1, T>{{T{1}}, {T{0}}},
            .C = Matrix<1, 2, T>{{b1 - (a1 * b0), b2 - (a2 * b0)}},
            .D = Matrix<1, 1, T>{{b0}},
            .Ts = Ts,
        };
    }
};
/**
 * @brief Holds an IIR filter as a cascade of second-order sections, which BiquadCascade runs.
 *
 * @f[
 *   H(z) = \prod_{k=1}^{NS} \frac{b_{0k} + b_{1k} z^{-1} + b_{2k} z^{-2}}{1 + a_{1k} z^{-1} + a_{2k} z^{-2}}
 * @f]
 * with the sections in cascade order and the overall gain in sections[0]. A first-order section
 * has b₂ = a₂ = 0; a section past the filter's order is the identity {1, 0, 0, 0, 0}.
 *
 * @tparam NS Number of sections
 * @tparam T  Scalar type
 */
template<size_t NS, typename T = double>
struct [[nodiscard]] SecondOrderSectionsResult {
    damp::array<BiquadResult<T>, NS> sections{}; ///< In cascade order, the gain in sections[0], each at Ts
    T                                Ts{};       ///< [s] The sample time, > 0

    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same sections in scalar U; refused where U loses the poles of one (BiquadResult::as). */
    template<typename U>
    constexpr SecondOrderSectionsResult<NS, U> as() const {
        const SecondOrderSectionsResult<NS, U> out = detail::convert<T, U>(*this);
        for (const auto& section : out.sections) {
            if (success && !section.success) {
                return detail::refused<SecondOrderSectionsResult<NS, U>>(section.status);
            }
        }
        return out;
    }

    /** @brief Returns the filter as a discrete state-space block: the sections in series, two states each. */
    [[nodiscard]] constexpr StateSpace<2 * NS, 1, 1, T> to_state_space() const {
        auto out = chain<NS - 1>();
        out.Ts = Ts;
        return out;
    }

private:
    /** @brief Sections 0 … I in series, at a period of 1: series joins no model at one that is not finite and positive, which a failed design's is. */
    template<size_t I>
    [[nodiscard]] constexpr StateSpace<2 * (I + 1), 1, 1, T> chain() const {
        auto section = sections[I].to_state_space();
        section.Ts = T{1};
        if constexpr (I == 0) {
            return section;
        } else {
            return *::damp::series(chain<I - 1>(), section);
        }
    }
};
} // namespace design

namespace detail {

/**
 * @brief A biquad's coefficients as its tick runs them, and its period: the members a Biquad holds, or the constants of a `constexpr` design's Law<kRes, T>. The default outputs 0, as a refused design does.
 *
 * The numerator and the denominator at z = 1 in place of b1 and a1, and 1 − a2 in place of a2: each small where
 * the poles are next to the unit circle, and held with its own relative precision (Biquad).
 */
template<typename T, Checked C = Checked::at_run_time>
struct BiquadSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    T b0{T{0}};           ///< On x[n] − x[n−1]
    T b2{T{0}};           ///< On −(x[n−1] − x[n−2])
    T b_dc{T{0}};         ///< b0 + b1 + b2, the numerator at z = 1, on x[n−1]
    T a_dc{T{1}};         ///< 1 + a1 + a2, the denominator at z = 1, on −y[n−1]
    T one_minus_a2{T{1}}; ///< 1 − a2, on −(y[n] − y[n−1]) in the value the section holds
    T Ts{T{0}};           ///< [s] The sample time
};

/**
 * @brief 1 − a2 as a section runs it: the result's own where it agrees with a2 to 16 ε of the taps, else 1 − a2
 *        (a2 changed after the design, or set one by one), as kept_sums decides the sums
 */
template<typename U>
[[nodiscard]] constexpr U kept_one_minus_a2(const design::BiquadResult<U>& d) {
    const U from_a2 = U{1} - assoc_barrier(d.a2);
    const U tol = U{16} * damp::numeric_limits<U>::epsilon();
    return (damp::abs(d.one_minus_a2 - from_a2) <= tol * (U{1} + damp::abs(d.a2))) ? d.one_minus_a2 : from_a2;
}

/**
 * @brief The coefficients of the design @p result in the scalar @p T: nullopt for a failed one, one whose poles T loses (BiquadResult::as), an entry that is not finite, or a Ts that is not finite and positive.
 *
 * The sums are the design's, b_dc and a_dc, and so is 1 − a2, each rounded to T once: a section designed in
 * double keeps its gain at DC in float, which its taps rounded to float do not, and one designed in float keeps
 * the gain its design formed, which its taps hold only to ε (#528). Refused, too, where T loses the margin
 * 1 − a1 + a2 = 2·(2 − (1 − a2)) − a_dc that the set holds (within_half).
 */
template<typename T, Checked C = Checked::at_run_time, typename U>
[[nodiscard]] constexpr damp::optional<BiquadSet<T, C>> biquad_set(const design::BiquadResult<U>& result) {
    const auto            margins = section_margins(result.a1, result.a2);
    const auto            sums = kept_sums(result);
    const BiquadSet<T, C> set{
        .b0 = static_cast<T>(result.b0),
        .b2 = static_cast<T>(result.b2),
        .b_dc = static_cast<T>(sums.b),
        .a_dc = static_cast<T>(sums.a),
        .one_minus_a2 = static_cast<T>(kept_one_minus_a2(result)),
        .Ts = static_cast<T>(result.Ts)
    };
    const U nyquist = assoc_barrier(U{2} * assoc_barrier(U{2} - static_cast<U>(assoc_barrier(set.one_minus_a2)))) - static_cast<U>(assoc_barrier(set.a_dc));
    // the taps the kept sums stand for: a2 = ±Inf would keep the result's finite 1 − a2
    const bool taps = damp::isfinite(result.b1) && damp::isfinite(result.a1) && damp::isfinite(result.a2);
    const bool finite = taps && damp::isfinite(set.b0) && damp::isfinite(set.b2) && damp::isfinite(set.b_dc)
                     && damp::isfinite(set.a_dc) && damp::isfinite(set.one_minus_a2);
    const bool runs = damp::as<T>(result).success && damp::finite_positive(set.Ts) && finite && margin_kept(margins.nyquist, nyquist);
    return runs ? damp::optional{set} : damp::nullopt;
}

/** @brief The coefficients of every section of the cascade @p r in the scalar @p T: nullopt where one is refused (biquad_set), or is at another period than the cascade's. */
template<typename T, Checked C = Checked::at_run_time, size_t NS, typename U>
[[nodiscard]] constexpr damp::optional<damp::array<BiquadSet<T, C>, NS>> biquad_sets(const design::SecondOrderSectionsResult<NS, U>& r) {
    damp::array<BiquadSet<T, C>, NS> out{};
    for (size_t i = 0; i < NS; ++i) {
        const auto set = biquad_set<T, C>(r.sections[i]);
        if (!r.success || !set || set->Ts != static_cast<T>(r.Ts)) {
            return damp::nullopt;
        }
        out[i] = *set;
    }
    return out;
}

/** @brief Section @p I of a cascade's constants @p Gains (a ConstantGainSet of its array of sets), as a Biquad's own store. */
template<typename Gains, size_t I>
struct ConstantSection {
    static constexpr bool constant = true;           ///< The coefficients are the type's
    static constexpr auto set = Gains::set[I];       ///< The section's
    using Set = damp::remove_cvref_t<decltype(set)>; ///< The set

    /** @brief The set. */
    [[nodiscard]] constexpr const Set* operator->() const { return &set; }
};

} // namespace detail

/**
 * @brief Runs a second-order IIR section, such as a notch or a band-pass.
 *
 * Call `step(x)` once per sample period. Any design that returns a `BiquadResult` runs on it: a notch, a
 * band-pass, an all-pass, a second-order low-pass or high-pass, a peaking section, a shelf, or a second-order
 * model converted with `design::to_coeffs`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTs);
 *
 * static constinit Law<kNotch, float> notch; // the coefficients are constants of the type
 * float clean = notch.step(sample);          // once per sample, on each reading
 *
 * // A notch that follows a resonance: f_resonance [Hz] as an estimate of it moves
 * static constinit Biquad<float> tracking{kNotch}; // the coefficients are members, which set_gains changes
 * if (!tracking.set_gains(design::notch({.center = f_resonance, .Q = 5.0f}, static_cast<float>(kTs)))) {
 *     // refused, a center at or past Nyquist: the notch stays where it was
 * }
 *
 * // Taps of your own, [b, a] = butter(2, 0.1) in MATLAB® or SciPy, with a[0] = 1: the sums are left out
 * static constinit Biquad<float> mine{
 *     {.b0 = 0.0200834f, .b1 = 0.0401667f, .b2 = 0.0200834f, .a1 = -1.5610181f, .a2 = 0.6413515f, .Ts = 1e-3f}};
 * @endcode
 *
 * A design fills the sums at z = 1 and 1 − a2 of its `BiquadResult`, and the section runs on them: it keeps
 * its gain at DC and its poles in float, designed in float or in double, down to about fc·Ts = 5e-5, where a
 * second-order design in float is refused. Taps of your own, such as those of MATLAB® or SciPy, run as they
 * are: leave the three sums out, as the last lines of the example do.
 *
 * `set_gains` and the constructor from another `Biquad` need the coefficients as members: the runtime itself or
 * `Law<kRes, T>::Tunable`. `Law<kRes, T>` holds them as constants of its type and has neither.
 *
 * The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not
 * compile where the filter is constant-evaluated, as above. At run time, and without a design, the filter
 * outputs 0 and valid() is false.
 *
 * @note The tick does not test its input. A sample that is not finite stays in the delay line, and in
 *       every output, until reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @par Algorithm
 * The section is the direct form written around z = 1, on the last input and output and their increments,
 * with the numerator and the denominator at z = 1, @f$\beta = b_0 + b_1 + b_2@f$ and
 * @f$\kappa = 1 + a_1 + a_2@f$, in place of b1 and a1:
 * @f[
 *   d[n] = \beta\,x[n-1] + b_0\,\Delta x[n] - b_2\,\Delta x[n-1] + a_2\,\Delta y[n-1] - \kappa\,y[n-1] + e[n-1],
 *   \qquad y[n] = y[n-1] + d[n],
 * @f]
 * with @f$\Delta x[n] = x[n] - x[n-1]@f$, @f$\Delta y[n] = y[n] - y[n-1]@f$, and e (below) 0 in exact
 * arithmetic. Substituting d gives Direct Form I term for term,
 * @f$y[n] = b_0\,x[n] + b_1\,x[n-1] + b_2\,x[n-2] - a_1\,y[n-1] - a_2\,y[n-2]@f$, so the transfer function and
 * the delay line, which set_gains keeps, are those of a Direct Form I section; only the rounding differs.
 * β and κ are the design's own, BiquadResult's b_dc and a_dc, formed without the taps' rounding and rounded
 * to T once, so a design in float or in double run in float keeps its gain at DC.
 *
 * What it guards against. Far below the sample rate the poles sit next to z = 1: at fc = fs/10⁴, κ is 4e-7,
 * and the Direct Form I terms a1·y and a2·y, near 2 and 1, round by as much as the input adds in a sample, so
 * a float Direct Form I section settles far off its gain at DC. Here every term of d is small where the output
 * settles, βx − κy and the increments, so d is 0 only at the gain at DC.
 *
 * The rounding of y = y[n−1] + d is fed back (Dattorro 1988): e[n] = d[n] − Δy[n] is what y lost of d, exactly
 * (Fast2Sum, where |d| ≤ |y[n−1]|), and the next increment takes it back. The section holds one value for both,
 * @f[
 *   s[n] = d[n] - (1 - a_2)\,\Delta y[n] = a_2\,\Delta y[n] + e[n],
 * @f]
 * and adds it to the next d, on 1 − a2, the design's own as β and κ are. In z, with E the rounding,
 * @f$Y\,A(z) = \ldots - (1 - z^{-1})\,E@f$: no rounding reaches the gain at DC. Without it, the rounding
 * would reach the output as @f$(1 - a_2 z^{-1})\,E@f$, (1 − a2)/κ ulps of y at DC. set_gains moves s by the
 * change in a2 times the last increment, which a section on members keeps.
 *
 * Cost. On `Law<kRes, T>`, a coefficient that is exactly 0 costs no multiplication: the numerator at z = 1 of a
 * high-pass or a band-pass, and b₂ of a first-order section, which then keeps x[n−1], y[n−1], and s. On members
 * the section also keeps y[n−1] − y[n−2], so that set_gains keeps the delay line.
 *
 * Limits. Next to Nyquist the poles approach z = −1, where
 * 1 − a1 + a2 = 2·(1 + a2) − κ cancels, held to an ulp of 4 where a1 holds it to an ulp of 2: a float design
 * within about 8e-5·fs of Nyquist is refused, where the taps alone lose it within about 3e-5·fs.
 *
 * @see "New Recursive Digital Filter Structures Having Very Low Sensitivity and Roundoff Noise"
 *      (Agarwal & Burrus, 1975), IEEE Trans. Circuits and Systems 22(12): second-order sections
 *      for poles near z = 1, whose coefficient sensitivity and roundoff noise do not grow with
 *      the sampling rate
 * @see "Improved Finite Word Length Characteristics in Digital Control Using Delta Operators"
 *      (Middleton & Goodwin, 1986), IEEE TAC 31(11): the delta operator, the increment in place
 *      of the shift, for better coefficient representation and less roundoff noise
 * @see "The implementation of recursive digital filters for high-fidelity audio" (Dattorro, 1988),
 *      J. Audio Eng. Soc. 36(11): error feedback, the rounding of the accumulator fed into the next sample
 * @see BiquadCascade, FirstOrderSection
 *
 * @tparam T Scalar type, float or double.
 * @tparam Gains Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the
 *               constants of its design.
 */
template<typename T = float, typename Gains = void>
class Biquad {
    using Store = detail::gain_store_t<Gains, detail::BiquadSet<T>>; ///< The coefficients' storage
    static constexpr bool kHeld = !Store::constant;                  ///< They are members: set_gains changes them

    static constexpr bool kB0 = detail::section_holds<Store, T>(&Store::Set::b0);    ///< b₀ is a term
    static constexpr bool kB2 = detail::section_holds<Store, T>(&Store::Set::b2);    ///< b₂ is, and x[n−1] − x[n−2] is kept
    static constexpr bool kBdc = detail::section_holds<Store, T>(&Store::Set::b_dc); ///< β is
    static constexpr bool kAdc = detail::section_holds<Store, T>(&Store::Set::a_dc); ///< κ is

    /** @brief The rounding of y is fed back: on a `constexpr` design's Law where a₂ is not 1, which a section on the circle is. */
    static constexpr bool kFed = detail::section_holds<Store, T>(&Store::Set::one_minus_a2);

    using HeldInput = detail::maybe<kB2, T, detail::BiquadSlot::biquad_input>;
    using HeldStep = detail::maybe<kHeld, T, detail::BiquadSlot::biquad_increment>;

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{}; ///< The coefficients: members, or no storage on a `constexpr` design's Law<kRes, T>

    T                               x1_{0}; ///< x[n−1]
    [[no_unique_address]] HeldInput dx1_{}; ///< x[n−1] − x[n−2]: none on a `constexpr` design's Law whose b₂ is 0
    T                               y1_{0}; ///< y[n−1]
    T                               s1_{0}; ///< a₂·Δy[n−1] + e[n−1]: the last increment on a₂, and what y[n−1] lost of it, which the next increment takes back
    [[no_unique_address]] HeldStep  dy1_{}; ///< y[n−1] − y[n−2], which set_gains moves s by: none on a `constexpr` design's Law

    /** @brief It runs a design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a filter with no design: it outputs 0 and is not valid() until set_gains installs one. */
    constexpr Biquad() = default;

    /**
     * @brief Constructs the filter from its design.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the filter
     * outputs 0 and is not valid().
     */
    constexpr Biquad(const design::BiquadResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
    {
        construct(result);
    }

    /** @brief Constructs the filter from a design in another scalar: its sums at z = 1 are formed in that scalar and rounded once. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr Biquad(const design::BiquadResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
    {
        construct(result);
    }

    /**
     * @brief Constructs the filter from one in another scalar, its coefficients and its delay line converted.
     *
     * From a `Law<kRes, T>`, which keeps no last output step, the first set_gains after it retunes from a delay
     * line whose last step is 0: its output departs by about the change in 1 − a2 times that step, once.
     */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit Biquad(const Biquad<U, G>& o)
        : x1_(static_cast<T>(o.x1_)), y1_(static_cast<T>(o.y1_)), s1_(static_cast<T>(o.s1_)) {
        if constexpr (Biquad<U, G>::kB2) {
            dx1_ = static_cast<T>(o.dx1_);
        }
        if constexpr (Biquad<U, G>::kHeld) {
            dy1_ = static_cast<T>(o.dy1_); // a Law keeps none, and from one a later set_gains moves s by no increment
        }
        k_.set = {
            .b0 = static_cast<T>(o.k_->b0),
            .b2 = static_cast<T>(o.k_->b2),
            .b_dc = static_cast<T>(o.k_->b_dc),
            .a_dc = static_cast<T>(o.k_->a_dc),
            .one_minus_a2 = static_cast<T>(o.k_->one_minus_a2),
            .Ts = static_cast<T>(o.k_->Ts)
        };
        valid_ = detail::biquad_set<T>(o.gains()).has_value(); // not one whose coefficients overflow this scalar, or whose poles it loses
        if (o.valid() && !valid_) {
            k_.set = {.Ts = k_.set.Ts}; // a refused design outputs 0
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /** @brief Filters one sample and returns the output. */
    constexpr T step(T x) {
        const T dx = x - x1_;
        T       d = rise(x1_, dx);
        if constexpr (kB2) {
            d -= k_->b2 * dx1_;
        }
        d += s1_; // a₂·Δy[n−1] + e[n−1]
        if constexpr (kAdc) {
            d -= k_->a_dc * y1_;
        }
        if constexpr (kB2) {
            dx1_ = dx;
        }
        x1_ = x;
        if constexpr (kFed) {
            const T y = detail::assoc_barrier(y1_ + d);
            const T dy = detail::assoc_barrier(y - y1_); // fenced: -ffast-math would make it d, and e 0
            s1_ = d - (k_->one_minus_a2 * dy);           // a₂·Δy[n] + e[n]
            if constexpr (kHeld) {
                dy1_ = dy;
            }
            y1_ = y;
        } else {
            y1_ = y1_ + d; // a₂ = 1, a pair on the circle: s = Δy + e = d, with no product
            s1_ = d;
        }
        return y1_;
    }

    /** @brief Clears the delay line and keeps the coefficients. */
    constexpr void reset() {
        x1_ = y1_ = s1_ = T{0};
        dx1_ = {};
        dy1_ = {};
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
        reset();
        x1_ = x;
        y1_ = x * detail::dc_gain(k_->b_dc, k_->a_dc);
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
     * b1 and a1 are formed from the sums at z = 1 the filter holds, each within an ulp of the one installed.
     * Its `success` is false while the filter is not valid().
     */
    constexpr design::BiquadResult<T> gains() const {
        const T                 b1 = detail::assoc_barrier(k_->b_dc - k_->b0) - k_->b2;
        const T                 a2 = detail::assoc_barrier(T{1} - k_->one_minus_a2);
        const T                 a1 = detail::assoc_barrier(k_->a_dc - T{1}) - a2;
        design::BiquadResult<T> out{
            .b0 = k_->b0,
            .b1 = b1,
            .b2 = k_->b2,
            .a1 = a1,
            .a2 = a2,
            .b_dc = k_->b_dc,
            .a_dc = k_->a_dc,
            .one_minus_a2 = k_->one_minus_a2,
            .Ts = k_->Ts
        };
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Installs the coefficients of another design, in any scalar, and keeps the delay line.
     *
     * Use it for a notch that follows a resonance.
     *
     * @param result The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, one whose poles this
     *         scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::BiquadResult<U>& result) {
        const auto set = detail::biquad_set<T, Store::Set::checked>(result);
        if (set) {
            s1_ += (k_.set.one_minus_a2 - set->one_minus_a2) * dy1_; // a₂·Δy[n−1] on the new a₂: the delay line kept
            k_.set = *set;
            valid_ = true;
        }
        return set.has_value();
    }

private:
    template<typename, typename>
    friend class Biquad;

    // ---- installing a design ------------------------------------------------------------

    /** @brief Installs the design @p c, in any scalar: one that set_gains would refuse does not compile when constant-evaluated, and at run time outputs 0. */
    template<typename U>
    constexpr void construct(const design::BiquadResult<U>& result) {
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result))); // a refused design leaves the default coefficients: the output is 0
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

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
Biquad(const design::BiquadResult<T>&) -> Biquad<T>;

/**
 * @brief Runs an IIR filter of any order as second-order sections in series.
 *
 * Call `step(x)` once per sample period: each section filters the output of the one before it. A cascade is
 * more accurate than one difference equation for a filter above second order, because the rounding of its
 * coefficients moves the poles less. Design it with `design::lowpass` or `design::highpass` (a Butterworth of
 * any order; a cascade runs the low-pass's result as LowPass does, and can retune its sections one at a time),
 * or with `design::second_order_sections` (any transfer function in z).
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kWashout = design::highpass<4>({.cutoff = 5.0}, kTs); // 2 sections
 *
 * static constinit Law<kWashout, float> hpf; // the coefficients are constants of the type
 * float ac = hpf.step(sample);               // once per sample, on each reading
 *
 * static constinit BiquadCascade<2, float> tunable{kWashout}; // the coefficients are members, which set_gains changes
 * static constinit BiquadCascade<2, float> smooth{design::lowpass<4>({.cutoff = 100.0}, kTs)}; // set_section retunes one
 * @endcode
 *
 * The sections run in the order of the design's: `design::second_order_sections` puts the overall gain in the
 * first section and runs the poles farthest from the unit circle first, and the Butterworth designs put their
 * first-order section, for an odd order, first. Sections of your own, such as a notch and a low-pass, run in
 * the order of the array given to the constructor, and each keeps its gain at DC in float as a Biquad does.
 *
 * `set_gains`, `set_section`, and `step(x, n_active)` need the coefficients as members: the runtime itself or
 * `Law<kRes, T>::Tunable`. `Law<kRes, T>` holds them as constants of its type and has none of the three.
 * `section<I>()` returns one section, on every spelling.
 *
 * The delay lines start at 0, as if the input had been 0 before the first sample. A design that failed does
 * not compile where the filter is constant-evaluated, as above. At run time, and without a design, the filter
 * outputs 0 and valid() is false.
 *
 * @note The tick does not test its input. A sample that is not finite stays in the delay line, and in
 *       every output, until reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @see Biquad, LowPass
 *
 * @tparam NSections Number of sections.
 * @tparam T         Scalar type, float or double.
 * @tparam Gains Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the
 *               constants of its design.
 */
template<size_t NSections, typename T = float, typename Gains = void>
class BiquadCascade {
    static constexpr bool kHeld = [] {
        if constexpr (damp::is_same_v<Gains, void>) {
            return true;
        } else {
            return !Gains::constant;
        }
    }(); ///< The coefficients are members: set_gains and set_section change them

    /** @brief The sections on constants: each a Biquad on its own section's. */
    template<typename G, size_t... I>
    static damp::tuple<Biquad<T, detail::ConstantSection<G, I>>...> on_constants(damp::index_sequence<I...>);

    /** @brief Where the sections' coefficients live. */
    enum class Coefficients : uint8_t {
        members,   ///< Members of each section: set_gains and set_section change them
        constants, ///< Constants of each section's type (a `constexpr` design's Law)
    };

    /** @brief The sections: an array on members, else one type per section. */
    template<Coefficients Where, typename G>
    struct Storage {
        using type = damp::array<Biquad<T>, NSections>; ///< On members
    };
    /** @brief On constants. */
    template<typename G>
    struct Storage<Coefficients::constants, G> {
        using type = decltype(on_constants<G>(damp::make_index_sequence<NSections>{})); ///< One type per section
    };

    using Sections = Storage<kHeld ? Coefficients::members : Coefficients::constants, Gains>::type; ///< The sections' storage

    // ---- members ------------------------------------------------------------------------

    Sections sections_{}; ///< Each section: its coefficients, members or constants of the type, and its delay line

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a cascade with no design: it outputs 0 and is not valid() until every section has a design. */
    constexpr BiquadCascade() = default;

    /**
     * @brief Constructs the cascade from its design.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the cascade
     * outputs 0 and is not valid().
     */
    constexpr BiquadCascade(const design::SecondOrderSectionsResult<NSections, T>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        construct(result);
    }

    /** @brief Constructs the cascade from a design in another scalar: each section's sums are formed in that scalar and rounded once (Biquad). */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr BiquadCascade(const design::SecondOrderSectionsResult<NSections, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
    {
        construct(result);
    }

    /** @brief Constructs the cascade from sections of your own, in cascade order, all designed at the same sample time. */
    constexpr explicit BiquadCascade(const damp::array<design::BiquadResult<T>, NSections>& sections)
        requires kHeld
        : BiquadCascade(design::SecondOrderSectionsResult<NSections, T>{.sections = sections, .Ts = sections[0].Ts, .success = true, .status = design::DesignStatus::ok}) {}

    // ---- the tick -----------------------------------------------------------------------

    /** @brief Filters one sample through every section and returns the output. */
    constexpr T step(T x) {
        if constexpr (kHeld) {
            for (size_t i = 0; i < NSections; ++i) {
                x = sections_[i].step(x);
            }
        } else {
            x = run(sections_, x, damp::make_index_sequence<NSections>{});
        }
        return x;
    }

    /**
     * @brief Filters one sample through the first n_active sections only, and returns the output.
     *
     * The sections it skips keep their delay lines. An n_active past the last section runs them all.
     */
    constexpr T step(T x, size_t n_active)
        requires kHeld
    {
        const size_t n = (n_active < NSections) ? n_active : NSections;
        for (size_t i = 0; i < n; ++i) {
            x = sections_[i].step(x);
        }
        return x;
    }

    /**
     * @brief Returns the last output, y[n−1] of the last section: what the last step(x) returned.
     *
     * A step(x, n_active) that skips the last section leaves it where it was.
     */
    [[nodiscard]] constexpr T last_output() const { return section<NSections - 1>().last_output(); }

    /** @brief Clears every section's delay line and keeps the coefficients. */
    constexpr void reset() {
        if constexpr (kHeld) {
            for (size_t i = 0; i < NSections; ++i) {
                sections_[i].reset();
            }
        } else {
            sections_ = Sections{};
        }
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
        [&]<size_t... I>(damp::index_sequence<I...> /*sections*/) {
            ((static_cast<void>(section<I>().reset(x)), x = section<I>().last_output()), ...); // each rests on the output of the one before it
        }(damp::make_index_sequence<NSections>{});
        return true;
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns true when every section runs a design, false when default-constructed or built from a design it refused. */
    [[nodiscard]] constexpr bool valid() const {
        if constexpr (kHeld) {
            for (const auto& s : sections_) {
                if (!s.valid()) {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * @brief Returns the sections in force and their sample time, as set_gains takes them.
     *
     * Its `success` is false while the cascade is not valid().
     */
    constexpr design::SecondOrderSectionsResult<NSections, T> gains() const {
        design::SecondOrderSectionsResult<NSections, T> out{.sections = section_gains(damp::make_index_sequence<NSections>{}), .Ts = sample_time()};
        return detail::set_status(out, valid() ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return section<0>().sample_time(); }

    /**
     * @brief Installs the sections of another design with as many sections, in any scalar, and keeps each delay line.
     *
     * @param result The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, a section whose
     *         poles this scalar loses, a coefficient that is not finite, or sections that are not all at the
     *         design's Ts.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::SecondOrderSectionsResult<NSections, U>& result) {
        if (!detail::biquad_sets<T>(result)) {
            return false;
        }
        bool taken = true;
        for (size_t i = 0; i < NSections; ++i) {
            taken = sections_[i].set_gains(result.sections[i]) && taken;
        }
        return taken;
    }

    /**
     * @brief Installs the coefficients of one section and keeps its delay line.
     *
     * @param i The section, from 0.
     * @param result The design to install.
     * @return True when it is installed. False, with nothing changed, for an i past the last section, a Ts
     *         other than that of the other sections, or a design that Biquad::set_gains refuses.
     */
    [[nodiscard]] constexpr bool set_section(size_t i, const design::BiquadResult<T>& result)
        requires kHeld
    {
        for (size_t j = 0; j < NSections; ++j) {
            if (j != i && sections_[j].valid() && sections_[j].sample_time() != result.Ts) {
                return false;
            }
        }
        return i < NSections && sections_[i].set_gains(result);
    }

    // ---- sections -----------------------------------------------------------------------

    /**
     * @brief Returns section I, to reset it alone, for example.
     *
     * An I past the last section does not compile: `cascade.section<1>().reset()`.
     *
     * @tparam I The section, from 0.
     */
    template<size_t I>
        requires(I < NSections)
    [[nodiscard]] constexpr auto& section() {
        if constexpr (kHeld) {
            return sections_[I];
        } else {
            return damp::get<I>(sections_);
        }
    }

    /**
     * @brief Returns section I, to read its coefficients or its last output.
     *
     * An I past the last section does not compile.
     *
     * @tparam I The section, from 0.
     */
    template<size_t I>
        requires(I < NSections)
    [[nodiscard]] constexpr const auto& section() const {
        if constexpr (kHeld) {
            return sections_[I];
        } else {
            return damp::get<I>(sections_);
        }
    }

private:
    // ---- installing a design ------------------------------------------------------------

    /** @brief Installs the design @p result, in any scalar: one that set_gains would refuse does not compile when constant-evaluated, and at run time outputs 0. */
    template<typename U>
    constexpr void construct(const design::SecondOrderSectionsResult<NSections, U>& result) {
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result))); // a refused design leaves sections with no design: the output is 0
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /** @brief @p x through each section on constants, in order. */
    template<size_t... I>
    [[nodiscard]] static constexpr T run(Sections& sections, T x, damp::index_sequence<I...> /*sections*/) {
        ((x = damp::get<I>(sections).step(x)), ...);
        return x;
    }

    /** @brief Each section's coefficients, in order. */
    template<size_t... I>
    [[nodiscard]] constexpr damp::array<design::BiquadResult<T>, NSections> section_gains(damp::index_sequence<I...> /*sections*/) const {
        return {section<I>().gains()...};
    }

    // ---- the library's internals --------------------------------------------------------

    friend struct detail::Access; // a composite moves the point its input is taken about

    /** @brief Take the input, from the next tick on, as though it had always been @p dx higher: each section moves by what the one before it moved, with no transient. */
    constexpr void shift_inputs(T dx) {
        [&]<size_t... I>(damp::index_sequence<I...> /*sections*/) {
            ((dx = detail::Access::shift_inputs(section<I>(), dx)), ...);
        }(damp::make_index_sequence<NSections>{});
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NSections, typename T>
BiquadCascade(const design::SecondOrderSectionsResult<NSections, T>&) -> BiquadCascade<NSections, T>;

namespace detail {

/** @brief A second-order filter design deploys as Biquad: on the Law a coefficient at an exact 0 is no term. */
template<typename U>
struct law_family<design::BiquadResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = Biquad<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return biquad_set<T, Checked::where_declared>(Res);
    }
};

/** @brief A design in second-order sections deploys as BiquadCascade, each section a Biquad's: on the Law each on its own constants. */
template<size_t NS, typename U>
struct law_family<design::SecondOrderSectionsResult<NS, U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = BiquadCascade<NS, T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return biquad_sets<T, Checked::where_declared>(Res);
    }
};

} // namespace detail

} // namespace damp
