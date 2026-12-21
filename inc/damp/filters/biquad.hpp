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
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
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
 */
template<typename T = float>
struct [[nodiscard]] BiquadResult {
    T b0{0}, /**< Coefficient of x[n] */ b1{0}, /**< Coefficient of x[n−1] */ b2{0}, /**< Coefficient of x[n−2] */ a1{0}, /**< Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹ + a2·z⁻²: the tick subtracts a1·y[n−1] */ a2{0}; ///< Coefficient of z⁻² in the denominator: the tick subtracts a2·y[n−2]

    T Ts{}; ///< [s] The sample time the coefficients are for, > 0

    bool         success{true};            ///< status == DesignStatus::ok (a hand-built set is a valid design)
    DesignStatus status{DesignStatus::ok}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Converts the coefficients to the scalar U.
     *
     * Refused (invalid_parameter) where U loses the poles next to the unit circle, as of a filter far below
     * the sample rate or of a very high Q: 1 + a1 + a2, 1 − a1 + a2, or 1 − a2 is off by half or more.
     *
     * @tparam U The scalar to convert to
     * @return The same design in U
     */
    template<typename U>
    [[nodiscard]] constexpr BiquadResult<U> as() const {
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
    damp::array<BiquadResult<T>, NS> sections{};                          ///< In cascade order, the gain in sections[0], each at Ts
    T                                Ts{};                                ///< [s] The sample time, > 0
    bool                             success{false};                      ///< status == DesignStatus::ok
    DesignStatus                     status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same sections in scalar U; refused where U loses the poles of one (BiquadResult::as). */
    template<typename U>
    [[nodiscard]] constexpr SecondOrderSectionsResult<NS, U> as() const {
        const SecondOrderSectionsResult<NS, U> out = detail::convert<T, U>(*this);
        for (const auto& section : out.sections) {
            if (success && !section.success) {
                return detail::refused<SecondOrderSectionsResult<NS, U>>(section.status);
            }
        }
        return out;
    }

    /** @brief The filter as a discrete state-space block: the sections in series, two states each. */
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

/** @brief A biquad's coefficients and its period: the members a Biquad holds, or the constants of a `constexpr` design's Law<kRes, T>. The default passes its input. */
template<typename T, bool Checked = false>
struct BiquadSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    T b0{T{1}}; ///< On x[n]
    T b1{T{0}}; ///< On x[n−1]
    T b2{T{0}}; ///< On x[n−2]
    T a1{T{0}}; ///< On −y[n−1]
    T a2{T{0}}; ///< On −y[n−2]
    T Ts{T{0}}; ///< [s] The sample time
};

/** @brief The coefficients of the design @p design in the scalar @p T: nullopt for a failed one, one whose poles T loses (BiquadResult::as), an entry that is not finite, or a Ts that is not finite and positive. */
template<typename T, bool Checked = false, typename U>
[[nodiscard]] constexpr damp::optional<BiquadSet<T, Checked>> biquad_set(const design::BiquadResult<U>& design) {
    const auto                  c = design.template as<T>();
    const BiquadSet<T, Checked> set{.b0 = c.b0, .b1 = c.b1, .b2 = c.b2, .a1 = c.a1, .a2 = c.a2, .Ts = c.Ts};
    const bool                  runs = c.success && damp::finite_positive(set.Ts) && damp::isfinite(set.b0) && damp::isfinite(set.b1) && damp::isfinite(set.b2) && damp::isfinite(set.a1) && damp::isfinite(set.a2);
    return runs ? damp::optional{set} : damp::nullopt;
}

/** @brief The coefficients of every section of the cascade @p r in the scalar @p T: nullopt where one is refused (biquad_set), or is at another period than the cascade's. */
template<typename T, bool Checked = false, size_t NS, typename U>
[[nodiscard]] constexpr damp::optional<damp::array<BiquadSet<T, Checked>, NS>> biquad_sets(const design::SecondOrderSectionsResult<NS, U>& r) {
    damp::array<BiquadSet<T, Checked>, NS> out{};
    for (size_t i = 0; i < NS; ++i) {
        const auto set = biquad_set<T, Checked>(r.sections[i]);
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

/** @brief Whether the coefficient @p c of a biquad on @p Store is a term: on a `constexpr` design's Law only where it is not exactly 0 (a first-order section's b₂ and a₂). */
template<typename Store, typename T>
[[nodiscard]] consteval bool biquad_holds(T Store::Set::* c) {
    if constexpr (Store::constant) {
        return Store::set.*c != T{0};
    } else {
        static_cast<void>(c);
        return true;
    }
}

} // namespace detail

/**
 * @brief Runs a second-order IIR section, such as a notch or a band-pass.
 *
 * Call `step(x)` once per sample period. Any design that returns a `BiquadResult` runs on it: a notch, a
 * band-pass, an all-pass, a second-order low-pass or high-pass, a peaking section, or a shelf.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTs);
 *
 * static constinit Law<kNotch, float> notch; // the coefficients are constants of the type
 * float clean = notch.step(sample);          // once per sample
 *
 * static constinit Biquad<float> tracking{kNotch}; // the coefficients are members, which set_gains changes
 * if (!tracking.set_gains(design::notch({.center = f_resonance, .Q = 5.0f}, static_cast<float>(kTs)))) { } // refused: nothing changed
 * @endcode
 *
 * The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time
 * the filter outputs 0 and valid() is false.
 *
 * On `Law<kRes, T>`, a coefficient of the design that is exactly 0 costs no multiplication.
 *
 * @note The tick does not test its input. A sample that is not finite stays in the delay line, and in
 *       every output, until reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @par Algorithm
 * The section runs in Direct Form I:
 * @f[
 *   y[n] = b_0\,x[n] + b_1\,x[n-1] + b_2\,x[n-2] - a_1\,y[n-1] - a_2\,y[n-2].
 * @f]
 *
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

    static constexpr bool kB1 = detail::biquad_holds<Store, T>(&Store::Set::b1); ///< b₁ is a term
    static constexpr bool kB2 = detail::biquad_holds<Store, T>(&Store::Set::b2); ///< b₂ is, and x[n−2] is kept
    static constexpr bool kA1 = detail::biquad_holds<Store, T>(&Store::Set::a1); ///< a₁ is a term
    static constexpr bool kA2 = detail::biquad_holds<Store, T>(&Store::Set::a2); ///< a₂ is, and y[n−2] is kept

public:
    /** @brief Constructs a filter with no design: it returns its input and is not valid() until set_gains installs one. */
    constexpr Biquad() = default;

    /** @brief Constructs the filter from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr Biquad(const design::BiquadResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Biquad(result.template as<T>()) {}

    /**
     * @brief Constructs the filter from its design.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the filter
     * outputs 0 and is not valid().
     */
    constexpr Biquad(const design::BiquadResult<T>& c) // NOLINT(google-explicit-constructor): assign-from-design
    {
        if constexpr (kHeld) {
            if (!detail::design_runs(c.success, c.status, set_gains(c))) {
                k_.set.b0 = T{0}; // a refused design outputs 0, not its input
            }
        } else {
            static_cast<void>(detail::design_runs(c.success, c.status));
        }
    }

    /** @brief Constructs the filter from one in another scalar, its coefficients and its delay line converted. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit Biquad(const Biquad<U, G>& o)
        : x1_(static_cast<T>(o.x1_)), y1_(static_cast<T>(o.y1_)) {
        if constexpr (Biquad<U, G>::kB2) {
            x2_ = static_cast<T>(o.x2_);
        }
        if constexpr (Biquad<U, G>::kA2) {
            y2_ = static_cast<T>(o.y2_);
        }
        k_.set = {.b0 = static_cast<T>(o.k_->b0), .b1 = static_cast<T>(o.k_->b1), .b2 = static_cast<T>(o.k_->b2), .a1 = static_cast<T>(o.k_->a1), .a2 = static_cast<T>(o.k_->a2), .Ts = static_cast<T>(o.k_->Ts)};
        valid_ = detail::biquad_set<T>(o.gains()).has_value(); // not one whose coefficients overflow this scalar, or whose poles it loses
        if (o.valid() && !valid_) {
            k_.set = {.b0 = T{0}, .Ts = k_.set.Ts}; // a refused design outputs 0
        }
    }

    /** @brief Returns true when the filter runs a design, false when default-constructed or built from a design it refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns the coefficients in force and their sample time, as set_gains takes them.
     *
     * Its `success` is false while the filter is not valid().
     */
    [[nodiscard]] constexpr design::BiquadResult<T> gains() const {
        design::BiquadResult<T> out{.b0 = k_->b0, .b1 = k_->b1, .b2 = k_->b2, .a1 = k_->a1, .a2 = k_->a2, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /** @brief Filters one sample and returns the output. */
    constexpr T step(T x) {
        T y = k_->b0 * x;
        if constexpr (kB1) {
            y += k_->b1 * x1_;
        }
        if constexpr (kB2) {
            y += k_->b2 * x2_;
        }
        if constexpr (kA1) {
            y -= k_->a1 * y1_;
        }
        if constexpr (kA2) {
            y -= k_->a2 * y2_;
        }
        if constexpr (kB2) {
            x2_ = x1_;
        }
        x1_ = x;
        if constexpr (kA2) {
            y2_ = y1_;
        }
        y1_ = y;
        return y;
    }

    /** @brief Clears the delay line and keeps the coefficients. */
    constexpr void reset() {
        x1_ = y1_ = T{0};
        x2_ = {};
        y2_ = {};
    }

    /**
     * @brief Installs the coefficients of another design, in any scalar, and keeps the delay line.
     *
     * Use it for a notch that follows a resonance.
     *
     * @param c The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, one whose poles this
     *         scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::BiquadResult<U>& c) {
        const auto set = detail::biquad_set<T, Store::Set::checked>(c);
        if (set) {
            k_.set = *set;
            valid_ = true;
        }
        return set.has_value();
    }

    /** @brief Returns the last output, y[n−1] of the delay line. */
    [[nodiscard]] constexpr T last_output() const { return y1_; }
    /** @brief Overwrites the last output, y[n−1] of the delay line, for example to unwind a resonant section against a clamp. */
    constexpr void set_last_output(T y1) { y1_ = y1; }

private:
    template<typename, typename>
    friend class Biquad;

    [[no_unique_address]] Store k_{}; ///< The coefficients: members, or no storage on a `constexpr` design's Law<kRes, T>

    using HeldInput = detail::maybe<kB2, T, detail::OffSlot::biquad_input>;
    using HeldOutput = detail::maybe<kA2, T, detail::OffSlot::biquad_output>;

    T                                x1_{0}; ///< x[n−1]
    [[no_unique_address]] HeldInput  x2_{};  ///< x[n−2]: none on a `constexpr` design's Law whose b₂ is 0
    T                                y1_{0}; ///< y[n−1]
    [[no_unique_address]] HeldOutput y2_{};  ///< y[n−2]: none on a `constexpr` design's Law whose a₂ is 0

    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false}; ///< It runs a design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
Biquad(const design::BiquadResult<T>&) -> Biquad<T>;

/**
 * @brief Runs an IIR filter of any order as second-order sections in series.
 *
 * Call `step(x)` once per sample period: each section filters the output of the one before it. A cascade is
 * more accurate than one difference equation for a filter above second order, because the rounding of its
 * coefficients moves the poles less. Design it with `design::lowpass_sections` or
 * `design::highpass_sections` (a Butterworth of any order), or with `design::second_order_sections` (any
 * transfer function in z).
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kSmooth = design::lowpass_sections<4>({.cutoff = 100.0}, kTs); // 2 sections
 *
 * static constinit Law<kSmooth, float> lpf; // the coefficients are constants of the type
 * float smooth = lpf.step(sample);          // once per sample
 *
 * static constinit BiquadCascade<2, float> tunable{kSmooth}; // the coefficients are members, which set_gains changes
 * @endcode
 *
 * The delay lines start at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time
 * the filter outputs 0 and valid() is false.
 *
 * `set_gains`, `set_section`, `section(i)`, and `step(x, n_active)` need the coefficients as members, so
 * `Law<kRes, T>` does not have them.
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

    /** @brief The sections: an array on members, else one type per section. */
    template<bool Held, typename G>
    struct Storage {
        using type = damp::array<Biquad<T>, NSections>; ///< On members
    };
    /** @brief On constants. */
    template<typename G>
    struct Storage<false, G> {
        using type = decltype(on_constants<G>(damp::make_index_sequence<NSections>{})); ///< One type per section
    };

public:
    /** @brief Constructs a cascade with no design: it returns its input and is not valid() until every section has a design. */
    constexpr BiquadCascade() = default;

    /** @brief Constructs the cascade from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr BiquadCascade(const design::SecondOrderSectionsResult<NSections, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : BiquadCascade(result.template as<T>()) {}

    /**
     * @brief Constructs the cascade from its design.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the cascade
     * outputs 0 and is not valid().
     */
    constexpr BiquadCascade(const design::SecondOrderSectionsResult<NSections, T>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if constexpr (kHeld) {
            if (!detail::design_runs(result.success, result.status, set_gains(result))) {
                sections_[0] = Biquad<T>(detail::refused<design::BiquadResult<T>>(design::DesignStatus::invalid_parameter)); // a refused design outputs 0, not its input
            }
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    /** @brief Constructs the cascade from sections of your own, in cascade order, all designed at the same sample time. */
    constexpr explicit BiquadCascade(const damp::array<design::BiquadResult<T>, NSections>& sections)
        requires kHeld
        : BiquadCascade(design::SecondOrderSectionsResult<NSections, T>{.sections = sections, .Ts = sections[0].Ts, .success = true, .status = design::DesignStatus::ok}) {}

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
    [[nodiscard]] constexpr design::SecondOrderSectionsResult<NSections, T> gains() const {
        design::SecondOrderSectionsResult<NSections, T> out{.sections = section_gains(damp::make_index_sequence<NSections>{}), .Ts = sample_time()};
        return detail::set_status(out, valid() ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return section_at<0>().sample_time(); }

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
     * @param c The design to install.
     * @return True when it is installed. False, with nothing changed, for an i past the last section, a Ts
     *         other than that of the other sections, or a design that Biquad::set_gains refuses.
     */
    [[nodiscard]] constexpr bool set_section(size_t i, const design::BiquadResult<T>& c)
        requires kHeld
    {
        for (size_t j = 0; j < NSections; ++j) {
            if (j != i && sections_[j].valid() && sections_[j].sample_time() != c.Ts) {
                return false;
            }
        }
        return i < NSections && sections_[i].set_gains(c);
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
        return biquad_set<T, true>(Res);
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
        return biquad_sets<T, true>(Res);
    }
};

} // namespace detail

} // namespace damp
