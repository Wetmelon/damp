// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file biquad.hpp
 * @brief Second-order section runtimes, Biquad and BiquadCascade, and the design results they run
 *
 * The designs are in filters/iir_design.hpp (the shapes, and a Butterworth low-pass or high-pass of
 * any order) and filters/second_order_sections.hpp (any transfer function in z).
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/filters/first_order_section.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

/**
 * @brief DSP coefficients for second-order IIR filter
 */
template<typename T = float>
struct [[nodiscard]] BiquadResult {
    T b0{0}, b1{0}, b2{0}, a1{0}, a2{0};
    T Ts{}; ///< [s] The sample time the coefficients are for, > 0

    bool         success{true};            ///< status == DesignStatus::ok (a hand-built set is a valid design)
    DesignStatus status{DesignStatus::ok}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Convert coefficients to different scalar type
     *
     * Refused (invalid_parameter) where U loses the poles next to z = 1, as a low-pass's far below the
     * sample rate: 1 + a1 + a2 is off by half or more.
     *
     * @tparam U Target scalar type
     * @return BiquadResult\<U\> with converted coefficients
     */
    template<typename U>
    [[nodiscard]] constexpr BiquadResult<U> as() const {
        return (success && !detail::keeps_slow_poles<U>(a1, a2)) ? detail::refused<BiquadResult<U>>(DesignStatus::invalid_parameter) : detail::convert<T, U>(*this);
    }

    /**
     * @brief Discrete state-space realization (controllable canonical form).
     *
     * Returns the z-domain biquad H(z) = (b0 + b1·z⁻¹ + b2·z⁻²)/(1 + a1·z⁻¹ +
     * a2·z⁻²) as a discrete StateSpace<2,1,1> (Ts > 0) so any biquad design
     * (notch/bandpass/peaking/shelf/…) drops into the discrete analysis /
     * simulation tooling. Inverse of `to_coeffs`.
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
 * @brief An IIR filter as a cascade of second-order sections: the result BiquadCascade runs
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

/** @brief The coefficients of the design @p c in the scalar @p T: nullopt for a failed one, an entry that is not finite, or a Ts that is not finite and positive. */
template<typename T, bool Checked = false, typename U>
[[nodiscard]] constexpr damp::optional<BiquadSet<T, Checked>> biquad_set(const design::BiquadResult<U>& c) {
    const BiquadSet<T, Checked> set{.b0 = static_cast<T>(c.b0), .b1 = static_cast<T>(c.b1), .b2 = static_cast<T>(c.b2), .a1 = static_cast<T>(c.a1), .a2 = static_cast<T>(c.a2), .Ts = static_cast<T>(c.Ts)};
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
 * @brief Second-order IIR (biquad) section runtime.
 *
 * Runs a BiquadResult section in Direct Form I:
 *   y[n] = b0·x[n] + b1·x[n-1] + b2·x[n-2] − a1·y[n-1] − a2·y[n-2]
 *
 * Pair with any design:: biquad designer (notch, bandpass, highpass_2nd,
 * peaking, lowshelf, highshelf, lowpass_2nd).
 *
 * @code
 * constexpr float kTs = 1.0f / 1000.0f;
 * Biquad<float> notch{design::notch({.center = 50.0f, .Q = 5.0f}, kTs)};
 * float clean = notch.step(sample);
 * @endcode
 *
 * @note A sample that is not finite is filtered as it is, with no test on the tick: its NaN stays in the delay line, and in every output, until reset(). The application checks its readings, with damp::isfinite.
 *
 * @tparam Gains Where the coefficients live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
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
    /** @brief Passes its input, and is not valid() until it is assigned a design or set_gains installs one. */
    constexpr Biquad() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr Biquad(const design::BiquadResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Biquad(result.template as<T>()) {}

    /** @brief From a section's design. One set_gains refuses does not compile when constant-evaluated; at run time it outputs 0 and is not valid(). */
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

    /** @brief Convert across scalar precision, preserving coefficients and delay line. */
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
        valid_ = detail::biquad_set<T>(o.gains()).has_value(); // not one whose coefficients overflow this scalar
    }

    /** @brief Whether it runs a design: false default-constructed, and on one it refused, whose output is 0. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief The coefficients in force and their period, as set_gains takes them: a failed design where the filter is not valid(). */
    [[nodiscard]] constexpr design::BiquadResult<T> gains() const {
        design::BiquadResult<T> out{.b0 = k_->b0, .b1 = k_->b1, .b2 = k_->b2, .a1 = k_->a1, .a2 = k_->a2, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief [s] The period its design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /** @brief Process one sample. */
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

    /** @brief Reset the internal delay line. */
    constexpr void reset() {
        x1_ = y1_ = T{0};
        x2_ = {};
        y2_ = {};
    }

    /**
     * @brief Install the coefficients of another design, in any scalar, the delay line kept (a notch
     *        that follows a resonance)
     * @return false, nothing changed, for a failed design, a coefficient that is not finite or a Ts
     *         that is not finite and positive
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

    /** @brief Most recent output y[n-1]; read/adjust to seed anti-windup unwinding. */
    [[nodiscard]] constexpr T last_output() const { return y1_; }
    constexpr void            set_last_output(T y1) { y1_ = y1; }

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
 * @brief Cascade of second-order sections (SOS) for higher-order IIR filters.
 *
 * Chains NSections biquads in series. Cascading is the numerically preferred
 * realization for higher-order IIR filters (vs. a single high-order section).
 * Build it from design::lowpass_sections / highpass_sections (Butterworth, any
 * order) or design::second_order_sections (any transfer function in z).
 *
 * @code
 * constexpr float kTs = 1.0f / 1000.0f;
 * static constinit BiquadCascade<2, float> lpf{design::lowpass_sections<4>({.cutoff = 100.0f}, kTs)};
 * float smooth = lpf.step(sample);
 * @endcode
 *
 * @note A sample that is not finite is filtered as it is, with no test on the tick: its NaN stays in the delay line, and in every output, until reset(). The application checks its readings, with damp::isfinite.
 *
 * @tparam NSections Number of biquad sections
 * @tparam T         Scalar type
 * @tparam Gains Where the coefficients live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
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
    /** @brief Passes its input, and is not valid() until every section has a design. */
    constexpr BiquadCascade() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr BiquadCascade(const design::SecondOrderSectionsResult<NSections, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : BiquadCascade(result.template as<T>()) {}

    /** @brief From a sections design. One set_gains refuses does not compile when constant-evaluated; at run time it outputs 0 and is not valid(). */
    constexpr BiquadCascade(const design::SecondOrderSectionsResult<NSections, T>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if constexpr (kHeld) {
            if (!detail::design_runs(result.success, result.status, set_gains(result))) {
                sections_[0] = Biquad<T>(detail::refused<design::BiquadResult<T>>(design::DesignStatus::invalid_parameter)); // a refused design outputs 0, not its input
            }
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    /** @brief From sections of the caller's, each designed at the same period, in cascade order. */
    constexpr explicit BiquadCascade(const damp::array<design::BiquadResult<T>, NSections>& sections)
        requires kHeld
        : BiquadCascade(design::SecondOrderSectionsResult<NSections, T>{.sections = sections, .Ts = sections[0].Ts, .success = true, .status = design::DesignStatus::ok}) {}

    /** @brief Whether every section runs a design: false default-constructed, and on a design it refused, whose output is 0. */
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

    /** @brief The sections in force and their period, as set_gains takes them: a failed design where the cascade is not valid(). */
    [[nodiscard]] constexpr design::SecondOrderSectionsResult<NSections, T> gains() const {
        design::SecondOrderSectionsResult<NSections, T> out{.sections = section_gains(damp::make_index_sequence<NSections>{}), .Ts = sample_time()};
        return detail::set_status(out, valid() ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief [s] The period its design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return section_at<0>().sample_time(); }

    /** @brief Process one sample through all sections in series. */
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

    /** @brief Process only the first @p n_active sections (bypass the rest as identity). */
    constexpr T step(T x, size_t n_active)
        requires kHeld
    {
        const size_t n = (n_active < NSections) ? n_active : NSections;
        for (size_t i = 0; i < n; ++i) {
            x = sections_[i].step(x);
        }
        return x;
    }

    /** @brief Install the sections of another design of the same count, in any scalar, each delay line kept: false, nothing changed, for a failed one, a coefficient that is not finite, or sections that are not all at its Ts. */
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

    /** @brief Install section @p i's coefficients, its delay line kept. Refused (false, nothing changed) past the last section, at another period than the other sections', and as Biquad::set_gains refuses. */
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

    /** @brief Access one section (e.g. reset a single biquad after retune). */
    [[nodiscard]] constexpr Biquad<T>& section(size_t i)
        requires kHeld
    {
        return sections_[i];
    }

    [[nodiscard]] constexpr const Biquad<T>& section(size_t i) const
        requires kHeld
    {
        return sections_[i];
    }

    /** @brief Clear every section's delay line, the coefficients kept. */
    constexpr void reset() {
        if constexpr (kHeld) {
            for (size_t i = 0; i < NSections; ++i) {
                sections_[i].reset();
            }
        } else {
            sections_ = Sections{};
        }
    }

private:
    using Sections = Storage<kHeld, Gains>::type; ///< The sections' storage

    /** @brief @p x through each section on constants, in order. */
    template<size_t... I>
    [[nodiscard]] static constexpr T run(Sections& sections, T x, damp::index_sequence<I...> /*sections*/) {
        ((x = damp::get<I>(sections).step(x)), ...);
        return x;
    }

    /** @brief Each section's coefficients, in order. */
    template<size_t... I>
    [[nodiscard]] constexpr damp::array<design::BiquadResult<T>, NSections> section_gains(damp::index_sequence<I...> /*sections*/) const {
        return {section_at<I>().gains()...};
    }

    /** @brief Section @p I, from the array or the tuple. */
    template<size_t I>
    [[nodiscard]] constexpr const auto& section_at() const {
        if constexpr (kHeld) {
            return sections_[I];
        } else {
            return damp::get<I>(sections_);
        }
    }

    Sections sections_{}; ///< Each section: its coefficients, members or constants of the type, and its delay line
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
