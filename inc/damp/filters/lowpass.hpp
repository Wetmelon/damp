// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lowpass.hpp
 * @brief Runs a Butterworth low-pass of any order in sections: LowPass and the design result it runs
 *
 * The design is design::lowpass, in filters/iir_design.hpp.
 */

#include "damp/backend.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/filters/biquad.hpp" // IWYU pragma: export
#include "damp/filters/first_order_section.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace detail {

/**
 * @brief Steps a continuous first-order low-pass exactly over a segment with its input held.
 *
 * The filter is ẏ = −ω_c·(y − u), and with u held its solution is
 * @f[
 *   y(h) = u + (y(0) - u)\,e^{-\omega_c h}.
 * @f]
 * Use it in an event-driven simulation, such as one that steps from one PWM edge to the next, where the
 * sample time varies.
 *
 * @param y       The filter's state at the start of the segment
 * @param u       The input, held over the segment
 * @param omega_c The cutoff [rad/s], 2π·f_c
 * @param h       The length of the segment [s]
 * @return The state at the end of the segment; y itself where h or omega_c is not finite and positive
 */
template<typename T = double>
[[nodiscard]] constexpr T continuous_lpf_exact_step(T y, T u, T omega_c, T h) {
    if (!damp::finite_positive(h) || !damp::finite_positive(omega_c)) {
        return y;
    }
    return u + ((y - u) * damp::exp(-omega_c * h));
}

} // namespace detail

namespace design {

/**
 * @struct LowPassResult
 * @brief Holds a Butterworth low-pass of order N as its second-order sections, which LowPass runs.
 *
 * It is a SecondOrderSectionsResult with the order in its type: (N + 1)/2 sections, the first a first-order
 * section (b2 = a2 = 0) where N is odd. A BiquadCascade runs it too, to retune its sections one at a time:
 * `BiquadCascade cascade{design::lowpass<N>(spec, Ts)}`.
 *
 * @tparam N Filter order
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
struct [[nodiscard]] LowPassResult : SecondOrderSectionsResult<(N + 1) / 2, T> {
    /**
     * @brief Converts the design to the scalar U.
     *
     * Each section is rounded as BiquadResult::as rounds it, its sums at z = 1 once, so it keeps its gain at DC.
     * Refused (invalid_parameter) where U loses the poles of a section.
     *
     * @tparam U The scalar to convert to
     * @return The same design in U
     */
    template<typename U>
    constexpr LowPassResult<N, U> as() const {
        return LowPassResult<N, U>{SecondOrderSectionsResult<(N + 1) / 2, T>::template as<U>()};
    }

    /** @brief Its sections, for a name that holds them (feed_constants), which binds no member of a base. */
    [[nodiscard]] constexpr const SecondOrderSectionsResult<(N + 1) / 2, T>& law_values() const { return *this; }

    /** @brief Returns the filter as a discrete state-space model of order N: the sections in series, one state for a first-order section. */
    [[nodiscard]] constexpr StateSpace<N, 1, 1, T> to_state_space() const {
        auto out = chain<((N + 1) / 2) - 1>();
        out.Ts = this->Ts;
        return out;
    }

private:
    /** @brief Sections 0 … I in series, at a period of 1: series joins no model at one that is not finite and positive, which a failed design's is. */
    template<size_t I>
    [[nodiscard]] constexpr StateSpace<(2 * (I + 1)) - (N % 2), 1, 1, T> chain() const {
        const auto& s = this->sections[I];
        if constexpr (I == 0 && N % 2 == 1) {
            return FirstOrderSectionResult<T>{.b0 = s.b0, .b1 = s.b1, .a1 = s.a1, .Ts = T{1}}.to_state_space();
        } else {
            auto section = s.to_state_space();
            section.Ts = T{1};
            if constexpr (I == 0) {
                return section;
            } else {
                return *::damp::series(chain<I - 1>(), section);
            }
        }
    }
};
} // namespace design

/**
 * @brief Runs a Butterworth low-pass of order N, as second-order sections in series.
 *
 * Call `step(x)` once per sample period. `design::lowpass` designs it, at any order. It runs the sections of
 * a BiquadCascade, each a Biquad, with its order in its type: `LowPass<3, float>` is a third-order filter, where
 * the cascade's type counts its two sections. To retune the sections one at a time or run some of them, run
 * the same design on a BiquadCascade instead: `BiquadCascade cascade{design::lowpass<3>({.cutoff = fc}, Ts)}`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kSmooth = design::lowpass<2>({.cutoff = 10.0}, kTs); // 10 Hz at 1 kHz
 *
 * static constinit Law<kSmooth, float> lpf; // the coefficients are constants of the type
 * float smooth = lpf.step(sample);          // once per sample, on each reading
 *
 * static constinit LowPass<2, float> tunable{kSmooth}; // the coefficients are members, which set_gains changes
 * @endcode
 *
 * In float it keeps its gain at DC to a few ulps and its cutoff in place, designed in float or in double, down
 * to about fc·Ts = 5e-5 at low orders, below which the design is refused in float. A higher order refuses
 * sooner: order 8 needs about 8e-5.
 *
 * `set_gains` needs the coefficients as members: the runtime itself or `Law<kRes, T>::Tunable`. `Law<kRes, T>`
 * holds them as constants of its type and has no `set_gains`.
 *
 * The delay lines start at 0, so the output rises from 0 to the signal over the first samples. A design that
 * failed does not compile where the filter is constant-evaluated, as above. At run time, and without a design,
 * the filter outputs 0 and valid() is false.
 *
 * @note The tick does not test its input. A sample that is not finite stays in the delay line, and in
 *       every output, until reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @par Algorithm
 * Each section is a Biquad: the direct form written around z = 1, with the rounding of its output fed back,
 * so a float filter far below the sample rate settles within a few ulps of its gain at DC. One difference
 * equation of order N, its denominator multiplied out, would not: the rounding of its coefficients moves the
 * poles next to z = 1 far more than it moves those of a section.
 *
 * @see Biquad, BiquadCascade
 *
 * @tparam N Filter order.
 * @tparam T Scalar type, float or double.
 * @tparam Gains Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the
 *               constants of its design.
 */
template<size_t N, typename T = float, typename Gains = void>
class LowPass {
    static_assert(N >= 1, "LowPass needs N >= 1");
    static constexpr size_t kSections = (N + 1) / 2;                                              ///< Its sections
    static constexpr bool   kHeld = !detail::gain_store_t<Gains, detail::BiquadSet<T>>::constant; ///< The coefficients are members: set_gains changes them

    BiquadCascade<kSections, T, Gains> cascade_{}; ///< The sections: their coefficients, members or constants of the type, and their delay lines

public:
    /** @brief Constructs a filter with no design: it outputs 0 and is not valid() until set_gains installs one. */
    constexpr LowPass() = default;

    /**
     * @brief Constructs the filter from its design, in any scalar.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the filter
     * outputs 0 and is not valid().
     */
    template<typename U>
    constexpr LowPass(const design::LowPassResult<N, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : cascade_(result) {}

    /** @brief Returns true when the filter runs a design, false when default-constructed or built from a design it refused. */
    [[nodiscard]] constexpr bool valid() const { return cascade_.valid(); }

    /**
     * @brief Returns the sections in force and their sample time, as set_gains takes them.
     *
     * Its `success` is false while the filter is not valid().
     */
    constexpr design::LowPassResult<N, T> gains() const { return design::LowPassResult<N, T>{cascade_.gains()}; }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return cascade_.sample_time(); }

    /**
     * @brief Installs the sections of another design of this order, in any scalar, and keeps the delay lines.
     *
     * @param result The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, a section whose
     *         poles this scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::LowPassResult<N, U>& result) {
        return cascade_.set_gains(result);
    }

    /** @brief Filters one sample and returns the output. */
    constexpr T step(T x) { return cascade_.step(x); }

    /** @brief Clears the delay lines and keeps the coefficients. */
    constexpr void reset() { cascade_.reset(); }

    /**
     * @brief Starts the filter at rest on a constant input @p x: a step(x) returns @p x, with no transient.
     *
     * Use it to start on a sensor's first reading.
     *
     * @return True when it restarted. False, with nothing changed, for a value that is not finite.
     */
    [[nodiscard]] constexpr bool reset(T x) { return cascade_.reset(x); }

    /** @brief Returns the last output, what the last step(x) returned. */
    [[nodiscard]] constexpr T last_output() const { return cascade_.last_output(); }

private:
    friend struct detail::Access; // a composite moves the point its input is taken about

    /** @brief Take the input, from the next tick on, as though it had always been @p dx higher (BiquadCascade). */
    constexpr void shift_inputs(T dx) { detail::Access::shift_inputs(cascade_, dx); }
};
/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t N, typename T>
LowPass(const design::LowPassResult<N, T>&) -> LowPass<N, T>;

namespace detail {

/** @brief design::lowpass's deploys as LowPass of its order, each section a Biquad's: on the Law each on its own constants. */
template<size_t N, typename U>
struct law_family<design::LowPassResult<N, U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = LowPass<N, T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return biquad_sets<T, Checked::where_declared>(Res);
    }
};

} // namespace detail

} // namespace damp
