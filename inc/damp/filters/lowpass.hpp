// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lowpass.hpp
 * @brief Runs a low-pass as one difference equation: LowPass, the design result it runs, and the exact step
 *        of a continuous first-order low-pass
 *
 * The design is design::lowpass, in filters/iir_design.hpp.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp" // detail::schur_stable

namespace damp {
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

namespace design {

/**
 * @struct LowPassResult
 * @brief Holds the coefficients of a low-pass of order N as one difference equation, which LowPass runs.
 *
 * The filter is y[k] = Σ bᵢ·x[k−i] − Σ aᵢ·y[k−i]. `b` holds b₀ to b_N and `a` holds a₁ to a_N, with
 * a₀ = 1. The aᵢ are the coefficients of the denominator, as in MATLAB®, and the recursion subtracts them.
 *
 * @tparam N Filter order
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
struct [[nodiscard]] LowPassResult {
    damp::array<T, N + 1> b{};                                 ///< The numerator b₀ to b_N: b[i] multiplies x[k−i]
    damp::array<T, N>     a{};                                 ///< The denominator a₁ to a_N, with a₀ = 1: the tick subtracts a[i]·y[k−i−1]
    T                     Ts{};                                ///< [s] The sample time, > 0
    bool                  success{false};                      ///< status == DesignStatus::ok
    DesignStatus          status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Converts the design to the scalar U.
     *
     * In a coarser scalar the numerator is rescaled to keep the DC gain on the rounded denominator. A filter
     * whose poles the rounding moves out of the unit circle is refused (invalid_parameter), as
     * `design::lowpass` refuses it in that scalar.
     *
     * Far below the sample rate, 1 + Σa nearly cancels, as (2π·fc·Ts)^N. A fourth-order filter at
     * fc = fs/1000 does not fit a float direct form, and one at fs/200 would gain 30 % at DC without the
     * rescaling.
     *
     * @tparam U The scalar to convert to
     * @return The same design in U
     */
    template<typename U>
    [[nodiscard]] constexpr LowPassResult<N, U> as() const {
        LowPassResult<N, U> out = detail::convert<T, U>(*this);
        if constexpr (static_cast<double>(eps<U>()) > static_cast<double>(eps<T>())) {
            damp::array<U, N + 1> den{U{1}};
            double                dc = 1.0; // 1 + Σa, and on the rounded taps
            double                dc_rounded = 1.0;
            for (size_t i = 0; i < N; ++i) {
                den[i + 1] = out.a[i];
                dc += static_cast<double>(a[i]);
                dc_rounded += static_cast<double>(out.a[i]);
            }
            if (success && !detail::schur_stable(den)) {
                return detail::refused<LowPassResult<N, U>>(DesignStatus::invalid_parameter);
            }
            for (size_t i = 0; success && i <= N; ++i) {
                out.b[i] = static_cast<U>(static_cast<double>(b[i]) * (dc_rounded / dc));
            }
        }
        return out;
    }

    /** @brief Returns the filter as a discrete state-space model, in controllable canonical form. */
    [[nodiscard]] constexpr StateSpace<N, 1, 1, T> to_state_space() const {
        StateSpace<N, 1, 1, T> out{.Ts = Ts};
        for (size_t i = 0; i < N; ++i) {
            out.A(0, i) = -a[i];
            out.C(0, i) = b[i + 1] - (a[i] * b[0]);
            if (i > 0) {
                out.A(i, i - 1) = T{1};
            }
        }
        out.B(0, 0) = T{1};
        out.D(0, 0) = b[0];
        return out;
    }
};
} // namespace design

namespace detail {

/** @brief A LowPass's taps and its period: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<size_t N, typename T, bool Checked = false>
struct LowPassSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    damp::array<T, N + 1> b{};  ///< Numerator coefficients
    damp::array<T, N>     a{};  ///< Denominator coefficients
    T                     Ts{}; ///< [s] The sample time
};

/** @brief The taps of the design @p design in the scalar @p T: nullopt for a failed one, one @p T cannot hold stable (LowPassResult::as), a tap that is not finite, or a Ts that is not finite and positive. */
template<typename T, bool Checked = false, size_t N, typename U>
[[nodiscard]] constexpr damp::optional<LowPassSet<N, T, Checked>> low_pass_set(const design::LowPassResult<N, U>& design) {
    const auto r = design.template as<T>();
    bool       runs = r.success && damp::finite_positive(r.Ts);
    for (const T v : r.b) {
        runs = runs && damp::isfinite(v);
    }
    for (const T v : r.a) {
        runs = runs && damp::isfinite(v);
    }
    return runs ? damp::optional{LowPassSet<N, T, Checked>{.b = r.b, .a = r.a, .Ts = r.Ts}} : damp::nullopt;
}

} // namespace detail

/**
 * @brief Runs a low-pass of order N as one difference equation.
 *
 * Call `step(x)` once per sample period. `design::lowpass` designs it, a Butterworth of order 1 to 4. For a
 * higher order, or for order 3 or 4 in float with a cutoff below about a hundredth of the sample rate,
 * use `design::lowpass_sections`, which runs as a `BiquadCascade`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kSmooth = design::lowpass<2>({.cutoff = 10.0}, kTs); // 10 Hz at 1 kHz
 *
 * static constinit Law<kSmooth, float> lpf; // the coefficients are constants of the type
 * float smooth = lpf.step(sample);          // once per sample
 *
 * static constinit LowPass<2, float> tunable{kSmooth}; // the coefficients are members, which set_gains changes
 * @endcode
 *
 * The delay lines start at 0, so the output rises from 0 to the signal over the first samples. A design that failed does not compile where the filter is constant-evaluated, as above. At run time
 * the filter outputs 0 and valid() is false.
 *
 * @note The tick does not test its input. A sample that is not finite stays in the delay line, and in
 *       every output, until reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @par Algorithm
 * The filter runs in Direct Form I:
 * @f[
 *   y[n] = \sum_{i=0}^{N} b_i\,x[n-i] - \sum_{i=1}^{N} a_i\,y[n-i].
 * @f]
 *
 * @tparam N Filter order.
 * @tparam T Scalar type, float or double.
 * @tparam Gains Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the
 *               constants of its design.
 */
template<size_t N, typename T = float, typename Gains = void>
class LowPass {
    static_assert(N >= 1, "LowPass needs N >= 1");
    using Store = detail::gain_store_t<Gains, detail::LowPassSet<N, T>>; ///< The taps' storage
    static constexpr bool kHeld = !Store::constant;                      ///< They are members: set_gains changes them

    [[no_unique_address]] Store k_{};     ///< The taps: members, or no storage on a `constexpr` design's Law<kRes, T>
    damp::array<T, N>           x_prev{}; ///< Previous inputs
    damp::array<T, N>           y_prev{}; ///< Previous outputs

    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false}; ///< It runs a design; always true, in no storage, on a `constexpr` design's Law and ::Tunable

public:
    /**
     * @brief Constructs the filter from its design, in any scalar.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the filter
     * outputs 0 and is not valid().
     */
    template<typename U>
    constexpr LowPass(const design::LowPassResult<N, U>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result))); // a refused design leaves zero taps: the output is 0
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    /** @brief Returns true when the filter runs a design, false when default-constructed or built from a design it refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns the coefficients in force and their sample time, as set_gains takes them.
     *
     * Its `success` is false while the filter is not valid().
     */
    [[nodiscard]] constexpr design::LowPassResult<N, T> gains() const {
        design::LowPassResult<N, T> out{.b = k_->b, .a = k_->a, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Installs the coefficients of another design of this order, in any scalar, and keeps the delay lines.
     *
     * @param result The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, one that is not
     *         stable in this scalar, a coefficient that is not finite, or a Ts that is not finite and positive.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::LowPassResult<N, U>& result) {
        const auto set = detail::low_pass_set<T, Store::Set::checked>(result);
        if (set) {
            k_.set = *set;
            valid_ = true;
        }
        return set.has_value();
    }

    /** @brief Filters one sample and returns the output. */
    constexpr T step(T x) {
        T y = k_->b[0] * x;
        for (size_t i = 0; i < N; ++i) {
            y += k_->b[i + 1] * x_prev[i];
            y -= k_->a[i] * y_prev[i];
        }

        // Update previous states
        for (size_t i = N - 1; i > 0; --i) {
            x_prev[i] = x_prev[i - 1];
            y_prev[i] = y_prev[i - 1];
        }
        if (N > 0) {
            x_prev[0] = x;
            y_prev[0] = y;
        }

        return y;
    }

    /** @brief Clears the delay lines and keeps the coefficients. */
    constexpr void reset() {
        x_prev = {};
        y_prev = {};
    }

    /** @brief Constructs a filter with no design: it outputs 0 and is not valid() until set_gains installs one. */
    constexpr LowPass() = default;

    // Copy constructors
    constexpr LowPass(const LowPass& other) = default;
    constexpr LowPass& operator=(const LowPass& other) = default;

    // Move constructors
    constexpr LowPass(LowPass&& other) noexcept = default;
    constexpr LowPass& operator=(LowPass&& other) noexcept = default;

    constexpr ~LowPass() = default;
};
/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t N, typename T>
LowPass(const design::LowPassResult<N, T>&) -> LowPass<N, T>;

namespace detail {

/** @brief design::lowpass's deploys as LowPass of its order. */
template<size_t N, typename U>
struct law_family<design::LowPassResult<N, U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = LowPass<N, T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return low_pass_set<T, true>(Res);
    }
};

} // namespace detail

} // namespace damp
