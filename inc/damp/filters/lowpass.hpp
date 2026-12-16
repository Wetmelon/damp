// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file lowpass.hpp
 * @brief The direct-form low-pass runtime LowPass, the design result it runs, and a continuous low-pass's exact step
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
 * @brief Exact step of continuous first-order LPF ẏ = −ω_c (y − u)
 *
 * With @p u held over `h`: @f$ y(h) = u + (y_0 - u)\,e^{-\omega_c h} @f$.
 * Use on event-driven SILs (PWM edges) where sample time is irregular.
 *
 * @param y       Filter state at segment start
 * @param u       Held input over the segment
 * @param omega_c Cutoff [rad/s] (2pi f_c)
 * @param h       Segment duration [s]
 * @return        State at segment end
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
 * @brief Direct-form coefficients of an Nth-order low-pass, with success / status
 *
 * y[k] = Σ bᵢ x[k−i] − Σ aᵢ y[k−i]: b holds b₀…b_N, a holds a₁…a_N (a₀ = 1).
 *
 * @tparam N Filter order
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
struct [[nodiscard]] LowPassResult {
    damp::array<T, N + 1> b{};                                 ///< Numerator taps b₀…b_N
    damp::array<T, N>     a{};                                 ///< Denominator taps a₁…a_N (a₀ = 1)
    T                     Ts{};                                ///< [s] The sample time, > 0
    bool                  success{false};                      ///< status == DesignStatus::ok
    DesignStatus          status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief The design in another scalar. In a coarser one the numerator keeps the DC gain on the
     *        rounded denominator, and a filter whose poles the rounding moves out of the unit circle
     *        is refused (invalid_parameter), as design::lowpass refuses it in that scalar.
     *
     * Far below the sample rate 1 + Σa nearly cancels, as (2π fc Ts)^N: a fourth-order filter at
     * fc = fs/1000 does not fit a float direct form, and one at fs/200 would gain 30% at DC.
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

    /** @brief The filter as a discrete state-space block (controllable canonical form). */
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
 * @brief Nth-order low-pass filter (direct form I)
 *
 * Built from a design::lowpass result, `LowPass lpf{design::lowpass<1>({.cutoff = fc}, Ts)}`.
 *
 * @note A sample that is not finite is filtered as it is, with no test on the tick: its NaN stays in the delay line, and in every output, until reset(). The application checks its readings, with damp::isfinite.
 *
 * @tparam N filter order
 * @tparam Gains Where the coefficients live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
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
     * @brief From a design::lowpass result (any scalar); converts the taps to T.
     *
     * One set_gains refuses does not compile when constant-evaluated; at run time it leaves the
     * taps zero (zero output), and the filter is not valid().
     */
    template<typename U>
    constexpr LowPass(const design::LowPassResult<N, U>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result))); // a refused design leaves zero taps: the output is 0
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    /** @brief Whether it runs a design: false default-constructed, and on one it refused, whose output is 0. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief The taps in force and their period, as set_gains takes them: a failed design where the filter is not valid(). */
    [[nodiscard]] constexpr design::LowPassResult<N, T> gains() const {
        design::LowPassResult<N, T> out{.b = k_->b, .a = k_->a, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief [s] The period its design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /** @brief Install the taps of another design of this order, in any scalar, the delay lines kept: false, nothing changed, for a failed one, one this scalar cannot hold stable (LowPassResult::as), a tap that is not finite or a Ts that is not finite and positive. */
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

    /** @brief Clear the delay lines, the taps kept. */
    constexpr void reset() {
        x_prev = {};
        y_prev = {};
    }

    /** @brief Outputs 0, and is not valid(), until it is assigned a design or set_gains installs one. */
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
